//! Port of `picard/analysis/CollectUmiPrevalenceMetrics.java` (owner: T30).
//!
//! Filtering precedes duplicate sorting. The two progress loggers count
//! accepted records and completed sets respectively.
use crate::helpers::hts_dupmisc::{DuplicateSort, Locations, record_error};
use crate::helpers::{hts_metrics2::Report, hts_records as hts, hts_sort::info};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use crate::picard::sam::markduplicates::util::optical_duplicate_finder::Progress;
use ruhtsjdk::htsjdk::samtools::util::Histogram;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMUtils, SAMUtilsError, SamReader};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::{bytes, runtime};
use std::collections::BTreeSet;

const CLASS: &str = "picard.analysis.CollectUmiPrevalenceMetrics";

#[derive(Default)]
pub struct CollectUmiPrevalenceMetrics;

struct Filters {
    mq: i32,
    tag: String,
    quality: String,
    bq: i32,
    paired: bool,
    unaligned: i64,
    low_mq: i64,
    secondary: i64,
    missing: i64,
    poor: i64,
    unpaired: i64,
}

impl Filters {
    fn accept(&mut self, r: &SAMRecord) -> Result<bool, SAMUtilsError> {
        // AggregateFilter stops at the first rejection. Picard's quality
        // filter returns !badQuality, including for an empty quality string.
        let count = if r.getReadUnmappedFlag() {
            &mut self.unaligned
        } else if r.getMappingQuality() < self.mq {
            &mut self.low_mq
        } else if r.isSecondaryOrSupplementary() {
            &mut self.secondary
        } else if !r.hasAttribute(&self.tag)? {
            &mut self.missing
        } else if let Some(q) = r.getStringAttribute(&self.quality)?
            && (if q.contains(' ') {
                SAMUtils::fastqToPhred(q.replace(' ', "").as_str())
            } else {
                SAMUtils::fastqToPhred(q)
            })?
            .is_some_and(|scores| scores.iter().all(|&s| i32::from(s) >= self.bq))
        {
            &mut self.poor
        } else if self.paired && (!r.getReadPairedFlag() || r.getMateUnmappedFlag()?) {
            &mut self.unpaired
        } else {
            return Ok(true);
        };
        *count = count.wrapping_add(1);
        Ok(false)
    }

    fn log<T: Transport>(&self, ch: &mut Channel<T>, sets: i64) -> Result<(), Fault> {
        info(ch, CLASS, "Iteration done. Emitting metrics.")?;
        for (pattern, count) in [
            ("Processed %d sets", sets),
            ("Filtered %d unpaired reads", self.unpaired),
            ("Filtered %d unaligned reads", self.unaligned),
            ("Filtered %d low mapQ reads", self.low_mq),
            (
                "Filtered %d Secondary or Supplementary reads",
                self.secondary,
            ),
            ("Filtered %d reads that had no UMI tag", self.missing),
            ("Filtered %d reads that had poor quality UMI", self.poor),
        ] {
            let line = runtime::format(ch, pattern, &[Value::Long(count)])?;
            info(ch, CLASS, &line.to_string_lossy())?;
        }
        Ok(())
    }
}

impl<T: Transport> Program<T> for CollectUmiPrevalenceMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (
            Value::HtsPath { raw, .. },
            Value::File(output),
            Value::Int(mq),
            Value::Str(tag),
            Value::Str(quality),
            Value::Int(bq),
            Value::Bool(paired),
            Value::Int(step),
        ) = (
            hts::field(clp, CLASS, "INPUT")?,
            hts::field(clp, CLASS, "OUTPUT")?,
            hts::field(clp, CLASS, "MINIMUM_MQ")?,
            hts::field(clp, CLASS, "BARCODE_TAG")?,
            hts::field(clp, CLASS, "BARCODE_BQ")?,
            hts::field(clp, CLASS, "MINIMUM_BARCODE_BQ")?,
            hts::field(clp, CLASS, "FILTER_UNPAIRED_READS")?,
            hts::field(clp, CLASS, "PROGRESS_STEP_INTERVAL")?,
        )
        else {
            return Err(Fault::Internal("missing UMI arguments".into()));
        };
        let opts = hts::common(clp)?;
        let ch = &mut *clp.ch;
        let input = PicardHtsPath::new(raw).to_file(ch)?.to_string_lossy();
        let mut filters = Filters {
            mq,
            tag: tag.to_string_lossy(),
            quality: quality.to_string_lossy(),
            bq,
            paired,
            unaligned: 0,
            low_mq: 0,
            secondary: 0,
            missing: 0,
            poor: 0,
            unpaired: 0,
        };
        let mut progress = Progress::new(ch, i64::from(step), "examined", "duplicate sets", true)?;
        let mut representatives = Locations::default();
        let mut hist = Histogram::new();
        {
            let mut reader = hts::pipeline_reader(ch, &input, &opts.validation_stringency)?;
            bytes::assert_file_is_writable(ch, &output)?;
            let header = reader
                .getSharedFileHeader()
                .ok_or_else(|| Fault::Internal("missing header".into()))?;
            let it = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
            let barcode = filters.tag.clone();
            DuplicateSort {
                class: CLASS,
                start: "Starting iteration on duplicate sets",
                max: opts.max_records_in_ram,
            }
            .run(
                ch,
                header,
                it,
                |r| filters.accept(r),
                |ch, mut set| {
                    let rep = set
                        .getRepresentative()
                        .ok_or_else(|| Fault::Internal("empty duplicate set".into()))?;
                    representatives.observe(rep);
                    representatives.record(ch, &mut progress, CLASS)?;
                    let mut barcodes = BTreeSet::new();
                    for read in set.getRecords().map_err(|e| record_error(ch, &e))? {
                        barcodes.insert(
                            read.getStringAttribute(&barcode)
                                .map_err(|e| record_error(ch, &e.into()))?,
                        );
                    }
                    hist.increment(barcodes.len() as i32);
                    Ok(true)
                },
            )?;
            reader.close().map_err(|e| hts::read_error(ch, e))?;
        }
        filters.log(ch, representatives.count)?;
        Report {
            rows: vec![],
            histograms: vec![("duplicateSets".into(), hist)],
        }
        .write(clp, &output, "", "", "numUmis")?;
        Ok(0)
    }
}
