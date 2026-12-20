//! Port of `picard/analysis/replicates/CollectIndependentReplicateMetrics.java` (owner: T30).

use super::independent_replicate_metric::{Counts, Metrics};
use crate::helpers::{
    hts_dupmisc::{DuplicateSort, Locations, record_error},
    hts_records as hts,
    hts_sort::info,
    hts_vcf,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::{picard_exception, picard_exception_from};
use crate::picard::sam::markduplicates::util::optical_duplicate_finder::Progress;
use ruhtsjdk::htsjdk::samtools::{
    BAMFileReaderError, BAMFileSpan, BAMIndexError, BAMIteratorFilter,
    BAMQueryMultipleIntervalsIteratorFilter, DuplicateSet, FactorySamReader,
    FilteringIteratorState, QueryInterval, SAMRecord, SAMUtils, SamReadIterator, SamReader,
    SamReaderError, SamReaderFactory, SamReaderFactoryOption, SamReaderIndexing,
    util::PeekableIterator, util::SequenceUtil,
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::Allele,
    vcf::{VCFFileReader, VCFReader},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::collections::BTreeMap;

const CLASS: &str = "picard.analysis.replicates.CollectIndependentReplicateMetrics";
const ARG: &str = "java.lang.IllegalArgumentException";

#[derive(Default)]
pub struct CollectIndependentReplicateMetrics;

// The cache loads a whole reference. Its last linear entry can be
// truncated even when all queried entries are intact. Only on underflow
// while filling the cache, ask the same open BAI for the narrow ranges
// that stock reads. No BAM iterator has started yet.
fn with_query<R>(
    reader: &mut FactorySamReader<'_>,
    intervals: &[QueryInterval],
    consume: impl FnOnce(SamReadIterator<'_>) -> R,
) -> Result<R, SamReaderError> {
    // An error opening the index itself must propagate without a retry.
    reader.getIndex()?;
    let failure = match reader.query(intervals, false) {
        Ok(rows) => return Ok(consume(rows)),
        Err(e @ SamReaderError::Bam(BAMFileReaderError::Index(_)))
            if e.className() == "java.nio.BufferUnderflowException" =>
        {
            e
        }
        Err(e) => return Err(e),
    };
    let Some(bai) = reader.getBrowseableIndex()?.asCachedBAI() else {
        return Err(failure);
    };
    let mut spans = Vec::with_capacity(intervals.len());
    for q in intervals {
        let chunks = match bai.query(q.referenceIndex, q.start, q.end)? {
            Some(content) => content
                .getChunksOverlapping(q.start, q.end)
                .map_err(BAMIndexError::Index)?,
            None => None,
        };
        spans.push(chunks.map(BAMFileSpan::fromChunks));
    }
    let mut rows = reader.iteratorForSpan(&BAMFileSpan::merge(&mut spans))?;
    let mut filter = BAMQueryMultipleIntervalsIteratorFilter::new(intervals, false);
    let matches = std::iter::from_fn(move || {
        loop {
            let row = match rows.next()? {
                Ok(row) => row,
                Err(e) => return Some(Err(e)),
            };
            match filter.compareToFilter(&row) {
                Ok(FilteringIteratorState::MATCHES_FILTER) => return Some(Ok(row)),
                Ok(FilteringIteratorState::CONTINUE_ITERATION) => continue,
                Ok(FilteringIteratorState::STOP_ITERATION) => {
                    rows.close();
                    return None;
                }
                Err(e) => return Some(Err(e.into())),
            }
        }
    });
    Ok(consume(SamReadIterator::new(PeekableIterator::new(
        matches,
    ))))
}

struct Options {
    bq: i32,
    barcode_bq: i32,
    tag: String,
    quality: String,
    stop: i32,
}

struct Site {
    interval: QueryInterval,
    alleles: Vec<Allele>,
}

fn sites<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    sample: &str,
    gq: i32,
) -> Result<Vec<Site>, Fault> {
    // Picard uses a second VCF cursor to select passing heterozygous SNPs.
    let mut reader = VCFFileReader::withRequirement(path.to_string_lossy(), false)
        .map_err(|e| hts_vcf::read_error(ch, path, e))?;
    let mut indices = BTreeMap::new();
    for contig in reader.getFileHeader().getContigLines() {
        indices.insert(contig.getID().to_owned(), contig.getContigIndex());
    }
    let mut sites = BTreeMap::new();
    for row in reader
        .iterator()
        .map_err(|e| hts_vcf::read_error(ch, path, e))?
    {
        let vc = row.map_err(|e| hts_vcf::read_error(ch, path, e))?;
        if !vc.isSNP() || vc.isFiltered() {
            continue;
        }
        let gt = vc
            .getGenotype(sample)
            .map_err(hts_vcf::unmapped)?
            .ok_or_else(|| {
                hts::exception(
                    ch,
                    ARG,
                    Some(format!("Cannot find sample requested: {sample}")),
                )
            })?;
        if gt.getGQ() < gq || !gt.isHet() {
            continue;
        }
        let &idx = indices
            .get(vc.getContig())
            .ok_or_else(|| Fault::Internal("missing VCF contig index".into()))?;
        let interval = QueryInterval::new(idx, vc.getStart(), vc.getEnd())
            .map_err(|e| hts::exception(ch, ARG, Some(e)))?;
        sites.insert(
            (idx, interval.start, interval.end),
            Site {
                interval,
                alleles: gt.getAlleles().to_vec(),
            },
        );
    }
    reader
        .close()
        .map_err(|e| hts_vcf::read_error(ch, path, e))?;
    Ok(sites.into_values().collect())
}

#[derive(Clone, Copy)]
enum Class {
    Other,
    Different,
    Alt,
    Ref,
}

struct Collector {
    options: Options,
    report: Metrics,
    pending: std::vec::IntoIter<Site>,
    current: Option<Site>,
    locus: Counts,
    usable: bool,
    new_locus: bool,
    locations: Locations,
    progress: Option<Progress>,
    step: i32,
}

fn before(lhs: &QueryInterval, rhs: &QueryInterval) -> bool {
    !lhs.overlaps(rhs) && lhs.compareTo(rhs) < 0
}

impl Collector {
    // The last locus is handled separately. Only intermediate loci are
    // tested for both alleles and added to the balance histogram.
    fn advance(&mut self, span: &QueryInterval) {
        if !self.usable
            || self
                .current
                .as_ref()
                .is_some_and(|s| before(&s.interval, span))
        {
            if !self.usable {
                self.report.counts.third += 1;
            }
            self.current = None;
        }
        while self.pending.len() > 0
            && self
                .current
                .as_ref()
                .is_none_or(|s| before(&s.interval, span))
        {
            if self.locus.reference == 0 || self.locus.alternate == 0 {
                self.usable = false;
            }
            if self.usable && self.new_locus {
                self.report.counts.merge(&self.locus);
                let alt = self.locus.alternate;
                let balance = (100. * (alt as f64 + 0.5) / (alt + self.locus.reference + 1) as f64)
                    .round() as i8;
                *self.report.balance.entry(balance).or_default() += 1;
                self.new_locus = false;
            }
            self.current = self.pending.next();
            self.locus = Counts {
                sites: 1,
                ..Counts::default()
            };
            self.usable = true;
        }
        self.new_locus = true;
    }

    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        mut set: DuplicateSet,
    ) -> Result<bool, Fault> {
        let rep = set
            .getRepresentative()
            .ok_or_else(|| Fault::Internal("empty duplicate set".into()))?;
        let span = QueryInterval::new(
            rep.getReferenceIndex().map_err(|e| record_error(ch, &e))?,
            rep.getStart(),
            rep.getEnd().map_err(|e| record_error(ch, &e))?,
        )
        .map_err(|e| hts::exception(ch, ARG, Some(e)))?;
        if self.progress.is_none() {
            self.progress = Some(Progress::new(
                ch,
                self.step.into(),
                "examined",
                "duplicate sets",
                true,
            )?);
        }
        self.locations.observe(rep);
        if let Some(progress) = &mut self.progress {
            self.locations.record(ch, progress, CLASS)?;
        }
        self.advance(&span);
        let Some(site) = &self.current else {
            return Ok(false);
        };
        let size = set.size();
        let m = &mut self.locus;
        m.reads += size;
        if size > 1 {
            m.sets += 1;
        }
        match size {
            2 => m.doubles += 1,
            3 => m.triples += 1,
            4.. => m.big += size,
            _ => {}
        }
        let reads = set.getRecords().map_err(|e| record_error(ch, &e))?;
        let (mut reference, mut alt, mut other) = (0, 0, false);
        for r in reads {
            let pos = r
                .getReadPositionAtReferencePosition(site.interval.start)
                .map_err(|e| record_error(ch, &e))?;
            if pos == 0 {
                return Ok(true);
            }
            let offset = (pos - 1) as usize;
            let qual = r.getBaseQualities().unwrap_or_default();
            let bases = r.getReadBases().unwrap_or_default();
            let at = |ch: &mut Channel<T>, values: &[u8]| {
                values.get(offset).copied().ok_or_else(|| {
                    hts::exception(
                        ch,
                        "java.lang.ArrayIndexOutOfBoundsException",
                        Some(format!(
                            "Index {offset} out of bounds for length {}",
                            values.len()
                        )),
                    )
                })
            };
            if i32::from(at(ch, qual)? as i8) <= self.options.bq {
                return Ok(true);
            }
            let allele = Allele::createAlternateByte(at(ch, bases)?)
                .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage().to_owned())))?;
            let [a, b, ..] = site.alleles.as_slice() else {
                return Err(Fault::Internal("heterozygote without two alleles".into()));
            };
            if a.basesMatchAllele(&allele) {
                reference += 1;
            } else if b.basesMatchAllele(&allele) {
                alt += 1;
            } else {
                other = true;
                self.usable = false;
            }
        }
        m.reference += reference;
        m.alternate += alt;
        let class = if other {
            Class::Other
        } else if alt > 0 && reference > 0 {
            Class::Different
        } else if reference == 0 {
            Class::Alt
        } else {
            Class::Ref
        };
        match size {
            2 => self.double(ch, reads, class)?,
            3 => match class {
                Class::Other => m.mismatch3 += 1,
                Class::Different => m.diff3 += 1,
                Class::Alt => m.alternate3 += 1,
                Class::Ref => m.reference3 += 1,
            },
            _ => return Ok(true),
        }
        Ok(self.options.stop <= 0 || self.locations.count <= i64::from(self.options.stop))
    }

    fn double<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        reads: &[SAMRecord],
        class: Class,
    ) -> Result<(), Fault> {
        let m = &mut self.locus;
        let mut good = true;
        for r in reads {
            let q = r
                .getStringAttribute(&self.options.quality)
                .map_err(|e| record_error(ch, &e.into()))?
                .unwrap_or_default();
            if SAMUtils::fastqToPhred(q)
                .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?
                .is_some_and(|scores| {
                    scores
                        .iter()
                        .any(|&s| i32::from(s) < self.options.barcode_bq)
                })
            {
                good = false;
                break;
            }
        }
        if good {
            m.good += 1;
        } else {
            m.bad += 1;
        }
        let mut tags = Vec::new();
        for r in reads {
            tags.push(
                r.getStringAttribute(&self.options.tag)
                    .map_err(|e| record_error(ch, &e.into()))?
                    .unwrap_or_default(),
            );
        }
        let (a, b) = (tags[0], tags[1]);
        let mut orientation = [false; 2];
        for (i, r) in reads.iter().enumerate() {
            orientation[i] = !r.getReadPairedFlag()
                || r.getFirstOfPairFlag().map_err(|e| record_error(ch, &e))?;
        }
        if a.encode_utf16().count() != b.encode_utf16().count() {
            return Err(hts::exception(
                ch,
                ARG,
                Some(format!(
                    "lengths of strings must equal, found '{a}' and '{b}'."
                )),
            ));
        }
        let distance = a
            .encode_utf16()
            .zip(b.encode_utf16())
            .filter(|(x, y)| x != y)
            .count() as i8;
        if good && distance != 0 {
            if orientation[0] == orientation[1] {
                m.co += 1;
            } else {
                m.contra += 1;
            }
        }
        match class {
            Class::Different => {
                m.diff2 += 1;
                if good {
                    *self.report.diff.entry(distance).or_default() += 1;
                    if distance == 0 {
                        m.umi_same_diff += 1;
                    } else {
                        m.umi_diff_diff += 1;
                    }
                }
            }
            Class::Other => m.mismatch2 += 1,
            Class::Alt | Class::Ref => {
                if matches!(class, Class::Alt) {
                    m.alternate2 += 1;
                } else {
                    m.reference2 += 1;
                }
                if good {
                    *self.report.same.entry(distance).or_default() += 1;
                    self.report
                        .confusion
                        .entry((a.into(), b.into()))
                        .or_insert((0, distance))
                        .0 += 1;
                    if distance == 0 {
                        m.umi_same_same += 1;
                    } else {
                        m.umi_diff_same += 1;
                    }
                }
            }
        }
        Ok(())
    }
}

impl<T: Transport> Program<T> for CollectIndependentReplicateMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let common = hts::common(clp)?;
        let input = hts::file(clp, CLASS, "INPUT")?;
        let vcf = JavaString::of(&hts::file(clp, CLASS, "VCF")?);
        let output = JavaString::of(&hts::file(clp, CLASS, "OUTPUT")?);
        let matrix = match hts::field(clp, CLASS, "MATRIX_OUTPUT")? {
            Value::File(p) => Some(p),
            Value::Null => None,
            _ => return Err(Fault::Internal("unexpected MATRIX_OUTPUT".into())),
        };
        let sample = hts::field(clp, CLASS, "SAMPLE")?;
        let (
            Value::Int(mq),
            Value::Int(gq),
            Value::Int(bq),
            Value::Int(barcode_bq),
            Value::Bool(paired),
            Value::Int(stop),
            Value::Str(tag),
            Value::Str(quality),
            Value::Int(step),
        ) = (
            hts::field(clp, CLASS, "MINIMUM_MQ")?,
            hts::field(clp, CLASS, "MINIMUM_GQ")?,
            hts::field(clp, CLASS, "MINIMUM_BQ")?,
            hts::field(clp, CLASS, "MINIMUM_BARCODE_BQ")?,
            hts::field(clp, CLASS, "FILTER_UNPAIRED_READS")?,
            hts::field(clp, CLASS, "STOP_AFTER")?,
            hts::field(clp, CLASS, "BARCODE_TAG")?,
            hts::field(clp, CLASS, "BARCODE_BQ")?,
            hts::field(clp, CLASS, "PROGRESS_STEP_INTERVAL")?,
        )
        else {
            return Err(Fault::Internal("unexpected replicate arguments".into()));
        };
        let ch = &mut *clp.ch;
        // Both files must pass the launcher's readability preflight.
        let mut reader = hts::open(ch, &input, &common.validation_stringency)?;
        // Thousands of point queries on the same reference. Use the reader's
        // BAI cache, retaining the original query intervals and filtering.
        SamReaderFactory::makeDefault()
            .enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES])
            .reapplyOptions(&mut reader)
            .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        if !reader.hasIndex() {
            return Err(picard_exception(
                ch,
                &JavaString::of("INPUT file must have an index."),
            ));
        }
        bytes::assert_file_is_writable(ch, &output)?;
        if let Some(p) = &matrix {
            bytes::assert_file_is_writable(ch, p)?;
        }
        let v = VCFFileReader::withRequirement(vcf.to_string_lossy(), false)
            .map_err(|e| hts_vcf::read_error(ch, &vcf, e))?;
        let header = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing header".into()))?;
        let vh = v.getFileHeader();
        let first = runtime::file_absolute_path(ch, &JavaString::of(&input))?;
        let dict = vh.getSequenceDictionary().map_err(hts_vcf::unmapped)?;
        let second = runtime::file_absolute_path(ch, &vcf)?;
        if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(
            header.getSequenceDictionary(),
            dict.as_ref(),
        ) {
            let cause = hts::exception(ch, e.className(), Some(e.getMessage()));
            if let Fault::Thrown(t) = cause {
                return Err(picard_exception_from(
                    ch,
                    &JavaString::of(&format!(
                        "Sequence dictionary for ({first}) does not match sequence dictionary for ({second})"
                    )),
                    &t,
                ));
            }
            return Err(cause);
        }
        let samples = vh.getSampleNamesInOrder().unwrap_or_default();
        let sample = if let Value::Str(s) = sample {
            let s = s.to_string_lossy();
            if !samples.contains(&s) {
                return Err(hts::exception(
                    ch,
                    ARG,
                    Some(format!(
                        "When sample is not null, VCF must contain supplied sample. Cannot find sample {s} in vcf."
                    )),
                ));
            }
            s
        } else {
            let [only] = samples else {
                return Err(hts::exception(
                    ch,
                    ARG,
                    Some(format!(
                        "When sample is null, VCF must have exactly 1 sample. found {}",
                        samples.len()
                    )),
                ));
            };
            info(
                ch,
                CLASS,
                &format!("No SAMPLE given, using sample from VCF: {only}"),
            )?;
            only.clone()
        };
        let sites = sites(ch, &vcf, &sample, gq)?;
        let mut intervals: Vec<_> = sites.iter().map(|s| s.interval).collect();
        info(
            ch,
            CLASS,
            &format!("Found {} heterozygous sites in VCF.", sites.len()),
        )?;
        info(ch, CLASS, "Querying BAM for sites.")?;
        let intervals = QueryInterval::optimizeIntervals(&mut intervals);
        let mut collector = Collector {
            options: Options {
                bq,
                barcode_bq,
                tag: tag.to_string_lossy(),
                quality: quality.to_string_lossy(),
                stop,
            },
            report: Metrics::default(),
            pending: sites.into_iter(),
            current: None,
            locus: Counts::default(),
            usable: true,
            new_locus: false,
            locations: Locations::default(),
            progress: None,
            step,
        };
        let sort = DuplicateSort {
            class: CLASS,
            start: "Starting iteration on reads",
            max: common.max_records_in_ram,
        };
        with_query(&mut reader, &intervals, |it| {
            sort.run(
                ch,
                header,
                it,
                |r| {
                    Ok(!r.getReadUnmappedFlag()
                        && !r.isSecondaryOrSupplementary()
                        && r.getMappingQuality() >= mq
                        && (!paired || (r.getReadPairedFlag() && !r.getMateUnmappedFlag()?)))
                },
                |ch, set| collector.accept(ch, set),
            )
        })
        .map_err(|e| hts::read_error(ch, e))??;
        if collector.usable && collector.new_locus {
            collector.report.counts.merge(&collector.locus);
        } else {
            collector.report.counts.third += 1;
        }
        info(ch, CLASS, "Iteration done. Emitting metrics.")?;
        collector.report.write(clp, &output, matrix.as_ref())?;
        Ok(0)
    }
}
