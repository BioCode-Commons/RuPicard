//! Two-pass insert-size and pair-orientation metrics for Picard 3.5.0.
use super::jumping_library_metrics::JumpingLibraryMetrics;
use crate::helpers::{bam_projection::Scan, exceptions};
use crate::{
    helpers::hts_records::AlignmentIo,
    picard::{
        cmdline::command_line_program::NativeResult, sam::duplication_metrics::DuplicationMetrics,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SamPairUtil, SamReader, SortOrder,
    metrics::MetricsFile,
    util::{Histogram, IOUtil, parallelism},
};
use std::path::Path;

pub struct CollectJumpingLibraryMetrics<'a> {
    pub inputs: &'a [String],
    pub output: &'a str,
    pub minimum_mapping_quality: i32,
    pub tail_limit: i32,
    pub chimera_kb_min: i32,
    pub io: AlignmentIo,
    pub headers: MetricsFile<i32>,
}
#[derive(Default)]
struct Pairs {
    count: i32,
    duplicates: i32,
    sizes: Histogram<i32>,
}
impl Pairs {
    fn add(&mut self, size: i32, duplicate: bool) {
        self.sizes.increment(size);
        self.count = self.count.wrapping_add(1);
        if duplicate {
            self.duplicates = self.duplicates.wrapping_add(1);
        }
    }
    fn fraction(&self) -> f64 {
        if self.count != 0 {
            f64::from(self.duplicates) / f64::from(self.count)
        } else {
            0.
        }
    }
    fn library_size(&self) -> NativeResult<i64> {
        if self.count <= 0 || self.duplicates <= 0 {
            return Ok(0);
        }
        DuplicationMetrics::estimateLibrarySize(
            i64::from(self.count),
            i64::from(self.count.wrapping_sub(self.duplicates)),
        )?
        .ok_or_else(|| {
            let call = "picard.sam.DuplicationMetrics.estimateLibrarySize(long, long)";
            exceptions::null(format!(
                r#"Cannot invoke "java.lang.Long.longValue()" because the return value of "{call}" is null"#
            ))
            .into()
        })
    }
}
// Equivalence: EQP-BAM-PROJECTION
enum Observation {
    Skip,
    Stop,
    Fragment,
    Large,
    Tandem,
    Cross,
    Pair(PairOrientation, i32, bool),
}

#[allow(non_snake_case)]
impl CollectJumpingLibraryMetrics<'_> {
    const SAMPLE_FOR_MODE: usize = 50000;
    fn passes_quality(minimum_mapping_quality: i32, r: &SAMRecord) -> NativeResult<bool> {
        // Picard checks the mate tag before MAPQ, so a malformed tag still raises an error.
        Ok(r.getIntegerAttribute("MQ")?
            .is_none_or(|q| q >= minimum_mapping_quality)
            && r.getMappingQuality() >= minimum_mapping_quality)
    }
    pub fn doWork(&mut self) -> NativeResult<()> {
        for f in self.inputs {
            IOUtil::assertFileIsReadable(f)?;
        }
        IOUtil::assertFileIsWritable(self.output)?;
        let (mut innies, mut outies) = (Pairs::default(), Pairs::default());
        let (mut fragments, mut cross, mut large, mut tandem) = (0i32, 0i32, 0i32, 0i32);
        // Preserve the actual threshold. The upstream option description says twice the mode.
        let minimum = self.getOutieMode()?.max(f64::from(self.chimera_kb_min));
        for f in self.inputs {
            let mut reader = self.io.reader(f)?;
            let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
            if header.getSortOrder() != SortOrder::coordinate {
                let name = Path::new(f)
                    .file_name()
                    .unwrap_or_default()
                    .to_string_lossy();
                return Err(exceptions::picard_error(format!(
                    "SAM file must {name} must be sorted in coordintate order"
                ))
                .into());
            }
            let mut iter = reader.iterator()?;
            let mq = self.minimum_mapping_quality;
            let mut add = |row| {
                match row {
                    Observation::Skip => (),
                    Observation::Stop => return false,
                    Observation::Fragment => fragments = fragments.wrapping_add(1),
                    Observation::Large => large = large.wrapping_add(1),
                    Observation::Tandem => tandem = tandem.wrapping_add(1),
                    Observation::Cross => cross = cross.wrapping_add(1),
                    Observation::Pair(orientation, size, dup) => {
                        if orientation == PairOrientation::RF {
                            outies.add(size, dup)
                        } else {
                            innies.add(size, dup)
                        }
                    }
                }
                true
            };
            if parallelism::threads() > 1 && iter.is_bam() && self.io.policy != "LENIENT" {
                let mut scan = Scan::new(iter, move |r, _| {
                    Self::observe(r, mq, Some(minimum)).map_err(|e| exceptions::of(&*e))
                });
                while let Some((row, _)) = scan.next()? {
                    if !add(row?) {
                        break;
                    }
                }
            } else {
                for item in &mut iter {
                    if !add(Self::observe(&item?, mq, Some(minimum))?) {
                        break;
                    }
                }
            }
        }
        let jump_library_size = outies.library_size()?;
        outies.sizes.trimByTailLimit(self.tail_limit)?;
        let nonjump_library_size = innies.library_size()?;
        innies.sizes.trimByTailLimit(self.tail_limit)?;
        let chimeric_pairs = i64::from(cross.wrapping_add(large).wrapping_add(tandem));
        let total =
            i64::from(outies.count.wrapping_add(innies.count)).wrapping_add(chimeric_pairs) as f64;
        let fraction = |n: i64| if total != 0. { n as f64 / total } else { 0. };
        let m = JumpingLibraryMetrics {
            jump_pairs: outies.count.into(),
            jump_duplicate_pairs: outies.duplicates.into(),
            jump_duplicate_pct: outies.fraction(),
            jump_library_size,
            jump_mean_insert_size: outies.sizes.getMean()?,
            jump_stdev_insert_size: outies.sizes.getStandardDeviation()?,
            nonjump_pairs: innies.count.into(),
            nonjump_duplicate_pairs: innies.duplicates.into(),
            nonjump_duplicate_pct: innies.fraction(),
            nonjump_library_size,
            nonjump_mean_insert_size: innies.sizes.getMean()?,
            nonjump_stdev_insert_size: innies.sizes.getStandardDeviation()?,
            chimeric_pairs,
            fragments: fragments.into(),
            pct_jumps: fraction(outies.count.into()),
            pct_nonjumps: fraction(innies.count.into()),
            pct_chimeras: fraction(chimeric_pairs),
        };
        self.headers.addMetric(m.as_metric());
        self.headers
            .writeFile(self.output)
            .map_err(|e| exceptions::metrics_file(self.output, e))?;
        Ok(())
    }
    // Equivalence: EQP-BAM-PROJECTION
    // None is the mode sample. It checks for the terminal unmapped read
    // before the mate flag, and has no insert-size threshold.
    fn observe(r: &SAMRecord, mq: i32, minimum: Option<f64>) -> NativeResult<Observation> {
        use Observation::*;
        if !r.getFirstOfPairFlag()? {
            return Ok(Skip);
        }
        if r.getReadUnmappedFlag() {
            if minimum.is_some() && !r.getMateUnmappedFlag()? {
                return Ok(Fragment);
            }
            return Ok(
                if r.getReferenceIndex()? == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX {
                    Stop
                } else {
                    Skip
                },
            );
        }
        if r.getMateUnmappedFlag()? {
            return Ok(Fragment);
        }
        if !Self::passes_quality(mq, r)? {
            return Ok(Skip);
        }
        let size = r.getInferredInsertSize().wrapping_abs();
        if minimum.is_some_and(|cut| f64::from(size) > cut) {
            return Ok(Large);
        }
        if r.getMateNegativeStrandFlag()? == r.getReadNegativeStrandFlag() {
            return Ok(Tandem);
        }
        if r.getMateReferenceIndex()? != r.getReferenceIndex()? {
            return Ok(Cross);
        }
        let orientation = SamPairUtil::getPairOrientation(r)?;
        if minimum.is_some() && !matches!(orientation, PairOrientation::RF | PairOrientation::FR) {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "This should never happen",
            )
            .into());
        }
        Ok(Pair(orientation, size, r.getDuplicateReadFlag()))
    }
    // Equivalence: EQP-BAM-PROJECTION
    fn getOutieMode(&self) -> NativeResult<f64> {
        let sample_per_file = Self::SAMPLE_FOR_MODE
            .checked_div(self.inputs.len())
            .ok_or_else(|| exceptions::error("java.lang.ArithmeticException", "/ by zero"))?;
        let mut sizes = Histogram::new();
        for f in self.inputs {
            let mut reader = self.io.reader(f)?;
            let mut sampled = 0;
            let mut records = reader.iterator()?;
            let mq = self.minimum_mapping_quality;
            let mut sample = |row| {
                match row {
                    Observation::Stop => return false,
                    Observation::Pair(PairOrientation::RF, size, _) => {
                        sizes.increment(size);
                        sampled += 1;
                    }
                    _ => (),
                }
                sampled < sample_per_file
            };
            if parallelism::threads() > 1 && records.is_bam() && self.io.policy != "LENIENT" {
                // BAM hasNext just tests the lookahead.
                if sample_per_file == 0 {
                    continue;
                }
                let mut scan = Scan::new(records, move |r, _| {
                    Self::observe(r, mq, None).map_err(|e| exceptions::of(&*e))
                });
                while let Some((row, _)) = scan.next()? {
                    if !sample(row?) {
                        break;
                    }
                }
            } else {
                // Ask first, even past the limit. A CRAM container may fail here.
                let mut more = sample_per_file != 0;
                while records.try_has_next()? && more {
                    let Some(item) = records.next() else { break };
                    let row = Self::observe(&item?, mq, None)?;
                    if matches!(row, Observation::Stop) {
                        break;
                    }
                    more = sample(row);
                }
            }
        }
        if sizes.size() > 0 {
            Ok(sizes.getMode()?)
        } else {
            Ok(0.)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::bam_projection::tests::{directory, reads, write};

    #[test]
    fn a_read_is_judged_in_the_order_of_picard() {
        // Flags, start of the mate, size and quality, and what the two passes see
        let cases = [
            (0x81, 500, 450, 60, "Skip", "Skip"),
            (0x41 | 8, 100, 0, 0, "Fragment", "Fragment"),
            (0x41, 500, 9_000, 10, "Skip", "Skip"),
            (0x41, 500, -9_000, 60, "Large", "Tandem"),
            (0x41, 500, 450, 60, "Tandem", "Tandem"),
            (0x61, 500, 450, 60, "FR 450", "FR 450"),
            (
                0x51 | 0x400,
                500,
                -450,
                60,
                "RF 450 duplicate",
                "RF 450 duplicate",
            ),
            (0x41 | 4, 500, 0, 0, "Fragment", "Skip"),
            (0x41 | 12, 100, 0, 0, "Skip", "Skip"),
        ];
        let (header, _) = reads("coordinate", 0, 0);
        for (flags, mate, size, quality, last, first) in cases {
            let mut read = SAMRecord::new(Some(header.clone()));
            read.setReadName("r");
            read.setFlags(flags);
            read.setReferenceIndex(0).unwrap();
            read.setMateReferenceIndex(0).unwrap();
            read.setAlignmentStart(100);
            read.setMateAlignmentStart(mate);
            read.setInferredInsertSize(size);
            read.setMappingQuality(quality);
            read.setCigarString("50M");
            let judge = |minimum| match CollectJumpingLibraryMetrics::observe(&read, 20, minimum)
                .unwrap()
            {
                Observation::Skip => "Skip".to_owned(),
                Observation::Stop => "Stop".to_owned(),
                Observation::Fragment => "Fragment".to_owned(),
                Observation::Large => "Large".to_owned(),
                Observation::Tandem => "Tandem".to_owned(),
                Observation::Cross => "Cross".to_owned(),
                Observation::Pair(o, size, duplicate) => {
                    format!("{o:?} {size}{}", if duplicate { " duplicate" } else { "" })
                }
            };
            assert_eq!(judge(Some(5_000.)), last, "{flags:#x}");
            assert_eq!(judge(None), first, "{flags:#x}");
        }
    }

    /// SAM text takes the sequential way.
    #[test]
    fn bam_batches_and_sam_text_give_the_same_metrics() {
        let directory = directory("jumping");
        let path = |name: &str| directory.join(name).to_string_lossy().into_owned();
        let output = path("metrics.txt");
        let run = |inputs: &[String], quality| {
            let mut command = CollectJumpingLibraryMetrics {
                inputs,
                output: &output,
                minimum_mapping_quality: quality,
                tail_limit: 10_000,
                chimera_kb_min: 2_500,
                io: AlignmentIo {
                    policy: "SILENT".to_owned(),
                    ..AlignmentIo::default()
                },
                headers: MetricsFile::new(),
            };
            command.doWork().map_err(|e| e.to_string())?;
            std::fs::read_to_string(&output).map_err(|e| e.to_string())
        };
        let mut pairs = 0;
        for round in 0..12 {
            let (header, reads) = reads("coordinate", 500, round);
            for form in ["bam", "sam"] {
                write(path(&format!("reads.{form}")).as_ref(), &header, &reads);
            }
            for quality in [0, 20] {
                let expected = run(&[path("reads.sam")], quality);
                assert_eq!(run(&[path("reads.bam")], quality), expected);
                let both = [path("reads.bam"), path("reads.sam")];
                let twice = [path("reads.sam"), path("reads.sam")];
                assert_eq!(run(&both, quality), run(&twice, quality));
                let text = expected.unwrap();
                let row = text
                    .lines()
                    .skip_while(|l| !l.starts_with("JUMP_PAIRS"))
                    .nth(1);
                let row: Vec<&str> = row.unwrap().split('\t').collect();
                pairs += usize::from(row[0] != "0" && row[6] != "0" && row[12] != "0");
            }
        }
        let (header, reads) = reads("queryname", 5, 1);
        write(path("reads.bam").as_ref(), &header, &reads);
        assert_eq!(
            run(&[path("reads.bam")], 0).unwrap_err(),
            "picard.PicardException: SAM file must reads.bam must be sorted in coordintate order"
        );
        std::fs::remove_dir_all(directory).unwrap();
        assert!(pairs > 20, "{pairs}");
    }
}
