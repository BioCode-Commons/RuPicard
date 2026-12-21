//! Two-pass insert-size and pair-orientation metrics for Picard 3.5.0.
use super::jumping_library_metrics::JumpingLibraryMetrics;
use crate::{
    helpers::hts_records::AlignmentIo,
    picard::{
        cmdline::command_line_program::NativeResult, sam::duplication_metrics::DuplicationMetrics,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SamPairUtil, SamReader, SortOrder,
    metrics::MetricsFile,
    util::{Histogram, IOUtil},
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
        .ok_or_else(|| "NullPointerException: estimateLibrarySize returned null".into())
    }
}
#[allow(non_snake_case)]
impl CollectJumpingLibraryMetrics<'_> {
    const SAMPLE_FOR_MODE: usize = 50000;
    fn passes_quality(&self, r: &SAMRecord) -> NativeResult<bool> {
        // Picard checks the mate tag before MAPQ, so a malformed tag still raises an error.
        Ok(r.getIntegerAttribute("MQ")?
            .is_none_or(|q| q >= self.minimum_mapping_quality)
            && r.getMappingQuality() >= self.minimum_mapping_quality)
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
                return Err(
                    format!("SAM file must {name} must be sorted in coordintate order").into(),
                );
            }
            for item in reader.iterator()? {
                let r = item?;
                if !r.getFirstOfPairFlag()? {
                    continue;
                }
                if r.getReadUnmappedFlag() {
                    if !r.getMateUnmappedFlag()? {
                        fragments = fragments.wrapping_add(1);
                        continue;
                    }
                    if r.getReferenceIndex()? == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX {
                        break;
                    }
                    continue;
                }
                if r.getMateUnmappedFlag()? {
                    fragments = fragments.wrapping_add(1);
                    continue;
                }
                if !self.passes_quality(&r)? {
                    continue;
                }
                let size = r.getInferredInsertSize().wrapping_abs();
                if f64::from(size) > minimum {
                    large = large.wrapping_add(1)
                } else if r.getMateNegativeStrandFlag()? == r.getReadNegativeStrandFlag() {
                    tandem = tandem.wrapping_add(1)
                } else if r.getMateReferenceIndex()? != r.getReferenceIndex()? {
                    cross = cross.wrapping_add(1)
                } else {
                    match SamPairUtil::getPairOrientation(&r)? {
                        PairOrientation::RF => outies.add(size, r.getDuplicateReadFlag()),
                        PairOrientation::FR => innies.add(size, r.getDuplicateReadFlag()),
                        _ => return Err("This should never happen".into()),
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
        self.headers.writeFile(self.output)?;
        Ok(())
    }
    fn getOutieMode(&self) -> NativeResult<f64> {
        let sample_per_file = Self::SAMPLE_FOR_MODE
            .checked_div(self.inputs.len())
            .ok_or("ArithmeticException: / by zero")?;
        let mut sizes = Histogram::new();
        for f in self.inputs {
            let mut reader = self.io.reader(f)?;
            let mut sampled = 0;
            for item in reader.iterator()? {
                if sampled >= sample_per_file {
                    break;
                }
                let r = item?;
                if !r.getFirstOfPairFlag()? {
                    continue;
                }
                if r.getReadUnmappedFlag()
                    && r.getReferenceIndex()? == SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX
                {
                    break;
                }
                if r.getReadUnmappedFlag() || r.getMateUnmappedFlag()? {
                    continue;
                }
                if self.passes_quality(&r)?
                    && r.getMateNegativeStrandFlag()? != r.getReadNegativeStrandFlag()
                    && r.getMateReferenceIndex()? == r.getReferenceIndex()?
                    && SamPairUtil::getPairOrientation(&r)? == PairOrientation::RF
                {
                    sizes.increment(r.getInferredInsertSize().wrapping_abs());
                    sampled += 1;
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
