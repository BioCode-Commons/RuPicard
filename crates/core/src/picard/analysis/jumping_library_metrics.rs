//! Output fields in the declared order of picard.analysis.JumpingLibraryMetrics.
use ruhtsjdk::htsjdk::samtools::metrics::{MetricBase, MetricField};
#[derive(Default, Debug)]
pub struct JumpingLibraryMetrics {
    pub jump_pairs: i64,
    pub jump_duplicate_pairs: i64,
    pub jump_duplicate_pct: f64,
    pub jump_library_size: i64,
    pub jump_mean_insert_size: f64,
    pub jump_stdev_insert_size: f64,
    pub nonjump_pairs: i64,
    pub nonjump_duplicate_pairs: i64,
    pub nonjump_duplicate_pct: f64,
    pub nonjump_library_size: i64,
    pub nonjump_mean_insert_size: f64,
    pub nonjump_stdev_insert_size: f64,
    pub chimeric_pairs: i64,
    pub fragments: i64,
    pub pct_jumps: f64,
    pub pct_nonjumps: f64,
    pub pct_chimeras: f64,
}
impl JumpingLibraryMetrics {
    pub fn as_metric(&self) -> MetricBase {
        MetricBase::withFields(
            "picard.analysis.JumpingLibraryMetrics",
            vec![
                MetricField::new("JUMP_PAIRS", self.jump_pairs),
                MetricField::new("JUMP_DUPLICATE_PAIRS", self.jump_duplicate_pairs),
                MetricField::new("JUMP_DUPLICATE_PCT", self.jump_duplicate_pct),
                MetricField::new("JUMP_LIBRARY_SIZE", self.jump_library_size),
                MetricField::new("JUMP_MEAN_INSERT_SIZE", self.jump_mean_insert_size),
                MetricField::new("JUMP_STDEV_INSERT_SIZE", self.jump_stdev_insert_size),
                MetricField::new("NONJUMP_PAIRS", self.nonjump_pairs),
                MetricField::new("NONJUMP_DUPLICATE_PAIRS", self.nonjump_duplicate_pairs),
                MetricField::new("NONJUMP_DUPLICATE_PCT", self.nonjump_duplicate_pct),
                MetricField::new("NONJUMP_LIBRARY_SIZE", self.nonjump_library_size),
                MetricField::new("NONJUMP_MEAN_INSERT_SIZE", self.nonjump_mean_insert_size),
                MetricField::new("NONJUMP_STDEV_INSERT_SIZE", self.nonjump_stdev_insert_size),
                MetricField::new("CHIMERIC_PAIRS", self.chimeric_pairs),
                MetricField::new("FRAGMENTS", self.fragments),
                MetricField::new("PCT_JUMPS", self.pct_jumps),
                MetricField::new("PCT_NONJUMPS", self.pct_nonjumps),
                MetricField::new("PCT_CHIMERAS", self.pct_chimeras),
            ],
        )
    }
}
