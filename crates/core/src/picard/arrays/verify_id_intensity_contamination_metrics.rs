//! Port of picard/arrays/VerifyIDIntensityContaminationMetrics.java (owner T07).

use ruhtsjdk::htsjdk::samtools::util::FormatValue;

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct VerifyIDIntensityContaminationMetrics {
    pub ID: i32,
    pub PCT_MIX: f64,
    pub LLK: f64,
    pub LLK0: f64,
}

impl VerifyIDIntensityContaminationMetrics {
    pub const BEAN: &'static str = "picard.arrays.VerifyIDIntensityContaminationMetrics";
    pub const COLUMNS: [&'static str; 4] = ["ID", "PCT_MIX", "LLK", "LLK0"];

    pub fn into_values(self) -> [FormatValue; 4] {
        [
            self.ID.into(),
            self.PCT_MIX.into(),
            self.LLK.into(),
            self.LLK0.into(),
        ]
    }
}
