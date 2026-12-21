//! Port of `picard/illumina/parser/IlluminaMetricsCode.java` (owner: T33A).

use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct IlluminaMetricsCode {
    ordinal: i32,
    name: &'static str,
    metrics_code: i32,
}

impl IlluminaMetricsCode {
    pub const DENSITY_ID: Self = Self::new(0, "DENSITY_ID", 100);
    pub const CLUSTER_ID: Self = Self::new(1, "CLUSTER_ID", 102);
    pub const PHASING_BASE: Self = Self::new(2, "PHASING_BASE", 200);
    pub const PREPHASING_BASE: Self = Self::new(3, "PREPHASING_BASE", 201);
    pub const VALUES: [Self; 4] = [
        Self::DENSITY_ID,
        Self::CLUSTER_ID,
        Self::PHASING_BASE,
        Self::PREPHASING_BASE,
    ];

    const fn new(ordinal: i32, name: &'static str, metrics_code: i32) -> Self {
        Self {
            ordinal,
            name,
            metrics_code,
        }
    }

    pub fn name(self) -> &'static str {
        self.name
    }

    pub fn ordinal(self) -> i32 {
        self.ordinal
    }

    pub fn get_phasing_code(
        read_descriptor_index: i32,
        phasing_type: Option<Self>,
    ) -> JResult<i32> {
        if !Self::is_phasing(phasing_type)? {
            return Err(JavaException {
                class: "java.lang.IllegalArgumentException",
                message: Some("phasingType must be PHASING_BASE or PREPHASING_BASE".into()),
            });
        }
        // Picard accepts every signed descriptor index, including negative values.
        let code = phasing_type
            .expect("is_phasing checked the enum")
            .get_metrics_code();
        Ok(code.wrapping_add(read_descriptor_index.wrapping_mul(2)))
    }

    pub fn is_phasing(metrics_code: Option<Self>) -> JResult<bool> {
        let code = metrics_code.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(
                r#"Cannot invoke "picard.illumina.parser.IlluminaMetricsCode.equals(Object)" because "metricsCode" is null"#.into()
            ),
        })?;
        Ok(matches!(code, Self::PHASING_BASE | Self::PREPHASING_BASE))
    }

    pub fn get_metrics_code(self) -> i32 {
        self.metrics_code
    }
}
