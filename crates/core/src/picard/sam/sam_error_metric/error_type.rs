//! Port of picard/sam/SamErrorMetric/ErrorType.java.

use super::{
    base_calculator::BaseCalculator, base_error_aggregation::Covariate,
    base_error_metric::BaseErrorMetric, indel_error_calculator::IndelErrorCalculator,
    indel_error_metric::IndelErrorMetric, overlapping_error_metric::OverlappingErrorMetric,
    overlapping_reads_error_calculator::OverlappingReadsErrorCalculator,
    simple_error_calculator::SimpleErrorCalculator,
};
use crate::helpers::exceptions;
use ruhtsjdk::htsjdk::samtools::{reference::SAMLocusAndReference, util::RecordAndOffset};
use rupicard_jdk::java::lang::throwable::JResult;

/// The three concrete return types of Supplier<? extends BaseCalculator>.
pub enum ErrorCalculator {
    Simple(SimpleErrorCalculator),
    Overlapping(OverlappingReadsErrorCalculator),
    Indel(IndelErrorCalculator),
}
pub enum CalculatedMetric {
    Simple(BaseErrorMetric),
    Overlapping(OverlappingErrorMetric),
    Indel(IndelErrorMetric),
}
impl Covariate for CalculatedMetric {
    fn set_covariate(&mut self, value: Option<String>) {
        match self {
            Self::Simple(x) => x.set_covariate(value),
            Self::Overlapping(x) => x.set_covariate(value),
            Self::Indel(x) => x.set_covariate(value),
        }
    }
}
impl BaseCalculator for ErrorCalculator {
    type Metric = CalculatedMetric;
    fn getSuffix(&self) -> &'static str {
        match self {
            Self::Simple(x) => x.getSuffix(),
            Self::Overlapping(x) => x.getSuffix(),
            Self::Indel(x) => x.getSuffix(),
        }
    }
    fn getMetric(&self) -> Self::Metric {
        match self {
            Self::Simple(x) => CalculatedMetric::Simple(x.getMetric()),
            Self::Overlapping(x) => CalculatedMetric::Overlapping(x.getMetric()),
            Self::Indel(x) => CalculatedMetric::Indel(x.getMetric()),
        }
    }
    fn addBase(&mut self, at: &RecordAndOffset, locus: &SAMLocusAndReference) -> JResult<()> {
        match self {
            Self::Simple(x) => x.addBase(at, locus),
            Self::Overlapping(x) => x.addBase(at, locus),
            Self::Indel(x) => x.addBase(at, locus),
        }
    }
    fn addCounts(&mut self, other: &Self) {
        match (self, other) {
            (Self::Simple(x), Self::Simple(y)) => x.addCounts(y),
            (Self::Overlapping(x), Self::Overlapping(y)) => x.addCounts(y),
            (Self::Indel(x), Self::Indel(y)) => x.addCounts(y),
            _ => unreachable!("both are of the same class"),
        }
    }
}

#[derive(Debug)]
pub struct ErrorSupplier(pub(super) fn() -> ErrorCalculator);
impl ErrorSupplier {
    pub fn get(&self) -> ErrorCalculator {
        (self.0)()
    }
}
static SIMPLE: ErrorSupplier =
    ErrorSupplier(|| ErrorCalculator::Simple(SimpleErrorCalculator::new()));
static OVERLAP: ErrorSupplier =
    ErrorSupplier(|| ErrorCalculator::Overlapping(OverlappingReadsErrorCalculator::new()));
static INDEL: ErrorSupplier = ErrorSupplier(|| ErrorCalculator::Indel(IndelErrorCalculator::new()));

/// Only the three declared constants can be constructed. Identity and
/// comparison use declaration order, never the address of the factory.
#[derive(Clone, Copy, Debug)]
pub struct ErrorType {
    ordinal: u8,
    name: &'static str,
    supplier: &'static ErrorSupplier,
    doc: &'static str,
}
impl PartialEq for ErrorType {
    fn eq(&self, other: &Self) -> bool {
        self.ordinal == other.ordinal
    }
}
impl Eq for ErrorType {}
impl PartialOrd for ErrorType {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for ErrorType {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.ordinal.cmp(&other.ordinal)
    }
}
impl std::hash::Hash for ErrorType {
    fn hash<H: std::hash::Hasher>(&self, h: &mut H) {
        self.ordinal.hash(h)
    }
}
#[allow(non_snake_case)]
impl ErrorType {
    pub const ERROR: Self = Self::new(
        0,
        "ERROR",
        &SIMPLE,
        "Collects the average (SNP) error at the bases provided.",
    );
    pub const OVERLAPPING_ERROR: Self = Self::new(
        1,
        "OVERLAPPING_ERROR",
        &OVERLAP,
        concat!(
            "Only considers bases from the overlapping parts of reads from the same template. ",
            "For those bases, it calculates the error that can be attributable to pre-sequencing, versus during-sequencing."
        ),
    );
    pub const INDEL_ERROR: Self = Self::new(
        2,
        "INDEL_ERROR",
        &INDEL,
        "Collects insertion and deletion errors at the bases provided.",
    );
    const fn new(
        ordinal: u8,
        name: &'static str,
        supplier: &'static ErrorSupplier,
        doc: &'static str,
    ) -> Self {
        Self {
            ordinal,
            name,
            supplier,
            doc,
        }
    }
    pub fn values() -> [Self; 3] {
        [Self::ERROR, Self::OVERLAPPING_ERROR, Self::INDEL_ERROR]
    }
    pub fn ordinal(self) -> i32 {
        i32::from(self.ordinal)
    }
    pub fn name(self) -> &'static str {
        self.name
    }
    pub fn valueOf(name: Option<&str>) -> JResult<Self> {
        let name = name
            .ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Name is null"))?;
        Self::values()
            .into_iter()
            .find(|x| x.name() == name)
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.IllegalArgumentException",
                    format!("No enum constant picard.sam.SamErrorMetric.ErrorType.{name}"),
                )
            })
    }
    pub fn getErrorSupplier(self) -> &'static ErrorSupplier {
        self.supplier
    }
    pub fn getHelpDoc(self) -> String {
        format!(
            "{} Suffix is: '{}'.",
            self.doc,
            self.getErrorSupplier().get().getSuffix()
        )
    }
}
impl std::fmt::Display for ErrorType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}
