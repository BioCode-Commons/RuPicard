//! Port of `picard/arrays/illumina/Build37ExtendedIlluminaManifest.java` (owner: T32A).

pub(in crate::picard::arrays) const EXTENDED: &[&str] = &[
    "build37Chr",
    "build37Pos",
    "build37RefAllele",
    "build37AlleleA",
    "build37AlleleB",
    "build37Rsid",
    "build37Flag",
];
pub(in crate::picard::arrays) const VERSION: &str = "CreateExtendedIlluminaManifest.version";
