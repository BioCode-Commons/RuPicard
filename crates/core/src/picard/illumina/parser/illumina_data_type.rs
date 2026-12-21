//! Port of `picard/illumina/parser/IlluminaDataType.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum IlluminaDataType {
    Position,
    BaseCalls,
    QualityScores,
    PF,
    Barcodes,
}

impl IlluminaDataType {
    pub const VALUES: [Self; 5] = [
        Self::Position,
        Self::BaseCalls,
        Self::QualityScores,
        Self::PF,
        Self::Barcodes,
    ];

    pub fn ordinal(self) -> i32 {
        self as i32
    }

    pub fn name(self) -> &'static str {
        match self {
            Self::Position => "Position",
            Self::BaseCalls => "BaseCalls",
            Self::QualityScores => "QualityScores",
            Self::PF => "PF",
            Self::Barcodes => "Barcodes",
        }
    }
}
