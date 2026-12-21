//! Port of `picard/illumina/DistanceMetric.java` (owner: T33C).
// Copyright (c) 2019 The Broad Institute. See licenses/picard-LICENSE.txt.

use crate::picard::util::{
    barcode_edit_distance_query::BarcodeEditDistanceQuery,
    single_barcode_distance_metric::SingleBarcodeDistanceMetric,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

/// The three anonymous enum subclasses each override the single-barcode operation.
trait SingleDistance {
    fn distance0(edit_distance: &SingleBarcodeDistanceMetric) -> JResult<i32>;
}

struct Hamming;
struct LenientHamming;
struct Free;

impl SingleDistance for Hamming {
    fn distance0(edit_distance: &SingleBarcodeDistanceMetric) -> JResult<i32> {
        edit_distance.hamming_distance()
    }
}

impl SingleDistance for LenientHamming {
    fn distance0(edit_distance: &SingleBarcodeDistanceMetric) -> JResult<i32> {
        edit_distance.lenient_hamming_distance()
    }
}

impl SingleDistance for Free {
    fn distance0(edit_distance: &SingleBarcodeDistanceMetric) -> JResult<i32> {
        edit_distance.free_distance()
    }
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
enum Kind {
    Hamming,
    LenientHamming,
    Free,
}

#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct DistanceMetric {
    kind: Kind,
    help_string: &'static str,
}

impl DistanceMetric {
    pub const HAMMING: Self = Self::new(
        Kind::Hamming,
        concat!(
            "Hamming distance: The n-th base in the read is compared against the n-th base in the barcode. ",
            "Unequal bases and low quality bases are considered mismatches. No-call read-bases are not considered mismatches. ",
        ),
    );

    pub const LENIENT_HAMMING: Self = Self::new(
        Kind::LenientHamming,
        concat!(
            "Leniant Hamming distance: The n-th base in the read is compared against the n-th base in the barcode. ",
            "Unequal bases are considered mismatches. No-call read-bases, or those with low quality are not considered mismatches.",
        ),
    );

    pub const FREE: Self = Self::new(
        Kind::Free,
        concat!(
            "FREE Metric: A Levenshtein-like metric that performs a simple Smith-Waterman with mismatch, gap open, ",
            "and gap extend costs all equal to 1. ",
            "Insertions or deletions at the ends of the read or barcode do not count toward the distance. ",
            "No-call read-bases, or those with low quality are not considered mismatches.",
        ),
    );

    pub const VALUES: [Self; 3] = [Self::HAMMING, Self::LENIENT_HAMMING, Self::FREE];

    const fn new(kind: Kind, help_string: &'static str) -> Self {
        Self { kind, help_string }
    }

    pub fn ordinal(self) -> i32 {
        self.kind as i32
    }

    pub fn name(self) -> &'static str {
        match self.kind {
            Kind::Hamming => "HAMMING",
            Kind::LenientHamming => "LENIENT_HAMMING",
            Kind::Free => "FREE",
        }
    }

    pub fn distance(&self, edit_distance: Option<&BarcodeEditDistanceQuery>) -> JResult<i32> {
        let query = edit_distance.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(
                r#"Cannot read field "barcodeBytes" because "editDistance" is null"#.into(),
            ),
        })?;
        let barcodes = query.barcode_bytes.as_ref().ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(
                r#"Cannot read the array length because "editDistance.barcodeBytes" is null"#
                    .into(),
            ),
        })?;
        let distance0 = match self.kind {
            Kind::Hamming => Hamming::distance0,
            Kind::LenientHamming => LenientHamming::distance0,
            Kind::Free => Free::distance0,
        };
        // A cutoff can leave later rows unvisited, even if they would have thrown.
        let mut mismatches = 0_i32;
        for j in 0..barcodes.borrow().len() as i32 {
            let single = query.get_single_barcode_distance_query(j, mismatches)?;
            mismatches = mismatches.wrapping_add(distance0(&single)?);
            if mismatches > query.maximal_interesting_distance {
                return Ok(mismatches);
            }
        }
        Ok(mismatches)
    }

    pub fn get_help_doc(&self) -> &'static str {
        self.help_string
    }
}
