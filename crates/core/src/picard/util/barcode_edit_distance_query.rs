//! Port of `picard/util/BarcodeEditDistanceQuery.java` (owner: T33C).
// Copyright (c) 2019 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::single_barcode_distance_metric::SingleBarcodeDistanceMetric;
use crate::helpers::exceptions;
use rupicard_jdk::java::lang::throwable::JResult;

/// The arrays belong to the caller. Each has one entry per barcode of a cluster.
#[derive(Clone, Copy, Debug)]
pub struct BarcodeEditDistanceQuery<'a> {
    pub barcode_bytes: &'a [Vec<u8>],
    pub read_subsequence: &'a [&'a [u8]],
    pub qualities: Option<&'a [&'a [u8]]>,
    pub minimum_base_quality: i32,
    pub maximal_interesting_distance: i32,
}

fn row<T: AsRef<[u8]>>(rows: &[T], index: usize) -> JResult<&[u8]> {
    rows.get(index).map(AsRef::as_ref).ok_or_else(|| {
        exceptions::error(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {}", rows.len()),
        )
    })
}

impl<'a> BarcodeEditDistanceQuery<'a> {
    pub fn new(
        barcode_bytes: &'a [Vec<u8>],
        read_subsequence: &'a [&'a [u8]],
        qualities: Option<&'a [&'a [u8]]>,
        minimum_base_quality: i32,
        maximal_interesting_distance: i32,
    ) -> Self {
        Self {
            barcode_bytes,
            read_subsequence,
            qualities,
            minimum_base_quality,
            maximal_interesting_distance,
        }
    }

    #[inline]
    pub fn get_single_barcode_distance_query(
        &self,
        index: usize,
        previous_mismatch_count: i32,
    ) -> JResult<SingleBarcodeDistanceMetric<'a>> {
        Ok(SingleBarcodeDistanceMetric::new(
            row(self.barcode_bytes, index)?,
            row(self.read_subsequence, index)?,
            self.qualities.map(|rows| row(rows, index)).transpose()?,
            self.minimum_base_quality,
            self.maximal_interesting_distance
                .wrapping_sub(previous_mismatch_count),
        ))
    }
}
