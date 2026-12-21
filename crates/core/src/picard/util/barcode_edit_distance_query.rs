//! Port of `picard/util/BarcodeEditDistanceQuery.java` (owner: T33C).
// Copyright (c) 2019 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::single_barcode_distance_metric::{SharedBytes, SingleBarcodeDistanceMetric};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::cell::RefCell;
use std::rc::Rc;

/// Each byte array and the array containing the references can be shared independently.
pub type SharedRows = Rc<RefCell<Vec<Option<SharedBytes>>>>;

#[derive(Debug)]
pub struct BarcodeEditDistanceQuery {
    pub barcode_bytes: Option<SharedRows>,
    pub read_subsequence: Option<SharedRows>,
    pub qualities: Option<SharedRows>,
    pub minimum_base_quality: i32,
    pub maximal_interesting_distance: i32,
}

fn row(rows: Option<&SharedRows>, index: i32, field: &str) -> JResult<Option<SharedBytes>> {
    let values = rows
        .ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(
                format!("Cannot load from object array because \"this.{field}\" is null").into(),
            ),
        })?
        .borrow();
    usize::try_from(index)
        .ok()
        .and_then(|i| values.get(i))
        .cloned()
        .ok_or_else(|| JavaException {
            class: "java.lang.ArrayIndexOutOfBoundsException",
            message: Some(
                format!("Index {index} out of bounds for length {}", values.len()).into(),
            ),
        })
}

impl BarcodeEditDistanceQuery {
    pub fn new(
        barcode_bytes: Option<SharedRows>,
        read_subsequence: Option<SharedRows>,
        qualities: Option<SharedRows>,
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

    pub fn get_single_barcode_distance_query(
        &self,
        index: i32,
        previous_mismatch_count: i32,
    ) -> JResult<SingleBarcodeDistanceMetric> {
        // Index in Java argument order. Missing qualities skip the array access entirely.
        let barcode = row(self.barcode_bytes.as_ref(), index, "barcodeBytes")?;
        let read = row(self.read_subsequence.as_ref(), index, "readSubsequence")?;
        let qualities = match &self.qualities {
            Some(values) => row(Some(values), index, "qualities")?,
            None => None,
        };
        SingleBarcodeDistanceMetric::new(
            barcode,
            read,
            qualities,
            self.minimum_base_quality,
            self.maximal_interesting_distance
                .wrapping_sub(previous_mismatch_count),
        )
    }
}
