//! Port of `picard/illumina/parser/IlluminaData.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.

pub use crate::picard::util::barcode_edit_distance_query::SharedRows;
use rupicard_jdk::java::lang::throwable::JResult;

/// Marker shared by the independent capabilities of an Illumina parser result.
pub trait IlluminaData {}

pub trait PositionalData: IlluminaData {
    // CBCL position information can still be unset when queried.
    fn get_x_coordinate(&self) -> JResult<i32>;
    fn get_y_coordinate(&self) -> JResult<i32>;
}

pub trait BaseData: IlluminaData {
    fn get_bases(&self) -> SharedRows;
}

pub trait QualityData: IlluminaData {
    fn get_qualities(&self) -> SharedRows;
}

pub trait PfData: IlluminaData {
    fn is_pf(&self) -> bool;
}

/// Stored barcodes borrow from their record. A streaming barcode may have
/// to consume input, and can fail when the value is requested.
pub trait BarcodeOutput {
    type Value<'a>;
}

pub enum StoredBarcode {}
impl BarcodeOutput for StoredBarcode {
    type Value<'a> = Option<&'a str>;
}

pub trait BarcodeData<Output: BarcodeOutput = StoredBarcode>: IlluminaData {
    fn get_barcode(&self) -> Output::Value<'_>;
}
