//! Port of `picard/illumina/parser/IlluminaData.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.

use crate::helpers::exceptions::Outcome;
use rupicard_jdk::java::lang::throwable::JResult;

/// Marker shared by the independent capabilities of an Illumina parser result.
pub trait IlluminaData {}

pub trait PositionalData: IlluminaData {
    // CBCL position information can still be unset when queried.
    fn get_x_coordinate(&self) -> JResult<i32>;
    fn get_y_coordinate(&self) -> JResult<i32>;
}

/// Picard returns the arrays of all reads and the caller keeps them. Here the
/// caller takes the bytes of one read out of the record.
pub trait BaseData: IlluminaData {
    fn get_bases(&mut self, read: usize) -> Option<Vec<u8>>;
}

pub trait QualityData: IlluminaData {
    fn get_qualities(&mut self, read: usize) -> Option<Vec<u8>>;
}

pub trait PfData: IlluminaData {
    fn is_pf(&self) -> bool;
}

pub trait BarcodeData: IlluminaData {
    fn get_barcode(&mut self) -> Outcome<Option<String>>;
}
