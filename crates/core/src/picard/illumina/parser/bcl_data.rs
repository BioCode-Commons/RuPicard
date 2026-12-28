//! Port of `picard/illumina/parser/BclData.java` (owner: T33A).

use super::illumina_data::{BaseData, IlluminaData, QualityData, SharedRows};
use super::read_data::SharedBytes;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::cell::RefCell;
use std::rc::Rc;

#[derive(Debug)]
pub struct BclData {
    pub bases: SharedRows,
    pub qualities: SharedRows,
}

fn reserve_array<T>(length: usize) -> JResult<Vec<T>> {
    if length >= (i32::MAX - 1) as usize {
        return Err(JavaException {
            class: "java.lang.OutOfMemoryError",
            message: Some("Requested array size exceeds VM limit".into()),
        });
    }
    let mut array = Vec::new();
    array.try_reserve_exact(length).map_err(|_| JavaException {
        class: "java.lang.OutOfMemoryError",
        message: Some("Java heap space".into()),
    })?;
    Ok(array)
}

fn byte_array(length: i32) -> JResult<SharedBytes> {
    let n = usize::try_from(length).map_err(|_| JavaException {
        class: "java.lang.NegativeArraySizeException",
        message: Some(length.to_string().into()),
    })?;
    let mut bytes = reserve_array(n)?;
    bytes.resize(n, 0);
    Ok(crate::picard::illumina::parser::read_data::SharedBytes::new(bytes))
}

impl BclData {
    pub fn new(output_lengths: Option<&[i32]>) -> JResult<Self> {
        let lengths = output_lengths.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(r#"Cannot read the array length because "outputLengths" is null"#.into()),
        })?;
        let mut bases = reserve_array(lengths.len())?;
        let mut qualities = reserve_array(lengths.len())?;
        // Allocate each pair in input order. Even empty reads get two distinct arrays.
        for &length in lengths {
            bases.push(Some(byte_array(length)?));
            qualities.push(Some(byte_array(length)?));
        }
        Ok(Self {
            bases: Rc::new(RefCell::new(bases)),
            qualities: Rc::new(RefCell::new(qualities)),
        })
    }
}

impl IlluminaData for BclData {}

impl BaseData for BclData {
    fn get_bases(&self) -> SharedRows {
        Rc::clone(&self.bases)
    }
}

impl QualityData for BclData {
    fn get_qualities(&self) -> SharedRows {
        Rc::clone(&self.qualities)
    }
}
