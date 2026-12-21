//! Port of `picard/illumina/parser/readers/FilterFileReader.java` (owner: T33A).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::m_map_backed_iterator_factory::{
    BinaryFileIterator, MMapBackedIteratorFactory, absolute_path, require_file,
};
use crate::picard::util::unsigned_type_util::u_int_to_long;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::path::Path;

#[derive(Debug)]
pub struct FilterFileReader {
    bb_iterator: BinaryFileIterator<i8>,
    pub version: i32,
    pub num_clusters: i64,
    current_cluster: i32,
}

impl FilterFileReader {
    const HEADER_SIZE: i32 = 12;
    pub const EXPECTED_VERSION: i32 = 3;
    const FAILED_FILTER: i8 = 0;
    const PASSED_FILTER: i8 = 1;

    pub fn new(file: impl AsRef<Path>) -> JResult<Self> {
        let bb_iterator = MMapBackedIteratorFactory::get_byte_iterator(Self::HEADER_SIZE, file)?;
        let header = bb_iterator.get_header_bytes();
        for (index, &byte) in header[..4].iter().enumerate() {
            if byte != 0 {
                return Err(JavaException {
                    class: "picard.PicardException",
                    message: Some(format!(
                        "The first four bytes of a Filter File should be 0 but byte {index} was {} in file {}",
                        byte as i8, absolute_path(bb_iterator.get_file()).display()
                    ).into()),
                });
            }
        }
        let version = i32::from_le_bytes(header[4..8].try_into().unwrap());
        if version != Self::EXPECTED_VERSION {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(
                    format!(
                        "Expected version is {} but version found was {version} in file {}",
                        Self::EXPECTED_VERSION,
                        absolute_path(bb_iterator.get_file()).display()
                    )
                    .into(),
                ),
            });
        }
        let num_clusters = u_int_to_long(i32::from_le_bytes(header[8..12].try_into().unwrap()));
        bb_iterator.assert_total_elements_equal(num_clusters)?;
        Ok(Self {
            bb_iterator,
            version,
            num_clusters,
            current_cluster: 0,
        })
    }

    pub fn try_new(file: Option<&Path>) -> JResult<Self> {
        Self::new(require_file(file)?)
    }

    pub fn has_next(&self) -> bool {
        i64::from(self.current_cluster) < self.num_clusters
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<bool> {
        let value = self.bb_iterator.next()?;
        self.current_cluster = self.current_cluster.wrapping_add(1);
        match value {
            Self::PASSED_FILTER => Ok(true),
            Self::FAILED_FILTER => Ok(false),
            // Integer.toHexString promotes a negative byte to a signed int first.
            _ => Err(JavaException {
                class: "picard.PicardException",
                message: Some(
                    format!(
                        "Didn't recognize PF Byte (0x{:02x}) for element ({}) in file({})",
                        i32::from(value),
                        self.current_cluster,
                        absolute_path(self.bb_iterator.get_file()).display()
                    )
                    .into(),
                ),
            }),
        }
    }

    pub fn skip_records(&mut self, num_to_skip: i32) -> JResult<()> {
        // Picard advances only the byte buffer. hasNext still counts next calls.
        self.bb_iterator.skip_elements(num_to_skip)
    }

    pub fn remove(&self) -> JResult<()> {
        Err(JavaException {
            class: "java.lang.UnsupportedOperationException",
            message: None,
        })
    }
}
