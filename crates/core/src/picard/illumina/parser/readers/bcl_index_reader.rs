//! Port of `picard/illumina/parser/readers/BclIndexReader.java` (owner: T33A).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::m_map_backed_iterator_factory::{
    BinaryFileIterator, MMapBackedIteratorFactory, absolute_path, file_path,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::path::{Path, PathBuf};

#[derive(Debug)]
pub struct BclIndexReader {
    bci_iterator: BinaryFileIterator<i64>,
    num_tiles: i32,
    bci_file: PathBuf,
    next_record_number: i32,
}

impl BclIndexReader {
    const BCI_HEADER_SIZE: i32 = 8;
    const BCI_VERSION: i32 = 0;

    pub fn new(bcl_file: impl AsRef<Path>) -> JResult<Self> {
        let mut bci_file = absolute_path(&file_path(bcl_file.as_ref()));
        bci_file.as_mut_os_string().push(".bci");
        let bci_iterator =
            MMapBackedIteratorFactory::get_long_iterator(Self::BCI_HEADER_SIZE, &bci_file)?;
        let header = bci_iterator.get_header_bytes();
        let actual_version = i32::from_le_bytes(header[..4].try_into().unwrap());
        if actual_version != Self::BCI_VERSION {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(
                    format!(
                        "Unexpected version number {actual_version} in {}",
                        bci_file.display()
                    )
                    .into(),
                ),
            });
        }
        let num_tiles = i32::from_le_bytes(header[4..8].try_into().unwrap());
        Ok(Self {
            bci_iterator,
            num_tiles,
            bci_file,
            next_record_number: 0,
        })
    }

    pub fn try_new(file: Option<&Path>) -> JResult<Self> {
        Self::new(file.ok_or_else(|| {
            JavaException {
                class: "java.lang.NullPointerException",
                message: Some(
                    "Cannot invoke \"java.io.File.getAbsolutePath()\" because \"bclFile\" is null"
                        .into(),
                ),
            }
        })?)
    }

    pub fn get_num_tiles(&self) -> i32 {
        self.num_tiles
    }

    pub fn get(&mut self, record_number: i32) -> JResult<i64> {
        if record_number < self.next_record_number {
            return Err(JavaException {
                class: "java.lang.IllegalArgumentException",
                message: Some("Can only read forward".into()),
            });
        }
        if record_number > self.next_record_number {
            self.bci_iterator
                .skip_elements(record_number.wrapping_sub(self.next_record_number))?;
            self.next_record_number = record_number;
        }
        // A failed skip leaves the counter unchanged, but a buffer underflow consumes it.
        self.next_record_number = self.next_record_number.wrapping_add(1);
        self.bci_iterator.get_element()
    }

    pub fn get_bci_file(&self) -> &Path {
        &self.bci_file
    }
}
