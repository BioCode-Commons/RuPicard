//! Port of `picard/arrays/illumina/Build37ExtendedIlluminaManifest.java` (owner: T32A).
#![allow(non_snake_case)]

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

use super::{
    build37_extended_illumina_manifest_record::Build37ExtendedIlluminaManifestRecord,
    illumina_manifest::{IlluminaManifest, Parser, borrow_parser},
    illumina_manifest_record::ColumnMap,
};
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use std::{
    ops::{Deref, DerefMut},
    path::Path,
    rc::Rc,
};

pub struct Build37ExtendedIlluminaManifest(IlluminaManifest);
impl Deref for Build37ExtendedIlluminaManifest {
    type Target = IlluminaManifest;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for Build37ExtendedIlluminaManifest {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
impl Build37ExtendedIlluminaManifest {
    pub const EXTENDED_MANIFEST_HEADERS: &'static [&'static str] = EXTENDED;
    pub const EXTENDED_MANIFEST_VERSION_HEADER_NAME: &'static str = VERSION;
    pub const EXTENDED_MANIFEST_TARGET_BUILD_HEADER_NAME: &'static str = "Target Build";
    pub const EXTENDED_MANIFEST_TARGET_REFERENCE_HEADER_NAME: &'static str =
        "Target Reference File";
    pub const EXTENDED_MANIFEST_CLUSTER_FILE_HEADER_NAME: &'static str = "Cluster File";
    pub const EXTENDED_MANIFEST_DBSNP_FILE_HEADER_NAME: &'static str = "dbSNP File";
    pub const EXTENDED_MANIFEST_SUPPORTED_BUILD_HEADER_NAME: &'static str = "Supported Build";
    pub const EXTENDED_MANIFEST_SUPPORTED_REFERENCE_HEADER_NAME: &'static str =
        "Supported Reference File";
    pub const EXTENDED_MANIFEST_SUPPORTED_CHAIN_FILE_HEADER_NAME: &'static str =
        "Supported Chain File";
    pub fn getAllPossibleHeaderNames(&self) -> Vec<&'static str> {
        self.0.getAllPossibleHeaderNames()
    }
    pub fn new(file: impl AsRef<Path>) -> NativeResult<Self> {
        Ok(Self(IlluminaManifest::open(file.as_ref(), None, true)?))
    }
    pub fn extendedIterator(&self) -> ExtendedManifestIterator {
        ExtendedManifestIterator {
            assays: self.getNumAssays(),
            count: 0,
            parser: self.parser.clone(),
            lookup: self.lookup.clone(),
        }
    }
    pub fn getExtendedManifestVersion(&self) -> NativeResult<Option<&str>> {
        let mut version = Some("?");
        for row in self.getHeaderContents() {
            if row[0].as_deref() == Some(VERSION) {
                version = row
                    .get(1)
                    .ok_or_else(|| {
                        exceptions::error(
                            "java.lang.ArrayIndexOutOfBoundsException",
                            "Index 1 out of bounds for length 1",
                        )
                    })?
                    .as_deref();
            }
        }
        Ok(version)
    }
}
pub struct ExtendedManifestIterator {
    count: i32,
    assays: i32,
    parser: Parser,
    lookup: Rc<ColumnMap>,
}
impl ExtendedManifestIterator {
    pub fn hasNext(&mut self) -> NativeResult<bool> {
        Ok(self.count < self.assays && borrow_parser(&self.parser).has_next()?)
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<Build37ExtendedIlluminaManifestRecord> {
        let index = self.count;
        self.count = self.count.wrapping_add(1);
        let line = borrow_parser(&self.parser).next_fields()?;
        Build37ExtendedIlluminaManifestRecord::new(&self.lookup, line, index)
    }
    pub fn remove(&self) -> NativeResult<()> {
        Err(exceptions::without_message("java.lang.UnsupportedOperationException").into())
    }
}
