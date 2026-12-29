//! Port of picard/illumina/parser/CycleIlluminaFileMap.java.
#![allow(non_snake_case)]

use super::illumina_file_map::{IlluminaFileMap, IntegerRef, Tiles, integer};
use crate::helpers::exceptions::{self, null};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    collections::BTreeMap,
    ops::{Deref, DerefMut},
};

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct CycleIlluminaFileMap(BTreeMap<IntegerRef, IlluminaFileMap>);

impl Deref for CycleIlluminaFileMap {
    type Target = BTreeMap<IntegerRef, IlluminaFileMap>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for CycleIlluminaFileMap {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

fn mismatch(kind: &str, expected: usize, actual: usize) -> JavaException {
    exceptions::error(
        "picard.PicardException",
        format!(
            "Expected CycledIlluminaFileMap to contain {expected} {kind} but only {actual} were found!"
        ),
    )
}

impl CycleIlluminaFileMap {
    pub fn new() -> Self {
        Self::default()
    }

    /// Pass the cycle set in its iteration order. A null element is only
    /// unboxed when reached, after earlier template lookups and filters.
    pub fn keep(
        &self,
        tilesToKeep: Tiles<'_>,
        cycles: Option<&[Option<IntegerRef>]>,
    ) -> JResult<Self> {
        let mut result = Self::new();
        if let Some(cycles) = cycles {
            for key in cycles {
                let cycle = key.as_deref().copied().ok_or_else(|| null(
                    r#"Cannot invoke "java.lang.Integer.intValue()" because the return value of "java.util.Iterator.next()" is null"#
                ))?;
                if let Some(template) = self.get(&cycle) {
                    result.insert(integer(cycle), template.keep(tilesToKeep)?);
                }
            }
        }
        Ok(result)
    }

    pub fn assertValid(
        &self,
        expectedTiles: Tiles<'_>,
        expectedCycles: Option<&[i32]>,
    ) -> JResult<()> {
        let cycles = expectedCycles.ok_or_else(|| {
            null(r#"Cannot read the array length because "expectedCycles" is null"#)
        })?;
        if self.len() != cycles.len() {
            return Err(mismatch("cycles", cycles.len(), self.len()));
        }
        // The first entry alone is inspected. Do not validate subsequent
        // tiles, cycle IDs, file sizes or missing files.
        let (_, files) = self.first_key_value().ok_or_else(|| null(
            r#"Cannot invoke "java.util.Map$Entry.getValue()" because the return value of "picard.illumina.parser.CycleIlluminaFileMap.firstEntry()" is null"#
        ))?;
        let actual = files.len();
        let tiles = expectedTiles.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.size()" because "expectedTiles" is null"#)
        })?;
        if actual != tiles.len() {
            return Err(mismatch("tiles", tiles.len(), actual));
        }
        Ok(())
    }
}
