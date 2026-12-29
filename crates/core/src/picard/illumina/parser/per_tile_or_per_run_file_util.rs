//! Port of `picard/illumina/parser/PerTileOrPerRunFileUtil.java` (owner: T33A).
#![allow(non_snake_case)]
use super::{
    illumina_file_map::{FileRef, integer},
    parameterized_file_util::{BoxedFaker, FileUtil, Pattern},
    per_tile_file_util::PerTileFileUtil as Base,
    pos_parser::SupportedIlluminaFormat,
};
use crate::helpers::exceptions::{self, Outcome};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{
    ops::{Deref, DerefMut},
    path::Path,
    sync::Arc,
};

pub struct PerTileOrPerRunFileUtil {
    inner: Base,
    runFile: Option<FileRef>,
}
impl Deref for PerTileOrPerRunFileUtil {
    type Target = Base;
    fn deref(&self) -> &Base {
        &self.inner
    }
}
impl DerefMut for PerTileOrPerRunFileUtil {
    fn deref_mut(&mut self) -> &mut Base {
        &mut self.inner
    }
}
fn parent(p: &Path) -> Option<&Path> {
    p.parent().filter(|dir| !dir.as_os_str().is_empty())
}
impl PerTileOrPerRunFileUtil {
    pub fn new(
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<BoxedFaker>,
        lane: i32,
    ) -> JResult<Self> {
        let inner = Base::new(extension, base, faker, lane)?;
        let pattern = Pattern::compile(&format!("^s{}$", extension.unwrap_or("null")))?;
        let runFile = inner
            .getRunFile(inner.base.as_deref().and_then(parent), Some(&pattern))?
            .map(Arc::new);
        Ok(Self { inner, runFile })
    }

    pub fn setTilesForPerRunFile(&mut self, tiles: &[Option<i32>]) -> JResult<()> {
        if let Some(file) = self.runFile.as_ref() {
            for &key in tiles {
                let key = key
                    .ok_or_else(|| exceptions::without_message("java.lang.NullPointerException"))?;
                let file = Some(file.clone());
                self.inner.fileMap.insert(integer(key), file);
            }
            self.inner.tiles = Some(tiles.to_vec());
        }
        Ok(())
    }
    pub fn checkTileCount(&self) -> bool {
        self.runFile.is_none()
    }
}
impl FileUtil for PerTileOrPerRunFileUtil {
    fn filesAvailable(&self) -> bool {
        self.inner.filesAvailable() || self.runFile.is_some()
    }
    fn verify(
        &self,
        expected: Option<&[Option<i32>]>,
        _cycles: Option<&[i32]>,
    ) -> JResult<Vec<String>> {
        let base = match self.runFile.as_ref() {
            Some(file) => parent(file),
            None => self.base.as_deref(),
        };
        self.verifyPerTile(base, expected)
    }
    fn fakeFiles(
        &mut self,
        expected: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
        format: Option<SupportedIlluminaFormat>,
    ) -> Outcome<Vec<String>> {
        self.inner.fakeFiles(expected, cycles, format)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn null_key_leaves_earlier_puts_visible_without_replacing_the_list() {
        let mut x = PerTileOrPerRunFileUtil {
            inner: Base::new(
                Some(".filter"),
                Some(Path::new("absent-tile-util/L001")),
                None,
                1,
            )
            .unwrap(),
            runFile: Some(Arc::new(Path::new("s.filter").to_owned())),
        };
        let old = x.getTiles();
        let err = x
            .setTilesForPerRunFile(&[Some(8), None, Some(9)])
            .unwrap_err();
        assert_eq!(err.class, "java.lang.NullPointerException");
        assert_eq!(x.getTiles(), old);
        assert!(x.getFiles().contains_key(&8));
        assert!(!x.getFiles().contains_key(&9));
        x.setTilesForPerRunFile(&[Some(8), Some(9)]).unwrap();
        assert_eq!(x.getTiles(), Some(vec![Some(8), Some(9)]));
        assert!(!x.checkTileCount());
        let files = x.getFiles();
        assert!(Arc::ptr_eq(
            files.get(&8).unwrap().as_ref().unwrap(),
            files.get(&9).unwrap().as_ref().unwrap()
        ));
    }
}
