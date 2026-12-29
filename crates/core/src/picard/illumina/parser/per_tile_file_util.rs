//! Port of `picard/illumina/parser/PerTileFileUtil.java` (owner: T33A).
#![allow(non_snake_case)]
use super::{
    illumina_file_map::{IlluminaFileMap, Tiles},
    parameterized_file_util::{BoxedFaker, FileUtil, ParameterizedFileUtil as Base},
    pos_parser::SupportedIlluminaFormat,
};
use crate::helpers::exceptions::{self, Outcome, null};
use crate::helpers::paths::absolute_path;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    collections::HashSet,
    ops::{Deref, DerefMut},
    path::Path,
};

pub struct PerTileFileUtil {
    inner: Base,
    pub fileMap: IlluminaFileMap,
}
impl Deref for PerTileFileUtil {
    type Target = Base;
    fn deref(&self) -> &Base {
        &self.inner
    }
}
impl DerefMut for PerTileFileUtil {
    fn deref_mut(&mut self) -> &mut Base {
        &mut self.inner
    }
}

fn missing(dir: &Path) -> String {
    format!(
        "Base directory({}) does not exist!",
        absolute_path(dir).display()
    )
}
fn no_value() -> JavaException {
    exceptions::without_message("java.lang.NullPointerException")
}

impl PerTileFileUtil {
    pub fn new(
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<BoxedFaker>,
        lane: i32,
    ) -> JResult<Self> {
        Self::with_skip(extension, base, faker, lane, Base::DefaultSkipEmptyFiles)
    }
    pub fn with_skip(
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<BoxedFaker>,
        lane: i32,
        skip: bool,
    ) -> JResult<Self> {
        let mut inner = Base::with_skip(true, extension, base, faker, lane, skip)?;
        let map = inner.getTiledFiles(inner.base.as_deref(), Some(&inner.matchPattern))?;
        inner.tiles = Some(map.keys().map(|t| Some(**t)).collect());
        Ok(Self {
            inner,
            fileMap: map,
        })
    }

    pub fn getFiles(&self) -> &IlluminaFileMap {
        &self.fileMap
    }
    pub fn getFilesForTiles(&self, tiles: Tiles<'_>) -> JResult<IlluminaFileMap> {
        self.fileMap.keep(tiles)
    }

    pub fn verifyPerTile(
        &self,
        dir: Option<&Path>,
        expected: Option<&[Option<i32>]>,
    ) -> JResult<Vec<String>> {
        let dir = dir.ok_or_else(|| {
            null(r#"Cannot invoke "java.io.File.exists()" because "baseDir" is null"#)
        })?;
        if !dir.exists() {
            return Ok(vec![missing(dir)]);
        }
        let list=self.tiles.as_ref().ok_or_else(||null(r#"Cannot invoke "java.util.List.containsAll(java.util.Collection)" because "this.tiles" is null"#))?;
        let expected = expected.ok_or_else(|| {
            null(
                r#"Cannot invoke "java.util.Collection.iterator()" because "<parameter1>" is null"#,
            )
        })?;
        let present = list.iter().copied().collect::<HashSet<_>>();
        // removeAll preserves the order and multiplicity of missing entries.
        let absent = expected
            .iter()
            .filter(|t| !present.contains(*t))
            .map(|t| t.map_or_else(|| "null".into(), |n| n.to_string()))
            .collect::<Vec<String>>();
        if absent.is_empty() {
            Ok(Vec::new())
        } else {
            Ok(vec![format!(
                "Missing tile [{}] for file type {}.",
                absent.join(", "),
                self.extension.as_deref().unwrap_or("null")
            )])
        }
    }
}

impl FileUtil for PerTileFileUtil {
    fn filesAvailable(&self) -> bool {
        !self.fileMap.is_empty()
    }
    fn verify(
        &self,
        expected: Option<&[Option<i32>]>,
        _cycles: Option<&[i32]>,
    ) -> JResult<Vec<String>> {
        self.verifyPerTile(self.base.as_deref(), expected)
    }
    fn fakeFiles(
        &mut self,
        expected: Option<&[Option<i32>]>,
        _cycles: Option<&[i32]>,
        _format: Option<SupportedIlluminaFormat>,
    ) -> Outcome<Vec<String>> {
        let Self { inner, fileMap } = self;
        let base = inner.base.as_deref().ok_or_else(|| {
            null(r#"Cannot invoke "java.io.File.exists()" because "this.base" is null"#)
        })?;
        if !base.exists() {
            return Ok(vec![missing(base)]);
        }
        let expected = expected.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.iterator()" because "expectedTiles" is null"#)
        })?;
        let mut failures = Vec::new();
        for &tile in expected {
            let tiles=inner.tiles.as_ref().ok_or_else(||null(r#"Cannot invoke "java.util.List.contains(Object)" because "this.tiles" is null"#))?;
            if tiles.contains(&tile) {
                let key = tile.ok_or_else(no_value)?;
                let file=fileMap.get(&key).and_then(Option::as_ref).ok_or_else(||null(
                    r#"Cannot invoke "java.io.File.length()" because the return value of "picard.illumina.parser.IlluminaFileMap.get(Object)" is null"#))?;
                if file.metadata().is_ok_and(|m| m.len() != 0) {
                    continue;
                }
            }
            // Unbox first even when the receiver is null. A successful fake
            // does not refresh either the original file map or the tile list.
            let key = tile.ok_or_else(|| {
                null(r#"Cannot invoke "java.lang.Integer.intValue()" because "tile" is null"#)
            })?;
            let faker=inner.faker.as_mut().ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.fakers.FileFaker.fakeFile(java.io.File, int, int, String)" because "this.faker" is null"#))?;
            let result =
                faker.fakeFileForTile(Some(base), key, inner.lane, inner.extension.as_deref());
            if let Err(e) = result {
                if !matches!(
                    e.class,
                    "java.io.IOException"
                        | "java.io.FileNotFoundException"
                        | "java.io.EOFException"
                        | "java.io.InterruptedIOException"
                        | "java.util.zip.ZipException"
                ) {
                    return Err(e.into());
                }
                let name = fileMap
                    .get(&key)
                    .and_then(Option::as_ref)
                    .map_or_else(|| "null".into(), |p| p.display().to_string());
                let reason = e.message.map_or_else(|| "null".into(), |m| m.to_string());
                failures.push(format!("Could not create fake file {name}: {reason}"));
            }
        }
        Ok(failures)
    }
}

#[cfg(test)]
mod tests {
    use super::super::illumina_file_map::integer;
    use super::*;
    use std::sync::Arc;
    fn empty() -> PerTileFileUtil {
        PerTileFileUtil {
            inner: Base::new(true, Some(".filter"), Some(Path::new(".")), None, 1).unwrap(),
            fileMap: IlluminaFileMap::new(),
        }
    }
    #[test]
    fn missing_tiles_keep_duplicates_and_nulls() {
        let mut x = empty();
        x.setTiles(Some(vec![Some(8)]));
        assert_eq!(
            x.verify(Some(&[Some(2), None, Some(8), Some(2)]), None)
                .unwrap(),
            ["Missing tile [2, null, 2] for file type .filter."]
        );
    }
    #[test]
    fn a_subset_refers_to_the_same_file() {
        let mut x = empty();
        let path = Arc::new(Path::new("sample").to_owned());
        x.fileMap.insert(integer(1001), Some(path.clone()));
        let copy = x.getFilesForTiles(Some(&[Some(integer(1001))])).unwrap();
        assert!(Arc::ptr_eq(copy[&1001].as_ref().unwrap(), &path));
    }
}
