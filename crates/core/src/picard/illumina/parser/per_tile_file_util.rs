//! Port of `picard/illumina/parser/PerTileFileUtil.java` (owner: T33A).
#![allow(non_snake_case)]
use super::{
    cycle_illumina_file_map::FileMapRef,
    illumina_file_map::{IlluminaFileMap, Tiles},
    parameterized_file_util::{FileUtil, ParameterizedFileUtil as Base, SharedFaker, SharedTiles},
    per_tile_parser::null,
    pos_parser::SupportedIlluminaFormat,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    collections::HashSet,
    ops::{Deref, DerefMut},
    path::Path,
    rc::Rc,
};

thread_local! {
    // Like Collections.emptyList(), this shared instance differs from a
    // mutable ArrayList that happens to have zero entries.
    static EMPTY: SharedTiles = Rc::new(RefCell::new(Vec::new()));
}

fn immutable(list: &SharedTiles) -> bool {
    EMPTY.with(|empty| Rc::ptr_eq(list, empty))
}

pub struct PerTileFileUtil {
    inner: Base,
    pub fileMap: FileMapRef,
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
    let abs = if dir.is_absolute() {
        dir.to_owned()
    } else {
        let mut abs = std::env::current_dir().unwrap_or_default();
        if !dir.as_os_str().is_empty() {
            abs.push(dir);
        }
        abs
    };
    format!("Base directory({}) does not exist!", abs.display())
}
fn no_value() -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: None,
    }
}

impl PerTileFileUtil {
    pub fn new(
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<SharedFaker>,
        lane: i32,
    ) -> JResult<Self> {
        Self::with_skip(extension, base, faker, lane, Base::DefaultSkipEmptyFiles)
    }
    pub fn with_skip(
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<SharedFaker>,
        lane: i32,
        skip: bool,
    ) -> JResult<Self> {
        let mut inner = Base::with_skip(true, extension, base, faker, lane, skip)?;
        let map = inner.getTiledFiles(inner.base.as_deref(), Some(&inner.matchPattern))?;
        inner.tiles = Some(if map.is_empty() {
            EMPTY.with(Rc::clone)
        } else {
            Rc::new(RefCell::new(map.keys().map(|t| Some(**t)).collect()))
        });
        Ok(Self {
            inner,
            fileMap: Rc::new(RefCell::new(map)),
        })
    }

    pub fn getFiles(&self) -> FileMapRef {
        self.fileMap.clone()
    }
    pub fn getFilesForTiles(&self, tiles: Tiles<'_>) -> JResult<IlluminaFileMap> {
        self.fileMap.borrow().keep(tiles)
    }

    /// Java List.add on the live list returned by getTiles.
    pub fn append_tile(&self, tile: Option<i32>) -> JResult<bool> {
        let list = self.tiles.as_ref().ok_or_else(no_value)?;
        if immutable(list) {
            return Err(JavaException {
                class: "java.lang.UnsupportedOperationException",
                message: None,
            });
        }
        list.borrow_mut().push(tile);
        Ok(true)
    }
    pub fn setTilesForPerRunFile(&mut self, tiles: Option<SharedTiles>) -> JResult<()> {
        self.inner.setTilesForPerRunFile(tiles);
        Ok(())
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
            null(if immutable(list) {
                r#"Cannot invoke "java.util.Collection.isEmpty()" because "<parameter1>" is null"#
            } else {
                r#"Cannot invoke "java.util.Collection.iterator()" because "<parameter1>" is null"#
            })
        })?;
        let present = list.borrow().iter().copied().collect::<HashSet<_>>();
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
        !self.fileMap.borrow().is_empty()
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
    ) -> JResult<Vec<String>> {
        let base = self.base.as_deref().ok_or_else(|| {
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
            let tiles=self.tiles.as_ref().ok_or_else(||null(r#"Cannot invoke "java.util.List.contains(Object)" because "this.tiles" is null"#))?;
            if tiles.borrow().contains(&tile) {
                let key = tile.ok_or_else(no_value)?;
                let map = self.fileMap.borrow();
                let file=map.get(&key).and_then(Option::as_ref).ok_or_else(||null(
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
            let faker=self.faker.as_ref().ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.fakers.FileFaker.fakeFile(java.io.File, int, int, String)" because "this.faker" is null"#))?;
            let result = faker.borrow_mut().fakeFileForTile(
                Some(base),
                key,
                self.lane,
                self.extension.as_deref(),
            );
            if let Err(e) = result {
                if !matches!(
                    e.class,
                    "java.io.IOException"
                        | "java.io.FileNotFoundException"
                        | "java.io.EOFException"
                        | "java.io.InterruptedIOException"
                        | "java.util.zip.ZipException"
                ) {
                    return Err(e);
                }
                let name = self
                    .fileMap
                    .borrow()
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
            fileMap: Rc::new(RefCell::new(IlluminaFileMap::new())),
        }
    }
    #[test]
    fn immutable_empty_and_caller_empty_have_different_add_semantics() {
        let mut x = empty();
        x.setTiles(Some(EMPTY.with(Rc::clone)));
        assert_eq!(
            x.append_tile(Some(7)).unwrap_err().class,
            "java.lang.UnsupportedOperationException"
        );
        let tiles = Rc::new(RefCell::new(vec![]));
        x.setTiles(Some(tiles.clone()));
        assert!(x.append_tile(Some(7)).unwrap());
        assert_eq!(&*tiles.borrow(), &[Some(7)]);
    }
    #[test]
    fn missing_tiles_keep_duplicates_and_nulls() {
        let mut x = empty();
        x.setTiles(Some(Rc::new(RefCell::new(vec![Some(8)]))));
        assert_eq!(
            x.verify(Some(&[Some(2), None, Some(8), Some(2)]), None)
                .unwrap(),
            ["Missing tile [2, null, 2] for file type .filter."]
        );
    }
    #[test]
    fn a_subset_has_an_independent_map_and_the_same_file() {
        let x = empty();
        let path = Arc::new(Path::new("sample").to_owned());
        x.getFiles()
            .borrow_mut()
            .insert(integer(1001), Some(path.clone()));
        let copy = x.getFilesForTiles(Some(&[Some(integer(1001))])).unwrap();
        x.getFiles().borrow_mut().clear();
        assert!(!x.filesAvailable());
        assert!(Arc::ptr_eq(
            copy.get(&1001).unwrap().as_ref().unwrap(),
            &path
        ));
    }
}
