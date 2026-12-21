//! Port of `picard/illumina/parser/PerTileOrPerRunFileUtil.java` (owner: T33A).
#![allow(non_snake_case)]
use super::{
    illumina_file_map::{FileRef, integer},
    parameterized_file_util::{FileUtil, Pattern, SharedFaker, SharedTiles},
    per_tile_file_util::PerTileFileUtil as Base,
    per_tile_parser::null,
    pos_parser::SupportedIlluminaFormat,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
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
        faker: Option<SharedFaker>,
        lane: i32,
    ) -> JResult<Self> {
        let inner = Base::new(extension, base, faker, lane)?;
        let pattern = Pattern::compile(&format!("^s{}$", extension.unwrap_or("null")))?;
        let runFile = inner
            .getRunFile(inner.base.as_deref().and_then(parent), Some(&pattern))?
            .map(Arc::new);
        Ok(Self { inner, runFile })
    }

    pub fn setTilesForPerRunFile(&mut self, tiles: Option<SharedTiles>) -> JResult<()> {
        if let Some(file) = self.runFile.as_ref() {
            let list=tiles.ok_or_else(||null(r#"Cannot invoke "java.util.List.forEach(java.util.function.Consumer)" because "tiles" is null"#))?;
            // TreeMap.put is visible before the next insertion. On a null
            // key the earlier entries survive, but the list is not replaced.
            for &key in list.borrow().iter() {
                let key = key.ok_or(JavaException {
                    class: "java.lang.NullPointerException",
                    message: None,
                })?;
                self.inner
                    .fileMap
                    .borrow_mut()
                    .insert(integer(key), Some(file.clone()));
            }
            self.inner.tiles = Some(list);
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
    ) -> JResult<Vec<String>> {
        self.inner.fakeFiles(expected, cycles, format)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{cell::RefCell, rc::Rc};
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
        let old = x.getTiles().unwrap();
        let tiles = Rc::new(RefCell::new(vec![Some(8), None, Some(9)]));
        let err = x.setTilesForPerRunFile(Some(tiles.clone())).unwrap_err();
        assert_eq!(err.class, "java.lang.NullPointerException");
        assert!(Rc::ptr_eq(&old, &x.getTiles().unwrap()));
        assert!(x.getFiles().borrow().contains_key(&8));
        assert!(!x.getFiles().borrow().contains_key(&9));
        tiles.borrow_mut().remove(1);
        x.setTilesForPerRunFile(Some(tiles.clone())).unwrap();
        assert!(Rc::ptr_eq(&tiles, &x.getTiles().unwrap()));
        assert!(!x.checkTileCount());
        let files = x.getFiles();
        let files = files.borrow();
        assert!(Arc::ptr_eq(
            files.get(&8).unwrap().as_ref().unwrap(),
            files.get(&9).unwrap().as_ref().unwrap()
        ));
    }
}
