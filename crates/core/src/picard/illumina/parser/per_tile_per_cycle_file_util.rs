//! Port of `picard/illumina/parser/PerTilePerCycleFileUtil.java` (owner: T33A).
#![allow(non_snake_case)]
use super::{
    cycle_illumina_file_map::CycleIlluminaFileMap,
    illumina_file_map::{IntegerRef, Tiles, integer},
    parameterized_file_util::{ParameterizedFileUtil as Base, Pattern, SharedFaker, SharedTiles},
    per_tile_parser::null,
    pos_parser::SupportedIlluminaFormat,
    readers::bcl_reader::BclReader,
};
use crate::picard::util::graph_utils::map_order;
use rupicard_jdk::java::lang::{
    integer::parseInt,
    throwable::{JResult, JavaException},
};
use std::{
    cell::RefCell,
    collections::{BTreeMap, BTreeSet, HashSet},
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
};

type SharedMap = Rc<RefCell<CycleIlluminaFileMap>>;
type Cycles = Rc<RefCell<BTreeSet<i32>>>;
const CYCLE: &str = r"^C(\d+)\.1$";

fn abs(path: &Path) -> PathBuf {
    if path.is_absolute() {
        return path.to_owned();
    }
    let mut dir = std::env::current_dir().unwrap_or_default();
    if !path.as_os_str().is_empty() {
        dir.push(path);
    }
    dir
}
fn boxed(values: &[Option<i32>]) -> Vec<Option<IntegerRef>> {
    values.iter().map(|v| v.map(integer)).collect()
}
fn set_keys(cycles: &BTreeSet<i32>) -> Vec<Option<IntegerRef>> {
    cycles.iter().map(|&n| Some(integer(n))).collect()
}
pub struct PerTilePerCycleFileUtil {
    inner: Base,
    cycleFileMap: SharedMap,
    detectedCycles: Cycles,
}
impl Deref for PerTilePerCycleFileUtil {
    type Target = Base;
    fn deref(&self) -> &Base {
        &self.inner
    }
}
impl DerefMut for PerTilePerCycleFileUtil {
    fn deref_mut(&mut self) -> &mut Base {
        &mut self.inner
    }
}

impl PerTilePerCycleFileUtil {
    pub fn new(
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<SharedFaker>,
        lane: i32,
    ) -> JResult<Self> {
        let mut result = Self {
            inner: Base::new(true, extension, base, faker, lane)?,
            cycleFileMap: SharedMap::default(),
            detectedCycles: Cycles::default(),
        };
        let discovered = result.getPerTilePerCycleFiles()?;
        result.cycleFileMap.replace(discovered);
        Ok(result)
    }

    pub fn getPerTilePerCycleFiles(&mut self) -> JResult<CycleIlluminaFileMap> {
        let mut map = CycleIlluminaFileMap::new();
        let pattern = Pattern::compile(CYCLE)?;
        let dirs =
            Base::getFilesMatchingRegexp(self.base.as_deref(), Some(&pattern))?.unwrap_or_default();
        // No directories leave the previous list intact, including a null
        // list during construction. A directory without matches gives [].
        if dirs.is_empty() {
            return Ok(map);
        }
        let mut ids = Vec::with_capacity(dirs.len());
        for path in &dirs {
            let cycle = Self::getCycleFromDir(Some(path))?;
            self.detectedCycles.borrow_mut().insert(cycle);
            ids.push(cycle);
        }
        let mut distinct = HashSet::new();
        let mut ordered = Vec::new();
        for (path, id) in dirs.iter().zip(ids) {
            let files = self.getTiledFiles(Some(path), Some(&self.matchPattern))?;
            for key in files.keys() {
                if distinct.insert(**key) {
                    ordered.push(**key);
                }
            }
            map.insert(integer(id), Some(Rc::new(RefCell::new(files))));
        }
        // Java enumerates unique integers in HashSet order, including
        // collisions and tree bins. Only the discovery order enters here.
        let tiles = map_order(&ordered)
            .into_iter()
            .map(|i| Some(ordered[i]))
            .collect();
        self.inner.tiles = Some(Rc::new(RefCell::new(tiles)));
        Ok(map)
    }
    pub fn getFiles(&self) -> SharedMap {
        self.cycleFileMap.clone()
    }
    pub fn getFilesForTiles(&self, tiles: Tiles<'_>) -> JResult<CycleIlluminaFileMap> {
        self.cycleFileMap
            .borrow()
            .keep(tiles, Some(&set_keys(&self.detectedCycles.borrow())))
    }
    pub fn getFilesForCycles(&self, cycles: Option<&[i32]>) -> JResult<CycleIlluminaFileMap> {
        let filter = self.removeNonExistentCycles(cycles)?;
        let tiles = self.tiles.as_ref().map(|list| boxed(&list.borrow()));
        self.cycleFileMap
            .borrow()
            .keep(tiles.as_deref(), Some(&set_keys(&filter)))
    }
    pub fn getFilesForTilesAndCycles(
        &self,
        tiles: Tiles<'_>,
        cycles: Option<&[i32]>,
    ) -> JResult<CycleIlluminaFileMap> {
        let filter = self.removeNonExistentCycles(cycles)?;
        self.cycleFileMap
            .borrow()
            .keep(tiles, Some(&set_keys(&filter)))
    }
    fn removeNonExistentCycles(&self, cycles: Option<&[i32]>) -> JResult<BTreeSet<i32>> {
        let values = cycles
            .ok_or_else(|| null(r#"Cannot read the array length because "<local3>" is null"#))?;
        let known = self.detectedCycles.borrow();
        Ok(values
            .iter()
            .copied()
            .filter(|c| known.contains(c))
            .collect())
    }
    pub fn getDetectedCycles(&self) -> Cycles {
        self.detectedCycles.clone()
    }
    pub fn getTiles(&self) -> Option<SharedTiles> {
        self.inner.tiles.clone()
    }
    pub fn filesAvailable(&self) -> JResult<bool> {
        for inner in self.cycleFileMap.borrow().values() {
            let map=inner.as_ref().ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.IlluminaFileMap.isEmpty()" because "fileMap" is null"#))?;
            if !map.borrow().is_empty() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub fn verify(
        &self,
        expected: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
    ) -> JResult<Vec<String>> {
        let dir = self.base.as_deref().expect("discovery checked base");
        let base = abs(dir);
        if !dir.exists() {
            return Ok(vec![format!(
                "Base directory({}) does not exist!",
                base.display()
            )]);
        }
        let ext = self.extension.as_deref().expect("checked extension");
        let tiles = expected.map(boxed);
        let map = self.getFilesForTilesAndCycles(tiles.as_deref(), cycles)?;
        let mut sizes = BTreeMap::new();
        let mut failures = Vec::new();
        // The filtered map is sorted and deduplicated, but diagnostics
        // follow the original request, including repeated cycles and tiles.
        for &cycle in cycles.unwrap_or_default() {
            let Some(Some(files)) = map.get(&cycle) else {
                failures.push(format!(
                    "Missing file for cycle {cycle} in directory {} for file type {ext}",
                    base.display()
                ));
                continue;
            };
            for &tile in expected.unwrap_or_default() {
                let tile = tile.expect("keep checked tile");
                let files = files.borrow();
                let Some(Some(file)) = files.get(&tile) else {
                    failures.push(format!(
                        "File type {ext} is missing a file for cycle {cycle} and tile {tile}"
                    ));
                    continue;
                };
                let size = file.metadata().map_or(0, |m| m.len());
                let first = sizes.entry(tile).or_insert(size);
                if ext != ".bcl.gz" && *first != size {
                    failures.push(format!("File type {ext} has cycles files of different length.  Current cycle ({cycle}) Length of first non-empty file ({first}) length of current cycle ({size}) File({})",abs(file).display()));
                }
            }
        }
        Ok(failures)
    }

    pub fn fakeFiles(
        &mut self,
        expected: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
        _format: Option<SupportedIlluminaFormat>,
    ) -> JResult<Vec<String>> {
        let base = self.base.clone().expect("discovery checked base");
        if !base.exists() {
            let _ = std::fs::create_dir_all(&base);
        }
        let cycles = cycles
            .ok_or_else(|| null(r#"Cannot read the array length because "<local6>" is null"#))?;
        let missing: BTreeSet<_> = cycles
            .iter()
            .copied()
            .filter(|c| !self.detectedCycles.borrow().contains(c))
            .collect();
        for &id in &missing {
            let child = if base.as_os_str().is_empty() {
                Path::new("/")
            } else {
                &base
            }
            .join(format!("C{id}.1"));
            if !child.exists() && std::fs::create_dir_all(child).is_ok() {
                self.detectedCycles.borrow_mut().insert(id);
            }
        }
        // Re-discovery mutates the tile list and detected cycle set, while
        // getFiles continues to return the map built by the constructor.
        let map = self.getPerTilePerCycleFiles()?;
        let mut sizes = BTreeMap::new();
        let mut failures = Vec::new();
        for &cycle in cycles {
            let files = map.get(&cycle).and_then(Option::as_ref);
            let tiles = expected.ok_or_else(|| {
                null(r#"Cannot invoke "java.util.List.iterator()" because "expectedTiles" is null"#)
            })?;
            for &tile in tiles {
                let tile=tile.ok_or_else(||null(if files.is_none(){
                    r#"Cannot invoke "java.lang.Integer.intValue()" because "tile" is null"#
                }else{
                    r#"Cannot invoke "java.lang.Integer.intValue()" because the return value of "java.util.Iterator.next()" is null"#
                }))?;
                if let Some(files) = files
                    && let Some(Some(file)) = files.borrow().get(&tile)
                {
                    if let std::collections::btree_map::Entry::Vacant(slot) = sizes.entry(tile) {
                        slot.insert(BclReader::getNumberOfClusters(Some(file))? as i32);
                    }
                    continue;
                }
                let path = if base.as_os_str().is_empty() {
                    Path::new("/")
                } else {
                    &base
                }
                .join(self.getFileForCycle(cycle, tile));
                let size = sizes.get(&tile).copied().unwrap_or(1);
                let faker=self.faker.as_ref().ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.fakers.FileFaker.fakeFile(java.io.File, java.lang.Integer)" because "this.faker" is null"#))?;
                if let Err(error) = faker.borrow_mut().fakeCycleFile(Some(&path), Some(size)) {
                    if !matches!(
                        error.class,
                        "java.io.IOException"
                            | "java.io.FileNotFoundException"
                            | "java.io.EOFException"
                            | "java.io.InterruptedIOException"
                            | "java.util.zip.ZipException"
                    ) {
                        return Err(error);
                    }
                    let text = error
                        .message
                        .map_or_else(|| "null".into(), |s| s.to_string());
                    failures.push(format!("Could not create fake file: {text}"));
                }
            }
        }
        // Picard reports every initially absent directory even after a
        // successful mkdir and write. The diagnostic set is never cleared.
        for cycle in missing {
            failures.push(format!(
                "Missing cycle directory {cycle} in directory {} for file type {}",
                abs(&base).display(),
                self.extension.as_deref().unwrap_or("null")
            ));
        }
        Ok(failures)
    }

    pub fn getFileForCycle(&self, cycle: i32, tile: i32) -> String {
        format!(
            "C{cycle}.1/s_{}_{tile}{}",
            self.lane,
            self.extension.as_deref().unwrap_or("null")
        )
    }

    pub fn getCycleFromDir(dir: Option<&Path>) -> JResult<i32> {
        let dir = dir.ok_or_else(|| {
            null(r#"Cannot invoke "java.io.File.getName()" because "tempCycleDir" is null"#)
        })?;
        let raw = dir.to_string_lossy();
        let name = raw.trim_end_matches('/').rsplit('/').next().unwrap_or("");
        let Some(groups) = Pattern::compile(CYCLE)?.matches(name)? else {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(format!("Invalid cycle directory name {name}").into()),
            });
        };
        parseInt(groups[1].as_ref())
    }
}

#[cfg(test)]
mod tests {
    use super::super::illumina_file_map::IlluminaFileMap;
    use super::*;
    fn utility() -> PerTilePerCycleFileUtil {
        PerTilePerCycleFileUtil::new(
            Some(".bcl"),
            Some(Path::new("missing-cycle-data/L001")),
            None,
            1,
        )
        .unwrap()
    }
    #[test]
    fn numeric_cycle_names_use_exact_dot_and_java_integer_limits() {
        for (name, cycle) in [("C0001.1", 1), ("run/C0.1", 0), ("C2147483647.1", i32::MAX)] {
            assert_eq!(
                PerTilePerCycleFileUtil::getCycleFromDir(Some(Path::new(name))).unwrap(),
                cycle
            );
        }
        for (name, class) in [
            ("C1x1", "picard.PicardException"),
            ("C2147483648.1", "java.lang.NumberFormatException"),
        ] {
            assert_eq!(
                PerTilePerCycleFileUtil::getCycleFromDir(Some(Path::new(name)))
                    .unwrap_err()
                    .class,
                class
            );
        }
    }
    #[test]
    fn missing_cycle_directories_leave_tiles_null_and_files_empty() {
        let x = utility();
        assert!(x.getTiles().is_none());
        assert!(x.getFilesForTiles(None).unwrap().is_empty());
        assert!(x.getFilesForCycles(Some(&[8])).unwrap().is_empty());
        assert_eq!(
            x.getFilesForCycles(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }
    #[test]
    fn detected_cycle_alias_controls_subsets_only() {
        let mut x = utility();
        let cycles = x.getDetectedCycles();
        let map = x.getFiles();
        let mut entries = IlluminaFileMap::new();
        entries.insert(integer(8), Some(std::sync::Arc::new(PathBuf::from("x"))));
        map.borrow_mut()
            .insert(integer(2), Some(Rc::new(RefCell::new(entries))));
        assert!(x.filesAvailable().unwrap());
        assert!(x.getFilesForTiles(None).unwrap().is_empty());
        cycles.borrow_mut().insert(2);
        x.setTiles(Some(Rc::new(RefCell::new(vec![Some(8)]))));
        let subset = x.getFilesForCycles(Some(&[2, 1, 2])).unwrap();
        assert_eq!(subset.len(), 1);
        assert!(
            subset
                .get(&2)
                .unwrap()
                .as_ref()
                .unwrap()
                .borrow()
                .contains_key(&8)
        );
        map.borrow_mut().insert(integer(3), None);
        assert!(x.filesAvailable().unwrap());
        map.borrow_mut().insert(integer(0), None);
        assert_eq!(
            x.filesAvailable().unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }
}
