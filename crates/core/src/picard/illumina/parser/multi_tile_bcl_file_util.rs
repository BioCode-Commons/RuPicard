//! Port of `picard/illumina/parser/MultiTileBclFileUtil.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    cycle_illumina_file_map::CycleIlluminaFileMap,
    fakers::{bcl_index_faker::BclIndexFaker, multi_tile_bcl_file_faker::MultiTileBclFileFaker},
    illumina_file_map::{IlluminaFileMap, Tiles, integer},
    multi_tile_file_util::{bci_path, child_file, creation_error, missing_index},
    parameterized_file_util::{FileUtil, ParameterizedFileUtil},
    per_tile_parser::null,
    pos_parser::SupportedIlluminaFormat,
    tile_index::TileIndex,
};
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr, throwable::JResult};
use std::{
    cell::RefCell,
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

pub struct MultiTileBclFileUtil {
    pub parent: ParameterizedFileUtil,
    pub basecallLaneDir: PathBuf,
    pub bci: PathBuf,
    pub tileIndex: Option<TileIndex>,
    pub cycleFileMap: CycleIlluminaFileMap,
}

impl Deref for MultiTileBclFileUtil {
    type Target = ParameterizedFileUtil;
    fn deref(&self) -> &Self::Target {
        &self.parent
    }
}
impl DerefMut for MultiTileBclFileUtil {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.parent
    }
}

impl MultiTileBclFileUtil {
    pub fn new(basecallLaneDir: Option<&Path>, lane: i32) -> JResult<Self> {
        let faker = Rc::new(RefCell::new(MultiTileBclFileFaker::default()));
        let parent = ParameterizedFileUtil::with_pattern(
            Some(r"^(\d{4}).bcl.bgzf$"),
            Some(".bcl.bgzf"),
            basecallLaneDir,
            Some(faker),
            lane,
        )?;
        let bci = bci_path(basecallLaneDir, lane);
        let cycleFiles = ParameterizedFileUtil::getFilesMatchingRegexp(
            parent.base.as_deref(),
            Some(&parent.matchPattern),
        )?;
        let basecallLaneDir = parent.base.clone().expect("directory was listed");
        let tileIndex = bci.exists().then(|| TileIndex::new(&bci)).transpose()?;
        let mut cycleFileMap = CycleIlluminaFileMap::new();
        if let (Some(index), Some(files)) = (&tileIndex, cycleFiles) {
            for file in files {
                // The pattern has unescaped periods. Java takes the prefix
                // before a real period, even if the regex matched a different
                // character there, and parses it only after populating the map.
                let fileName = JStr::from(
                    file.file_name()
                        .unwrap_or_default()
                        .to_string_lossy()
                        .as_ref(),
                );
                let cycleNum = fileName.substring_range(0, fileName.indexOf_char('.' as i32))?;
                let mut fileMap = IlluminaFileMap::new();
                let file = Arc::new(file);
                for tile in index.get_tiles() {
                    fileMap.insert(integer(tile), Some(file.clone()));
                }
                cycleFileMap.insert(
                    integer(parseInt(Some(&cycleNum))?),
                    Some(Rc::new(RefCell::new(fileMap))),
                );
            }
        }
        Ok(Self {
            parent,
            basecallLaneDir,
            bci,
            tileIndex,
            cycleFileMap,
        })
    }

    pub fn getFiles(
        &self,
        tiles: Tiles<'_>,
        cycles: Option<&[i32]>,
    ) -> JResult<CycleIlluminaFileMap> {
        let cycles = cycles
            .ok_or_else(|| null(r#"Cannot read the array length because "cycles" is null"#))?;
        let mut goodCycles: Vec<i32> = cycles
            .iter()
            .copied()
            .filter(|cycle| self.cycleFileMap.contains_key(cycle))
            .collect();
        goodCycles.sort();
        let mut cycledMap = CycleIlluminaFileMap::new();
        for cycle in goodCycles {
            let map = self.cycleFileMap[&cycle].as_ref().ok_or_else(||null(concat!(
                r#"Cannot invoke "picard.illumina.parser.IlluminaFileMap.keep(java.util.List)" "#,
                r#"because the return value of "picard.illumina.parser.CycleIlluminaFileMap.get(Object)" is null"#,
            )))?;
            let fileMap = map.borrow().keep(tiles)?;
            cycledMap.insert(integer(cycle), Some(Rc::new(RefCell::new(fileMap))));
        }
        Ok(cycledMap)
    }

    pub fn getTiles(&self) -> Vec<i32> {
        self.tileIndex
            .as_ref()
            .map(TileIndex::get_tiles)
            .unwrap_or_default()
    }

    fn missing_cycle(&self, cycle: i32) -> String {
        format!(
            "{cycle}.bcl.bgzf not found in {}",
            self.basecallLaneDir.display()
        )
    }

    fn fake_cycle(&self, index: &TileIndex, cycle: i32) -> JResult<()> {
        let mut bciFileFaker = BclIndexFaker::default();
        let mut bclFileFaker = MultiTileBclFileFaker::default();
        let stem = format!("{cycle:04}.bcl.bgzf");
        let bci = child_file(Some(&self.basecallLaneDir), &format!("{stem}.bci"));
        bciFileFaker.fakeBciFile(Some(&bci), Some(index))?;
        bclFileFaker.fakeMultiTileBclFile(
            Some(&child_file(Some(&self.basecallLaneDir), &stem)),
            Some(index),
        )
    }
}

impl FileUtil for MultiTileBclFileUtil {
    fn filesAvailable(&self) -> bool {
        self.bci.exists() && !self.cycleFileMap.is_empty()
    }
    fn verify(
        &self,
        expectedTiles: Option<&[Option<i32>]>,
        expectedCycles: Option<&[i32]>,
    ) -> JResult<Vec<String>> {
        let Some(index) = &self.tileIndex else {
            return Ok(missing_index(&self.bci));
        };
        let mut ret = index.verify(expectedTiles)?;
        let cycles = expectedCycles
            .ok_or_else(|| null(r#"Cannot read the array length because "<local4>" is null"#))?;
        for &cycle in cycles {
            if !self.cycleFileMap.contains_key(&cycle) {
                ret.push(self.missing_cycle(cycle));
            }
        }
        Ok(ret)
    }
    fn fakeFiles(
        &mut self,
        expectedTiles: Option<&[Option<i32>]>,
        expectedCycles: Option<&[i32]>,
        _format: Option<SupportedIlluminaFormat>,
    ) -> JResult<Vec<String>> {
        let Some(index) = &self.tileIndex else {
            return Ok(missing_index(&self.bci));
        };
        let mut ret = index.verify(expectedTiles)?;
        let cycles = expectedCycles
            .ok_or_else(|| null(r#"Cannot read the array length because "<local5>" is null"#))?;
        for &cycle in cycles {
            if !self.cycleFileMap.contains_key(&cycle) {
                if let Err(error) = self.fake_cycle(index, cycle) {
                    return creation_error(&self.bci, error);
                }
                // The constructor's cycle map is never refreshed. Repeated
                // missing cycles are re-created and reported each time.
                ret.push(self.missing_cycle(cycle));
            }
        }
        Ok(ret)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn cycle_selection_and_fake_reports_use_the_construction_snapshot() {
        let dir = std::env::temp_dir().join(format!("picard-cycles-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        fs::write(
            dir.join("s_3.bci"),
            [7, 0, 0, 0, 1, 0, 0, 0, 9, 0, 0, 0, 2, 0, 0, 0],
        )
        .unwrap();
        let file = dir.join("0002.bcl.bgzf");
        fs::write(&file, []).unwrap();
        let mut util = MultiTileBclFileUtil::new(Some(&dir), 3).unwrap();
        assert!(util.filesAvailable());
        let map = util
            .getFiles(Some(&[Some(integer(9))]), Some(&[2, 1, 2]))
            .unwrap();
        assert_eq!(map.len(), 1);
        let files = map[&2].as_ref().unwrap().borrow();
        assert_eq!(files.len(), 1);
        assert_eq!(files[&9].as_deref(), Some(&file));
        assert!(util.getFiles(None, Some(&[1])).unwrap().is_empty());
        let cycles = Some(&[1, 2, -4, 1][..]);
        let before = util.verify(Some(&[]), cycles).unwrap();
        assert_eq!(before.len(), 3);
        assert_eq!(before[0], before[2]);
        assert_eq!(util.fakeFiles(Some(&[]), cycles, None).unwrap(), before);
        assert!(dir.join("-004.bcl.bgzf.bci").exists());
        assert!(dir.join("0001.bcl.bgzf").exists());
        assert_eq!(util.verify(Some(&[]), cycles).unwrap(), before);
        fs::remove_file(file).unwrap();
        assert!(util.filesAvailable());
        fs::remove_file(&util.bci).unwrap();
        assert!(!util.filesAvailable());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn wildcard_filename_is_parsed_only_when_the_index_exists() {
        let dir = std::env::temp_dir().join(format!("picard-wild-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let file = dir.join("0001xbclxbgzf");
        fs::write(&file, []).unwrap();
        assert!(
            !MultiTileBclFileUtil::new(Some(&dir), 1)
                .unwrap()
                .filesAvailable()
        );
        fs::write(dir.join("s_1.bci"), []).unwrap();
        assert_eq!(
            MultiTileBclFileUtil::new(Some(&dir), 1)
                .err()
                .unwrap()
                .class,
            "java.lang.StringIndexOutOfBoundsException"
        );
        fs::rename(file, dir.join("0001xbcl.bgzf")).unwrap();
        assert_eq!(
            MultiTileBclFileUtil::new(Some(&dir), 1)
                .err()
                .unwrap()
                .class,
            "java.lang.NumberFormatException"
        );
        fs::remove_dir_all(dir).unwrap();
    }
}
