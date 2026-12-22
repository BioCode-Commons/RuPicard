//! Port of `picard/illumina/CheckIlluminaDirectory.java` (owner: T33B).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    basecalls_converter::DATA_TYPES_WITHOUT_BARCODE,
    parser::{
        base_illumina_data_provider::BaseIlluminaDataProvider,
        illumina_data_provider_factory::IlluminaDataProviderFactory as Factory,
        illumina_data_type::IlluminaDataType as Data,
        illumina_file_map::{IlluminaFileMap, integer},
        illumina_file_util::IlluminaFileUtil as Files,
        output_mapping::OutputMapping,
        parameterized_file_util::{ParameterizedFileUtil as Base, Pattern},
        read_structure::ReadStructure,
        readers::{
            abstract_illumina_position_file_reader::{PositionReader, S_LOCS_FILE},
            cbcl_reader::{CbclFailure, CbclReader},
            locs_file_reader::LocsFileReader,
            m_map_backed_iterator_factory::{absolute_path, file_path},
        },
    },
};
use crate::helpers::h_tile::{TILE_NUMBER_COMPARATOR, getTiledFiles};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn picard(message: impl Into<String>) -> JavaException {
    error("picard.PicardException", message)
}
fn missing() -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: None,
    }
}
fn cbcl_error(e: CbclFailure) -> JavaException {
    match e {
        CbclFailure::Java(e) => e,
        CbclFailure::Unsupported(e) => {
            error("java.lang.UnsupportedOperationException", e.to_string())
        }
    }
}
fn shared<T>(v: T) -> Rc<RefCell<T>> {
    Rc::new(RefCell::new(v))
}
fn as_bool(value: Option<bool>, name: &str) -> JResult<bool> {
    value.ok_or_else(|| {
        error(
            "java.lang.NullPointerException",
            format!(
                "Cannot invoke \"java.lang.Boolean.booleanValue()\" because \"this.{name}\" is null"
            ),
        )
    })
}
fn list(numbers: &[i32]) -> String {
    numbers
        .iter()
        .map(i32::to_string)
        .collect::<Vec<_>>()
        .join(", ")
}
fn matches(path: &Path, pattern: &str) -> JResult<Vec<PathBuf>> {
    Base::getFilesMatchingRegexp(Some(path), Some(&Pattern::compile(pattern)?))?.ok_or_else(missing)
}

pub struct CheckIlluminaDirectory {
    pub BASECALLS_DIR: PathBuf,
    pub DATA_TYPES: BTreeSet<Data>,
    pub READ_STRUCTURE: String,
    pub LANES: Vec<i32>,
    pub TILE_NUMBERS: Vec<i32>,
    pub FAKE_FILES: Option<bool>,
    pub LINK_LOCS: Option<bool>,
}
impl CheckIlluminaDirectory {
    pub fn doWork(&mut self) -> JResult<i32> {
        let readStructure = ReadStructure::parse(Some(&self.READ_STRUCTURE))?;
        if self.DATA_TYPES.is_empty() {
            self.DATA_TYPES
                .extend(DATA_TYPES_WITHOUT_BARCODE.into_iter().flatten());
        }
        let mapping = OutputMapping::new(Some(&readStructure))?;
        let cycles = mapping.get_output_cycles()?;
        let mut total = 0i32;
        let base = file_path(&self.BASECALLS_DIR);
        let mut failing = Vec::new();
        for &lane in &self.LANES {
            let laneDir = base.join(Files::longLaneStr(lane));
            IOUtil::assertDirectoryIsReadable(&laneDir)
                .map_err(|e| error(e.className(), e.getMessage()))?;
            if Files::hasCbcls(Some(&base), lane)? {
                // The original CBCL branch selects tiles from filter names, even
                // when the caller supplied a TILE_NUMBERS subset for a BCL lane.
                let pattern = format!(r"^{}_(\d{{1,5}}).cbcl$", Files::longLaneStr(lane));
                let mut cbcls = Vec::new();
                for cycleDir in matches(&laneDir, Files::CYCLE_SUBDIRECTORY_PATTERN)? {
                    cbcls.extend(matches(&cycleDir, &pattern)?);
                }
                IOUtil::assertFilesAreReadable(&cbcls)
                    .map_err(|e| error(e.className(), e.getMessage()))?;
                let re = Base::makeLaneTileRegex(Some(".filter"), lane)?;
                let tiled = Pattern::compile(&Base::escapePeriods(Some(&re))?)?;
                let filterFiles =
                    getTiledFiles(Some(&laneDir), Some(&tiled))?.ok_or_else(missing)?;
                let mut tiles = Vec::new();
                for path in &filterFiles {
                    let name = path.file_name().and_then(|s| s.to_str());
                    if let Some(tile) = BaseIlluminaDataProvider::fileToTile(name)? {
                        tiles.push(tile)
                    }
                }
                IOUtil::assertFilesAreReadable(&filterFiles)
                    .map_err(|e| error(e.className(), e.getMessage()))?;
                tiles.sort_by(TILE_NUMBER_COMPARATOR);
                let mut positions =
                    LocsFileReader::new(base.parent().unwrap_or(Path::new("")).join(S_LOCS_FILE))?;
                let mut locs = Vec::new();
                while positions.has_next()? {
                    locs.push(Some(Rc::new(positions.next()?)))
                }
                positions.close();
                let mut filterMap = IlluminaFileMap::new();
                for path in filterFiles {
                    let tile = BaseIlluminaDataProvider::fileToTile(
                        path.file_name().and_then(|s| s.to_str()),
                    )?
                    .ok_or_else(missing)?;
                    filterMap.insert(integer(tile), Some(Arc::new(path)));
                }
                let filterMap = shared(filterMap);
                let locs = shared(locs);
                let files = cbcls
                    .into_iter()
                    .map(|p| Some(Arc::new(p)))
                    .collect::<Vec<_>>();
                for tile in tiles {
                    let mut reader = CbclReader::new(
                        Some(&files),
                        Some(filterMap.clone()),
                        Some(mapping.get_output_read_lengths()),
                        tile,
                        Some(locs.clone()),
                        Some(shared(mapping.get_output_cycles()?)),
                    )
                    .map_err(cbcl_error)?;
                    let checked = (|| {
                        reader.readHeader(tile).map_err(cbcl_error)?;
                        let all = reader.getAllTiles();
                        let all = all.borrow();
                        for (key, value) in all.entrySet().map_err(|e| cbcl_error(e.into()))? {
                            let values = value.as_ref().ok_or_else(missing)?.borrow();
                            let empty = values
                                .iter()
                                .filter(|v| v.getCompressedBlockSize() <= 2)
                                .map(|v| v.getTileNum())
                                .collect::<Vec<_>>();
                            let ix = key.wrapping_sub(1);
                            let cycle = *cycles.get(ix as usize).ok_or_else(|| {
                                error(
                                    "java.lang.ArrayIndexOutOfBoundsException",
                                    format!("Index {ix} out of bounds for length {}", cycles.len()),
                                )
                            })?;
                            if !empty.is_empty() {
                                eprintln!(
                                    "The following tiles have no data for cycle {cycle}\n{}",
                                    list(&empty)
                                )
                            }
                            let files = reader.getFilesForCycle(cycle);
                            let actual = files.iter().fold(0i64, |sum, file| {
                                sum.wrapping_add(
                                    file.metadata()
                                        .map_or(0, |m| m.len() as i64)
                                        .wrapping_sub(i64::from(reader.getHeaderSize())),
                                )
                            });
                            let expected = values.iter().fold(0i64, |sum, t| {
                                sum.wrapping_add(i64::from(t.getCompressedBlockSize()))
                            });
                            if expected != actual {
                                let names = files
                                    .iter()
                                    .map(|p| p.display().to_string())
                                    .collect::<Vec<_>>()
                                    .join(", ");
                                return Err(picard(format!(
                                    "File [{names}] is not the expected size of {expected} instead it is {actual}"
                                )));
                            }
                        }
                        Ok(())
                    })();
                    reader.close();
                    checked?;
                }
            } else {
                let mut util = Files::new(Some(&base), lane)?;
                let mut expected = util.getExpectedTiles()?;
                if !self.TILE_NUMBERS.is_empty() {
                    expected.retain(|v| self.TILE_NUMBERS.contains(v))
                }
                if as_bool(self.LINK_LOCS, "LINK_LOCS")? {
                    self.createLocFileSymlinks(&util, lane)?;
                    util = Files::new(Some(&base), lane)?;
                }
                let count = Self::verifyLane(
                    &mut util,
                    &expected,
                    &mapping.get_output_cycles()?,
                    &self.DATA_TYPES,
                    as_bool(self.FAKE_FILES, "FAKE_FILES")?,
                )?;
                if count > 0 {
                    eprintln!("Lane {lane} FAILED  Total Errors: {count}");
                    total = total.wrapping_add(count);
                    failing.push(lane);
                } else {
                    eprintln!("Lane {lane} SUCCEEDED ")
                }
            }
        }
        if total == 0 {
            eprintln!("SUCCEEDED!  All required files are present and non-empty.");
            Ok(0)
        } else {
            if let Err(e) = fs::write("./errors.count", total.to_string()) {
                eprintln!("Unable to write number of errors to file: {e}")
            }
            eprintln!(
                "FAILED! There were {total} in the following lanes: {}",
                list(&failing)
            );
            Ok(1)
        }
    }
    pub fn createLocFileSymlinks(&self, util: &Files, lane: i32) -> JResult<()> {
        let base = file_path(&self.BASECALLS_DIR);
        let parent=base.parent().filter(|p|!p.as_os_str().is_empty()).ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "java.io.File.getAbsolutePath()" because the return value of "java.io.File.getParentFile()" is null"#))?;
        let parent = absolute_path(parent);
        let source = parent.join(S_LOCS_FILE);
        let directory = parent.join(Files::longLaneStr(lane));
        if !source.exists() {
            return Err(picard(format!(
                "Locations file {} does not exist.",
                source.display()
            )));
        }
        if !directory.exists() && fs::create_dir_all(&directory).is_err() {
            return Err(picard(format!(
                "Could not create lane directory: {}.",
                directory.display()
            )));
        }
        // As in the source, link every InterOp tile before applying the caller's
        // subset during verification. Replace destinations without following them.
        for tile in util.getExpectedTiles()? {
            let name = directory.join(format!("s_{lane}_{tile}.locs"));
            let dest = if name.is_dir() {
                name.join(S_LOCS_FILE)
            } else {
                name
            };
            let link = || std::os::unix::fs::symlink(&source, &dest);
            let result = match link() {
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                    let tmp = directory.join(format!(".locs.{}.{tile}", std::process::id()));
                    std::os::unix::fs::symlink(&source, &tmp).and_then(|()| {
                        let result = fs::rename(&tmp, &dest);
                        if result.is_err() {
                            let _ = fs::remove_file(tmp);
                        }
                        result
                    })
                }
                r => r,
            };
            if let Err(e) = result {
                if e.kind() == std::io::ErrorKind::NotADirectory {
                    return Err(picard("Could not create symlink: ln: Not a directory\n"));
                }
                let detail = e.to_string();
                let reason = detail.split(" (os error").next().unwrap_or(&detail);
                return Err(picard(format!(
                    "Could not create symlink: ln: failed to create symbolic link '{}': {reason}\n",
                    dest.display()
                )));
            }
        }
        Ok(())
    }
    pub fn verifyLane(
        util: &mut Files,
        tiles: &[i32],
        cycles: &[i32],
        types: &BTreeSet<Data>,
        fake: bool,
    ) -> JResult<i32> {
        if tiles.is_empty() {
            return Err(picard(
                "0 input tiles were specified!  Check to make sure this lane is in the InterOp file!",
            ));
        }
        if cycles.is_empty() {
            return Err(picard("0 output cycles were specified!"));
        }
        let expected = tiles.iter().copied().map(Some).collect::<Vec<_>>();
        let types = types.iter().copied().map(Some).collect::<Vec<_>>();
        let formats = Factory::determineFormats(Some(&types), Some(util))?;
        let missing = Factory::findUnmatchedTypes(Some(&types), Some(&formats))?;
        if !missing.is_empty() {
            if fake {
                for &ty in &missing {
                    let format = Factory::findPreferredFormat(ty, Some(util))?;
                    util.getUtil(format)?.borrow_mut().fakeFiles(
                        Some(&expected),
                        Some(cycles),
                        format,
                    )?;
                }
            }
            let names = missing
                .iter()
                .flatten()
                .map(|v| v.name())
                .collect::<Vec<_>>()
                .join(", ");
            eprintln!(
                "Could not find a format with available files for the following data types: {names}"
            );
        }
        let mut count = missing.len() as i32;
        let tiles = shared(expected);
        for (format, _) in formats {
            let item = util.getUtil(Some(format))?;
            let mut selected = item.borrow_mut();
            selected.setTilesForPerRunFile(Some(tiles.clone()))?;
            let expected = tiles.borrow();
            let errors = selected.verify(Some(&expected), Some(cycles))?;
            if !errors.is_empty() && fake {
                selected.fakeFiles(Some(&expected), Some(cycles), Some(format))?;
            }
            count = count.wrapping_add(errors.len() as i32);
            for msg in errors {
                eprintln!("{msg}")
            }
        }
        Ok(count)
    }
    pub fn customCommandLineValidation(&self) -> JResult<Option<Vec<String>>> {
        IOUtil::assertDirectoryIsReadable(file_path(&self.BASECALLS_DIR))
            .map_err(|e| error(e.className(), e.getMessage()))?;
        Ok(self.LANES.iter().any(|&lane| lane < 1).then(|| {
            vec![format!(
                "LANES must be greater than or equal to 1.  LANES passed in {}",
                list(&self.LANES)
            )]
        }))
    }
}
