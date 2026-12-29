//! Port of `picard/illumina/CheckIlluminaDirectory.java` (owner: T33B).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    basecalls_converter::{DATA_TYPES_WITHOUT_BARCODE, DirectoryDataTypes},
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
            cbcl_reader::CbclReader,
            locs_file_reader::LocsFileReader,
        },
    },
};
use crate::helpers::h_tile::{TILE_NUMBER_COMPARATOR, get_tiled_files};
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, Outcome, error, picard_error},
    lifecycle,
};
use ruhtsjdk::htsjdk::samtools::util::{IOUtil, Log};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
    sync::Arc,
};

fn log() -> Log {
    lifecycle::log("CheckIlluminaDirectory")
}
fn missing() -> JavaException {
    exceptions::without_message("java.lang.NullPointerException")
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
    pub DATA_TYPES: DirectoryDataTypes,
    pub READ_STRUCTURE: String,
    pub LANES: Vec<i32>,
    pub TILE_NUMBERS: Vec<i32>,
    pub FAKE_FILES: Option<bool>,
    pub LINK_LOCS: Option<bool>,
}
impl CheckIlluminaDirectory {
    pub fn doWork(&mut self) -> Outcome<i32> {
        let readStructure = ReadStructure::parse(Some(&self.READ_STRUCTURE))?;
        if self.DATA_TYPES.is_empty() {
            self.DATA_TYPES = DATA_TYPES_WITHOUT_BARCODE.into();
        }
        let mapping = OutputMapping::new(Some(&readStructure))?;
        let log = log();
        let lanes: Vec<_> = self.LANES.iter().map(i32::to_string).collect();
        log.info([format!(
            "Checking lanes({} in basecalls directory ({})\n",
            lanes.join(","),
            absolute_path(&self.BASECALLS_DIR).display()
        )]);
        let cycles = mapping.get_output_cycles()?;
        log.info([format!("Expected cycles: {}", list(&cycles))]);
        let mut total = 0i32;
        let base = IOUtil::filePath(&self.BASECALLS_DIR);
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
                    get_tiled_files(Some(&laneDir), Some(&tiled))?.ok_or_else(missing)?;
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
                    locs.push(positions.next()?)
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
                let filterMap = Arc::new(filterMap);
                let locs: Arc<[_]> = locs.into();
                let files = cbcls.into_iter().map(Arc::new).collect::<Vec<_>>();
                for tile in tiles {
                    let mut reader = CbclReader::new(
                        &files,
                        filterMap.clone(),
                        mapping.get_output_read_lengths(),
                        tile,
                        Some(locs.clone()),
                        mapping.get_output_cycles()?.into(),
                    )?;
                    let checked: Outcome = (|| {
                        reader.readHeader(tile)?;
                        for (key, values) in reader.getAllTiles() {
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
                                log.warn([format!(
                                    "The following tiles have no data for cycle {cycle}"
                                )]);
                                log.warn([list(&empty)]);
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
                            let names = files
                                .iter()
                                .map(|p| p.display().to_string())
                                .collect::<Vec<_>>()
                                .join(", ");
                            log.debug([format!("Key: {key}; Cycle: {cycle}; File: [{names}]; Expected size: {expected}; Actual size: {actual}")]);
                            if expected != actual {
                                return Err(picard_error(format!(
                                    "File [{names}] is not the expected size of {expected} instead it is {actual}"
                                ))
                                .into());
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
                log.info([format!("Checking lane {lane}")]);
                log.info([format!("Expected tiles: {}", list(&expected))]);
                let count = Self::verifyLane(
                    &mut util,
                    &expected,
                    &mapping.get_output_cycles()?,
                    &self.DATA_TYPES,
                    as_bool(self.FAKE_FILES, "FAKE_FILES")?,
                )?;
                if count > 0 {
                    log.info([format!("Lane {lane} FAILED  Total Errors: {count}")]);
                    total = total.wrapping_add(count);
                    failing.push(lane);
                } else {
                    log.info([format!("Lane {lane} SUCCEEDED ")]);
                }
            }
        }
        if total == 0 {
            log.info(["SUCCEEDED!  All required files are present and non-empty."]);
            Ok(0)
        } else {
            const COUNT: &str = "./errors.count";
            if let Err(e) = fs::write(COUNT, total.to_string()) {
                // Java's compiler takes the exception for a part of the text.
                let e = exceptions::nio_file(COUNT, &e);
                log.error([format!("Unable to write number of errors to file{e}")]);
            }
            log.info([format!(
                "FAILED! There were {total} in the following lanes: {}",
                list(&failing)
            )]);
            Ok(1)
        }
    }
    pub fn createLocFileSymlinks(&self, util: &Files, lane: i32) -> JResult<()> {
        let base = IOUtil::filePath(&self.BASECALLS_DIR);
        let parent=base.parent().filter(|p|!p.as_os_str().is_empty()).ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "java.io.File.getAbsolutePath()" because the return value of "java.io.File.getParentFile()" is null"#))?;
        let parent = absolute_path(parent);
        let source = parent.join(S_LOCS_FILE);
        let directory = parent.join(Files::longLaneStr(lane));
        if !source.exists() {
            return Err(picard_error(format!(
                "Locations file {} does not exist.",
                source.display()
            )));
        }
        if !directory.exists() && fs::create_dir_all(&directory).is_err() {
            return Err(picard_error(format!(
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
                    return Err(picard_error(
                        "Could not create symlink: ln: Not a directory\n",
                    ));
                }
                let reason = exceptions::reason(&e);
                return Err(picard_error(format!(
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
    ) -> Outcome<i32> {
        if tiles.is_empty() {
            return Err(picard_error(
                "0 input tiles were specified!  Check to make sure this lane is in the InterOp file!",
            )
            .into());
        }
        if cycles.is_empty() {
            return Err(picard_error("0 output cycles were specified!").into());
        }
        let expected = tiles.iter().copied().map(Some).collect::<Vec<_>>();
        let types = types.iter().copied().map(Some).collect::<Vec<_>>();
        let formats = Factory::determineFormats(Some(&types), Some(util))?;
        let missing = Factory::findUnmatchedTypes(Some(&types), Some(&formats))?;
        if !missing.is_empty() {
            if fake {
                for &ty in &missing {
                    let format = Factory::findPreferredFormat(ty, Some(util))?;
                    log().info([format!(
                        "Faking files for {}",
                        ty.map_or("null", |ty| ty.name())
                    )]);
                    util.getUtil(format)?
                        .fakeFiles(Some(&expected), Some(cycles), format)?;
                }
            }
            let names = missing
                .iter()
                .flatten()
                .map(|v| v.name())
                .collect::<Vec<_>>()
                .join(", ");
            log().info([format!(
                "Could not find a format with available files for the following data types: {names}"
            )]);
        }
        let mut count = missing.len() as i32;
        for (format, _) in formats {
            let selected = util.getUtil(Some(format))?;
            selected.setTilesForPerRunFile(&expected)?;
            let errors = selected.verify(Some(&expected), Some(cycles))?;
            if !errors.is_empty() && fake {
                selected.fakeFiles(Some(&expected), Some(cycles), Some(format))?;
            }
            count = count.wrapping_add(errors.len() as i32);
            for msg in errors {
                log().info([msg]);
            }
        }
        Ok(count)
    }
    pub fn customCommandLineValidation(&self) -> JResult<Option<Vec<String>>> {
        IOUtil::assertDirectoryIsReadable(IOUtil::filePath(&self.BASECALLS_DIR))
            .map_err(|e| error(e.className(), e.getMessage()))?;
        Ok(self.LANES.iter().any(|&lane| lane < 1).then(|| {
            vec![format!(
                "LANES must be greater than or equal to 1.  LANES passed in {}",
                list(&self.LANES)
            )]
        }))
    }
}
