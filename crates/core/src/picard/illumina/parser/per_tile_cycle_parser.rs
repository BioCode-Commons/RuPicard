//! Port of `picard/illumina/parser/PerTileCycleParser.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    cycle_illumina_file_map::CycleIlluminaFileMap,
    illumina_data::IlluminaData,
    illumina_file_map::{FileRef, integer},
    output_mapping::OutputMapping,
};
use crate::helpers::exceptions::{self, Outcome, null};
use crate::helpers::paths::absolute_path;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::throwable::{JResult, ThrowableRef};
use std::{
    collections::BTreeSet,
    ops::Bound,
    path::{Path, PathBuf},
    sync::Arc,
};

/// The factory supplies the subclass hooks. MultiTileBclParser can override
/// replacement to seek the existing reader without first closing it.
pub trait CycleParserFactory: Sized {
    type Parser: CycleFilesParser;
    fn replaceCycleFileParser(
        &mut self,
        current_tile: i32,
        files: Vec<Option<FileRef>>,
        previous: Option<&mut Self::Parser>,
    ) -> Outcome<Option<Self::Parser>> {
        if let Some(parser) = previous {
            parser.close()?;
        }
        self.makeCycleFileParser(current_tile, files)
    }
    fn makeCycleFileParser(
        &mut self,
        current_tile: i32,
        files: Vec<Option<FileRef>>,
    ) -> Outcome<Option<Self::Parser>>;
    fn initialize(parser: &mut PerTileCycleParser<Self>) -> Outcome;
}

pub trait CycleFilesParser {
    type Data: IlluminaData;
    fn close(&mut self) -> Outcome;
    fn next(&mut self) -> Outcome<Self::Data>;
    fn hasNext(&mut self) -> Outcome<bool>;
}

pub struct PerTileCycleParser<F: CycleParserFactory> {
    laneDirectory: PathBuf,
    lane: i32,
    cycleFilesParser: Option<F::Parser>,
    pub outputMapping: Option<Arc<OutputMapping>>,
    pub currentTile: i32,
    cyclesToTileFiles: CycleIlluminaFileMap,
    tileOrder: BTreeSet<i32>,
    class_name: &'static str,
    pub factory: F,
}

// IlluminaFileUtil.longLaneStr pads the string, including its sign.
fn longLaneStr(lane: i32) -> String {
    format!("L{:0>3}", lane.to_string())
}

fn exhausted() -> ThrowableRef {
    exceptions::without_message("java.util.NoSuchElementException").into()
}

impl<F: CycleParserFactory> PerTileCycleParser<F> {
    pub fn new(
        directory: Option<&Path>,
        lane: i32,
        cyclesToTileFiles: CycleIlluminaFileMap,
        outputMapping: Option<Arc<OutputMapping>>,
        class_name: &'static str,
        factory: F,
    ) -> Outcome<Self> {
        let tileOrder = Self::getTileOrder(&cyclesToTileFiles);
        let child = longLaneStr(lane);
        let laneDirectory = match directory {
            None => PathBuf::from(child),
            Some(path) if path.as_os_str().is_empty() => Path::new("/").join(child),
            Some(path) => IOUtil::filePath(path).join(child),
        };
        let currentTile = tileOrder.first().copied().ok_or_else(exhausted)?;
        Ok(Self {
            laneDirectory,
            lane,
            cycleFilesParser: None,
            outputMapping,
            currentTile,
            cyclesToTileFiles,
            tileOrder,
            class_name,
            factory,
        })
    }

    fn getTileOrder(cyclesToTileFiles: &CycleIlluminaFileMap) -> BTreeSet<i32> {
        let tiles = cyclesToTileFiles.values().flat_map(|map| map.keys());
        tiles.map(|tile| **tile).collect()
    }

    pub fn initialize(&mut self) -> Outcome {
        F::initialize(self)
    }

    pub fn seekToTile(&mut self, tile: i32) -> Outcome {
        self.currentTile = tile;
        // A cycle without a file for this tile contributes a null.
        let maps = self.cyclesToTileFiles.values();
        let files: Vec<_> = maps.map(|map| map.get(&tile).cloned().flatten()).collect();
        let totalCycles = files.len() as i32;
        // A failed replacement leaves the old parser installed, even if it
        // was already closed. A cycle count failure leaves the new one.
        self.cycleFilesParser =
            self.factory
                .replaceCycleFileParser(tile, files, self.cycleFilesParser.as_mut())?;
        let expected=self.outputMapping.as_ref().ok_or_else(||null(
            r#"Cannot invoke "picard.illumina.parser.OutputMapping.getTotalOutputCycles()" because "this.outputMapping" is null"#))?.get_total_output_cycles();
        if totalCycles != expected {
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "Number of cycle OUTPUT files found ({totalCycles}) does not equal the number expected ({expected})"
                ),
            )
            .into());
        }
        Ok(())
    }

    fn parser(&mut self, method: &str) -> Outcome<&mut F::Parser> {
        Ok(self.cycleFilesParser.as_mut().ok_or_else(||null(format!(
            r#"Cannot invoke "picard.illumina.parser.PerTileCycleParser$CycleFilesParser.{method}()" because "this.cycleFilesParser" is null"#
        )))?)
    }

    fn higher(&self) -> JResult<i32> {
        self.tileOrder.range((Bound::Excluded(self.currentTile),Bound::Unbounded))
            .next().copied().ok_or_else(||null(
                r#"Cannot invoke "java.lang.Integer.intValue()" because the return value of "java.util.TreeSet.higher(Object)" is null"#))
    }

    // Picard throws on exhaustion and exposes a separate hasNext method.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Outcome<<F::Parser as CycleFilesParser>::Data> {
        if !self.hasNext()? {
            return Err(exceptions::error(
                "java.util.NoSuchElementException",
                format!(
                    "IlluminaData is missing in lane {} at directory location {}",
                    self.lane,
                    absolute_path(&self.laneDirectory).display()
                ),
            )
            .into());
        }
        // The second hasNext call is observable. Advance by only one tile,
        // even if that tile is empty.
        if !self.parser("hasNext")?.hasNext()? {
            self.seekToTile(self.higher()?)?;
        }
        self.parser("next")?.next()
    }

    pub fn hasNext(&mut self) -> Outcome<bool> {
        Ok(self.parser("hasNext")?.hasNext()?
            || self.tileOrder.last().is_some_and(|&t| self.currentTile < t))
    }

    pub fn getTileOfNextCluster(&mut self) -> Outcome<i32> {
        if self.parser("hasNext")?.hasNext()? {
            return Ok(self.currentTile);
        }
        if self.tileOrder.last().is_some_and(|&t| self.currentTile < t) {
            return Ok(self.higher()?);
        }
        Err(exhausted())
    }

    pub fn verifyData(&self, tiles: Option<&[Option<i32>]>, cycles: Option<&[i32]>) -> JResult<()> {
        let map = &self.cyclesToTileFiles;
        // Java's null default deliberately uses the cycle keys as tiles.
        let tiles: Vec<_> = match tiles {
            Some(values) => values.iter().map(|v| v.map(integer)).collect(),
            None => map.keys().cloned().map(Some).collect(),
        };
        map.assertValid(Some(&tiles), cycles)
    }

    pub fn remove(&self) -> JResult<()> {
        Err(exceptions::error(
            "java.lang.UnsupportedOperationException",
            format!("Remove is not supported by {}", self.class_name),
        ))
    }

    pub fn close(&mut self) -> Outcome {
        self.parser("close")?.close()
    }
}

#[cfg(test)]
mod tests {
    use super::super::{illumina_file_map::IlluminaFileMap, read_structure::ReadStructure};
    use super::*;
    #[derive(Debug)]
    struct Value(i32);
    impl IlluminaData for Value {}

    struct Reader {
        tile: i32,
        left: i32,
        closed: bool,
        probes: usize,
    }
    impl CycleFilesParser for Reader {
        type Data = Value;
        fn close(&mut self) -> Outcome {
            self.closed = true;
            Ok(())
        }
        fn next(&mut self) -> Outcome<Value> {
            if self.left == 0 {
                return Err(exhausted());
            }
            self.left -= 1;
            Ok(Value(self.tile))
        }
        fn hasNext(&mut self) -> Outcome<bool> {
            self.probes += 1;
            Ok(self.left > 0)
        }
    }

    #[derive(Default)]
    struct Factory {
        files: Vec<Option<FileRef>>,
        fail: bool,
        empty: bool,
    }
    impl CycleParserFactory for Factory {
        type Parser = Reader;
        fn makeCycleFileParser(
            &mut self,
            tile: i32,
            files: Vec<Option<FileRef>>,
        ) -> Outcome<Option<Reader>> {
            self.files = files;
            if self.fail {
                return Err(exhausted());
            }
            Ok(Some(Reader {
                tile,
                left: i32::from(!self.empty),
                closed: false,
                probes: 0,
            }))
        }
        fn initialize(parser: &mut PerTileCycleParser<Self>) -> Outcome {
            parser.seekToTile(parser.currentTile)
        }
    }
    fn setup() -> PerTileCycleParser<Factory> {
        let mut cycles = CycleIlluminaFileMap::new();
        for (cycle, tile) in [(8, 15), (2, 5), (3, 10)] {
            let mut files = IlluminaFileMap::new();
            files.insert(
                integer(tile),
                Some(Arc::new(PathBuf::from(format!("{cycle}-{tile}")))),
            );
            cycles.insert(integer(cycle), files);
        }
        let reads = ReadStructure::parse(Some("3T")).unwrap();
        let output = OutputMapping::new(Some(&reads)).unwrap();
        PerTileCycleParser::new(
            None,
            -1,
            cycles,
            Some(Arc::new(output)),
            "test.Reader",
            Factory::default(),
        )
        .unwrap()
    }

    #[test]
    fn initialization_is_explicit_and_files_are_in_cycle_order() {
        let mut p = setup();
        assert_eq!(p.currentTile, 5);
        assert_eq!(p.laneDirectory, Path::new("L0-1"));
        assert_eq!(
            p.close().unwrap_err().class(),
            "java.lang.NullPointerException"
        );
        p.initialize().unwrap();
        assert_eq!(
            p.factory.files,
            vec![Some(Arc::new(PathBuf::from("2-5"))), None, None]
        );
        assert_eq!(p.next().unwrap().0, 5);
        assert_eq!(p.cycleFilesParser.as_ref().unwrap().probes, 2);
        assert_eq!(p.getTileOfNextCluster().unwrap(), 10);
        assert_eq!(p.currentTile, 5);
    }

    #[test]
    fn replacing_and_verifying_have_different_failure_points() {
        let mut p = setup();
        p.initialize().unwrap();
        p.factory.fail = true;
        assert_eq!(
            p.seekToTile(13).unwrap_err().toString(),
            exhausted().toString()
        );
        let prior = p.cycleFilesParser.as_ref().unwrap();
        assert!(prior.closed);
        assert_eq!((prior.tile, p.currentTile), (5, 13));
        p.factory.fail = false;
        p.cyclesToTileFiles.remove(&2);
        let err = p.seekToTile(15).unwrap_err();
        assert_eq!(err.class(), "picard.PicardException");
        assert_eq!(p.next().unwrap().0, 15);
    }

    #[test]
    fn advancing_stops_on_the_first_empty_tile() {
        let mut p = setup();
        p.initialize().unwrap();
        p.next().unwrap();
        p.factory.empty = true;
        assert_eq!(p.next().unwrap_err().toString(), exhausted().toString());
        assert_eq!(p.currentTile, 10);
        assert_eq!(p.getTileOfNextCluster().unwrap(), 15);
        assert_eq!(p.next().unwrap_err().toString(), exhausted().toString());
        assert_eq!(p.currentTile, 15);
        assert_eq!(
            p.getTileOfNextCluster().unwrap_err().toString(),
            exhausted().toString()
        );
        assert!(p.next().unwrap_err().getMessage().is_some());
    }

    #[test]
    fn verify_data_uses_cycle_keys_for_null_tiles() {
        let p = setup();
        let err = p.verifyData(None, Some(&[1, 2, 3])).unwrap_err();
        assert_eq!(
            err.message.unwrap().to_string(),
            "Expected CycledIlluminaFileMap to contain 3 tiles but only 1 were found!"
        );
        p.verifyData(Some(&[None]), Some(&[8, 8, 8])).unwrap();
    }
}
