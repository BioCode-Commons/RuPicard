//! Port of `picard/illumina/parser/MultiTileBclParser.java` (owner: T33A).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    bcl_data::BclData,
    bcl_parser::{BclParser, exhausted, paths},
    cycle_illumina_file_map::CycleIlluminaFileMap,
    illumina_file_map::FileRef,
    output_mapping::OutputMapping,
    per_tile_cycle_parser::{CycleFilesParser, CycleParserFactory, PerTileCycleParser},
    per_tile_parser::unsupported,
    readers::{
        bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
        bcl_reader::{BclReader, FileList, Wanted},
    },
    tile_index::TileIndex,
};
use crate::helpers::exceptions::{Outcome, null};
use std::{
    cell::RefCell,
    ops::{Deref, DerefMut},
    path::Path,
    rc::Rc,
    sync::Arc,
};

pub type SharedBclReader = Rc<RefCell<BclReader>>;
pub struct MultiTileBclParser(BclParser<MultiTileFactory>);

impl Deref for MultiTileBclParser {
    type Target = BclParser<MultiTileFactory>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for MultiTileBclParser {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl MultiTileBclParser {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        directory: Option<&Path>,
        lane: i32,
        tilesToCycleFiles: CycleIlluminaFileMap,
        outputMapping: Option<Arc<OutputMapping>>,
        applyEamssFilter: bool,
        bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
        tileIndex: Option<Arc<TileIndex>>,
        wanted: Option<Wanted>,
    ) -> Outcome<Self> {
        // The superclass constructor dispatches to initialize before
        // MultiTileBclParser assigns its final tileIndex field.
        let factory = MultiTileFactory {
            tileIndex: None,
            outputMapping: outputMapping.clone(),
            bclQualityEvaluationStrategy,
            wanted,
            cycleFileParser: None,
        };
        let base = PerTileCycleParser::new(
            directory,
            lane,
            tilesToCycleFiles,
            outputMapping,
            "picard.illumina.parser.MultiTileBclParser",
            factory,
        )?;
        let mut parser = Self(BclParser::from_base(base, applyEamssFilter)?);
        parser.factory.tileIndex = tileIndex;
        parser.initialize()?;
        Ok(parser)
    }

    #[doc(hidden)]
    pub fn cycle_file_parser(&self) -> Option<MultiTileBclDataCycleFileParser> {
        self.factory.cycleFileParser.clone()
    }
}

pub struct MultiTileFactory {
    tileIndex: Option<Arc<TileIndex>>,
    outputMapping: Option<Arc<OutputMapping>>,
    pub bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
    wanted: Option<Wanted>,
    cycleFileParser: Option<MultiTileBclDataCycleFileParser>,
}

impl MultiTileFactory {
    fn makeReader(&self, files: FileList<'_>, tile: i32) -> Outcome<Option<CountLimitedIterator>> {
        let Some(index) = self.tileIndex.as_deref() else {
            return Ok(None);
        };
        let mapping=self.outputMapping.as_ref().ok_or_else(||null(
            r#"Cannot invoke "picard.illumina.parser.OutputMapping.getOutputReadLengths()" because "this.outputMapping" is null"#))?;
        let mut reader = BclReader::makeSeekable(
            files,
            self.bclQualityEvaluationStrategy.clone(),
            Some(mapping.get_output_read_lengths()),
        )?;
        if let Some(wanted) = &self.wanted {
            reader.setWanted(wanted.clone());
        }
        let count = reader.seek(files, Some(index), tile)?;
        Ok(Some(CountLimitedIterator::new(
            Some(Rc::new(RefCell::new(reader))),
            count,
        )))
    }
}

impl CycleParserFactory for MultiTileFactory {
    type Parser = MultiTileBclDataCycleFileParser;
    fn initialize(parser: &mut PerTileCycleParser<Self>) -> Outcome {
        if parser.factory.tileIndex.is_some() {
            parser.seekToTile(parser.currentTile)?;
        }
        Ok(())
    }

    fn replaceCycleFileParser(
        &mut self,
        current_tile: i32,
        files: Vec<Option<FileRef>>,
        _previous: Option<&mut Self::Parser>,
    ) -> Outcome<Option<Self::Parser>> {
        // Keep the original reader, including any clusters prefetched by
        // an earlier hasNext. Seeking does not invalidate the BCL queue.
        self.makeCycleFileParser(current_tile, files)
    }

    fn makeCycleFileParser(
        &mut self,
        current_tile: i32,
        files: Vec<Option<FileRef>>,
    ) -> Outcome<Option<Self::Parser>> {
        let files = paths(files);
        if let Some(parser) = self.cycleFileParser.as_mut() {
            let reader=parser.getReader()?.ok_or_else(||null(concat!(
                r#"Cannot invoke "picard.illumina.parser.readers.BclReader.seek(java.util.List, picard.illumina.parser.TileIndex, int)" "#,
                r#"because the return value of "picard.illumina.parser.MultiTileBclParser$MultiTileBclDataCycleFileParser.getReader()" is null"#
            )))?;
            let count =
                reader
                    .borrow_mut()
                    .seek(Some(&files), self.tileIndex.as_deref(), current_tile)?;
            parser.setCurrentTile(current_tile);
            parser.resetClusterLimit(count)?;
        } else {
            self.cycleFileParser = Some(MultiTileBclDataCycleFileParser::new(
                self,
                Some(&files),
                current_tile,
            )?);
        }
        Ok(self.cycleFileParser.clone())
    }
}

pub struct CountLimitedIterator {
    underlyingIterator: Option<SharedBclReader>,
    recordLimit: i32,
    numRecordsRead: i32,
}

impl CountLimitedIterator {
    pub fn getUnderlyingIterator(&self) -> Option<SharedBclReader> {
        self.underlyingIterator.clone()
    }

    pub fn new(underlyingIterator: Option<SharedBclReader>, recordLimit: i32) -> Self {
        Self {
            underlyingIterator,
            recordLimit,
            numRecordsRead: 0,
        }
    }

    fn reader(&self, method: &str) -> Outcome<&SharedBclReader> {
        Ok(self.underlyingIterator.as_ref().ok_or_else(||null(format!(
            r#"Cannot invoke "picard.illumina.parser.readers.BclReader.{method}()" because "this.underlyingIterator" is null"#
        )))?)
    }

    pub fn close(&mut self) -> Outcome {
        self.reader("close")?.borrow_mut().close();
        Ok(())
    }

    pub fn hasNext(&mut self) -> Outcome<bool> {
        Ok(self.numRecordsRead < self.recordLimit
            && self.reader("hasNext")?.borrow_mut().hasNext()?)
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Outcome<BclData> {
        if !self.hasNext()? {
            return Err(exhausted());
        }
        self.numRecordsRead += 1;
        self.reader("next")?.borrow_mut().next()
    }

    pub fn remove(&self) -> Outcome {
        Err(unsupported().into())
    }
}

struct CycleState {
    reader: Option<CountLimitedIterator>,
    currentTile: i32,
}

/// Both the subclass field and the superclass field refer to one parser.
/// A retained handle observes subsequent seeks and count resets.
#[derive(Clone)]
pub struct MultiTileBclDataCycleFileParser(Rc<RefCell<CycleState>>);

impl MultiTileBclDataCycleFileParser {
    fn new(factory: &MultiTileFactory, files: FileList<'_>, currentTile: i32) -> Outcome<Self> {
        let reader = factory.makeReader(files, currentTile)?;
        Ok(Self(Rc::new(RefCell::new(CycleState {
            reader,
            currentTile,
        }))))
    }

    pub fn getCurrentTile(&self) -> i32 {
        self.0.borrow().currentTile
    }

    pub fn getReader(&self) -> Outcome<Option<SharedBclReader>> {
        let state = self.0.borrow();
        let reader=state.reader.as_ref().ok_or_else(||null(concat!(
            r#"Cannot invoke "picard.illumina.parser.MultiTileBclParser$CountLimitedIterator.getUnderlyingIterator()" "#,
            r#"because "this.reader" is null"#
        )))?;
        Ok(reader.getUnderlyingIterator())
    }

    pub fn resetClusterLimit(&mut self, numClustersInTile: i32) -> Outcome {
        let mut state = self.0.borrow_mut();
        let reader = state.reader.as_mut().ok_or_else(|| {
            null(r#"Cannot assign field "recordLimit" because "this.reader" is null"#)
        })?;
        reader.recordLimit = numClustersInTile;
        reader.numRecordsRead = 0;
        Ok(())
    }

    pub fn setCurrentTile(&mut self, currentTile: i32) {
        self.0.borrow_mut().currentTile = currentTile;
    }
}

impl CycleFilesParser for MultiTileBclDataCycleFileParser {
    type Data = BclData;
    fn close(&mut self) -> Outcome {
        self.0.borrow_mut().reader.as_mut().ok_or_else(||null(
            r#"Cannot invoke "picard.illumina.parser.MultiTileBclParser$CountLimitedIterator.close()" because "this.reader" is null"#))?.close()
    }
    fn next(&mut self) -> Outcome<BclData> {
        if !self.hasNext()? {
            return Err(exhausted());
        }
        self.0
            .borrow_mut()
            .reader
            .as_mut()
            .ok_or_else(exhausted)?
            .next()
    }
    fn hasNext(&mut self) -> Outcome<bool> {
        let mut state = self.0.borrow_mut();
        let Some(reader) = state.reader.as_mut() else {
            return Ok(false);
        };
        match reader.hasNext() {
            Err(e) if e.class() == "java.lang.NullPointerException" => Ok(false),
            result => result,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        illumina_file_map::{IlluminaFileMap, integer},
        read_structure::ReadStructure,
    };
    use super::*;

    #[test]
    fn nonpositive_limits_short_circuit_a_null_iterator() {
        for limit in [i32::MIN, -1, 0] {
            let mut limited = CountLimitedIterator::new(None, limit);
            assert!(limited.getUnderlyingIterator().is_none());
            assert!(!limited.hasNext().unwrap());
            assert_eq!(
                limited.next().unwrap_err().toString(),
                exhausted().toString()
            );
            assert_eq!(
                limited.close().unwrap_err().class(),
                "java.lang.NullPointerException"
            );
            assert_eq!(
                limited.remove().unwrap_err().toString(),
                "java.lang.UnsupportedOperationException"
            );
        }
        assert_eq!(
            CountLimitedIterator::new(None, 1)
                .hasNext()
                .unwrap_err()
                .class(),
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn null_tile_index_defers_construction_and_retains_failed_child() {
        let mut files = IlluminaFileMap::new();
        files.insert(integer(4), None);
        let mut cycles = CycleIlluminaFileMap::new();
        cycles.insert(integer(1), files);
        let mapping = OutputMapping::new(Some(&ReadStructure::parse(Some("1T")).unwrap())).unwrap();
        let mut parser = MultiTileBclParser::new(
            None,
            1,
            cycles,
            Some(Arc::new(mapping)),
            true,
            None,
            None,
            None,
        )
        .unwrap();
        assert!(parser.cycle_file_parser().is_none());
        assert_eq!(
            parser.hasNext().unwrap_err().class(),
            "java.lang.NullPointerException"
        );
        parser.seekToTile(4).unwrap();
        let mut original = parser.cycle_file_parser().unwrap();
        assert!(!original.hasNext().unwrap());
        assert_eq!(
            original.next().unwrap_err().toString(),
            exhausted().toString()
        );
        original.setCurrentTile(5);
        assert_eq!(parser.cycle_file_parser().unwrap().getCurrentTile(), 5);
        assert_eq!(parser.currentTile, 4);
        assert_eq!(
            parser.seekToTile(9).unwrap_err().class(),
            "java.lang.NullPointerException"
        );
        assert_eq!(parser.currentTile, 9);
        assert_eq!(parser.cycle_file_parser().unwrap().getCurrentTile(), 5);
    }
}
