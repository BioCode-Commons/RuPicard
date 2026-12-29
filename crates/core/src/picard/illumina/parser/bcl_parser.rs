//! Port of `picard/illumina/parser/BclParser.java` (owner: T33A).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    bcl_data::BclData,
    cycle_illumina_file_map::CycleIlluminaFileMap,
    illumina_data_type::IlluminaDataType,
    illumina_file_map::FileRef,
    output_mapping::OutputMapping,
    per_tile_cycle_parser::{CycleFilesParser, CycleParserFactory, PerTileCycleParser},
    readers::{
        bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
        bcl_reader::{BclReader, FileList, Wanted},
    },
};
use crate::helpers::exceptions::{self, Outcome, null};
use rupicard_jdk::java::lang::throwable::ThrowableRef;
use std::{
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    sync::Arc,
};

const EAMSS_M2_GE_THRESHOLD: u8 = 30;
const EAMSS_S1_LT_THRESHOLD: u8 = 15;
const SUPPORTED_TYPES: &[IlluminaDataType] =
    &[IlluminaDataType::BaseCalls, IlluminaDataType::QualityScores];

pub(super) fn exhausted() -> ThrowableRef {
    exceptions::without_message("java.util.NoSuchElementException").into()
}

pub(super) fn paths(files: Vec<Option<FileRef>>) -> Vec<Option<PathBuf>> {
    files
        .into_iter()
        .map(|p| p.map(Arc::unwrap_or_clone))
        .collect()
}

pub struct BclParser<F: CycleParserFactory = BclFactory> {
    base: PerTileCycleParser<F>,
    applyEamssFilter: bool,
}

impl<F: CycleParserFactory> Deref for BclParser<F> {
    type Target = PerTileCycleParser<F>;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}
impl<F: CycleParserFactory> DerefMut for BclParser<F> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

impl BclParser {
    pub const MASKING_QUALITY: u8 = 2;

    pub fn new(
        directory: Option<&Path>,
        lane: i32,
        tilesToCycleFiles: CycleIlluminaFileMap,
        outputMapping: Option<Arc<OutputMapping>>,
        bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
    ) -> Outcome<Self> {
        let mut parser = Self::with_filter(
            directory,
            lane,
            tilesToCycleFiles,
            outputMapping,
            true,
            bclQualityEvaluationStrategy,
            None,
        )?;
        // The five-argument Java constructor initializes a second time.
        parser.initialize()?;
        Ok(parser)
    }

    pub fn with_filter(
        directory: Option<&Path>,
        lane: i32,
        tilesToCycleFiles: CycleIlluminaFileMap,
        outputMapping: Option<Arc<OutputMapping>>,
        applyEamssFilter: bool,
        bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
        wanted: Option<Wanted>,
    ) -> Outcome<Self> {
        let factory = BclFactory {
            outputMapping: outputMapping.clone(),
            bclQualityEvaluationStrategy,
            wanted,
        };
        let base = PerTileCycleParser::new(
            directory,
            lane,
            tilesToCycleFiles,
            outputMapping,
            "picard.illumina.parser.BclParser",
            factory,
        )?;
        Self::from_base(base, applyEamssFilter)
    }

    pub fn runEamssForReadInPlace(bases: &[u8], qualities: &mut [u8]) -> Outcome {
        if qualities.len() < bases.len() {
            return Err(exceptions::bounds((bases.len() - 1) as i32, qualities.len()).into());
        }
        let mut eamssTally = 0i32;
        let mut maxTally = i32::MIN;
        let mut indexOfMax = 0usize;
        for i in (0..bases.len()).rev() {
            // Java masks the signed quality byte with 0xff first.
            match qualities[i] {
                q if q >= EAMSS_M2_GE_THRESHOLD => eamssTally -= 2,
                q if q < EAMSS_S1_LT_THRESHOLD => eamssTally += 1,
                _ => {}
            }
            if eamssTally >= maxTally {
                indexOfMax = i;
                maxTally = eamssTally;
            }
        }
        if maxTally >= 1 {
            let mut numGs = 0;
            let mut exceptions = 0;
            let mut i = indexOfMax as i32;
            while i >= 0 {
                if bases[i as usize] == b'G' {
                    numGs += 1;
                    i -= 1;
                } else if let Some(skip) = Self::skipBy(i, numGs, exceptions, bases) {
                    exceptions += skip;
                    numGs += skip;
                    // Count the G itself on the next pass.
                    i -= skip;
                } else {
                    break;
                }
            }
            if numGs >= 10 {
                indexOfMax = indexOfMax + 1 - numGs as usize;
            }
            qualities[indexOfMax..].fill(Self::MASKING_QUALITY);
        }
        Ok(())
    }

    #[doc(hidden)]
    pub fn skipBy(index: i32, numGs: i32, prevExceptions: i32, bases: &[u8]) -> Option<i32> {
        for backup in 1..=index {
            let exceptionLimit = ((numGs + backup) / 10).max(1);
            if prevExceptions + backup > exceptionLimit {
                break;
            }
            if bases[(index - backup) as usize] == b'G' {
                return Some(backup);
            }
        }
        None
    }
}

impl<F: CycleParserFactory> BclParser<F>
where
    F::Parser: CycleFilesParser<Data = BclData>,
{
    pub(super) fn from_base(
        mut base: PerTileCycleParser<F>,
        applyEamssFilter: bool,
    ) -> Outcome<Self> {
        base.initialize()?;
        Ok(Self {
            base,
            applyEamssFilter,
        })
    }

    pub fn supportedTypes(&self) -> &'static [IlluminaDataType] {
        SUPPORTED_TYPES
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Outcome<BclData> {
        let mut data = self.base.next()?;
        if self.applyEamssFilter {
            for read in &mut data.reads {
                // The filter only changes qualities, so a read without them is done.
                if let Some(mut qualities) = read.take_qualities() {
                    let bases = read.get_bases().unwrap_or_default();
                    BclParser::runEamssForReadInPlace(bases, &mut qualities)?;
                    read.set_qualities(Some(qualities));
                }
            }
        }
        Ok(data)
    }
}

pub struct BclFactory {
    outputMapping: Option<Arc<OutputMapping>>,
    pub bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
    wanted: Option<Wanted>,
}

impl CycleParserFactory for BclFactory {
    type Parser = BclDataCycleFileParser;

    fn makeCycleFileParser(
        &mut self,
        _: i32,
        files: Vec<Option<FileRef>>,
    ) -> Outcome<Option<Self::Parser>> {
        let mut parser = BclDataCycleFileParser::new(
            Some(&paths(files)),
            self.outputMapping.as_deref(),
            self.bclQualityEvaluationStrategy.clone(),
        )?;
        if let Some(wanted) = &self.wanted {
            parser.reader.setWanted(wanted.clone());
        }
        Ok(Some(parser))
    }

    fn initialize(parser: &mut PerTileCycleParser<Self>) -> Outcome {
        parser.seekToTile(parser.currentTile)
    }
}

pub struct BclDataCycleFileParser {
    reader: BclReader,
}

impl BclDataCycleFileParser {
    pub fn new(
        files: FileList<'_>,
        mapping: Option<&OutputMapping>,
        strategy: Option<Arc<BclQualityEvaluationStrategy>>,
    ) -> Outcome<Self> {
        let mapping=mapping.ok_or_else(||null(
            r#"Cannot invoke "picard.illumina.parser.OutputMapping.getOutputReadLengths()" because "<parameter1>.outputMapping" is null"#))?;
        let reader = BclReader::new(
            files,
            Some(mapping.get_output_read_lengths()),
            strategy,
            false,
        )?;
        Ok(Self { reader })
    }
}

impl CycleFilesParser for BclDataCycleFileParser {
    type Data = BclData;
    fn close(&mut self) -> Outcome {
        self.reader.close();
        Ok(())
    }
    fn next(&mut self) -> Outcome<BclData> {
        if !self.hasNext()? {
            return Err(exhausted());
        }
        self.reader.next()
    }
    fn hasNext(&mut self) -> Outcome<bool> {
        match self.reader.hasNext() {
            Err(e) if e.class() == "java.lang.NullPointerException" => Ok(false),
            result => result,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn eamss(bases: &[u8], qualities: &[u8]) -> Vec<u8> {
        let mut qualities = qualities.to_vec();
        BclParser::runEamssForReadInPlace(bases, &mut qualities).unwrap();
        qualities
    }

    #[test]
    fn earliest_tie_and_longer_quality_tail_are_masked() {
        assert_eq!(
            eamss(b"ACTGGGGTA", &[32, 32, 16, 15, 8, 10, 32, 2, 2, 255]),
            [32, 32, 2, 2, 2, 2, 2, 2, 2, 2]
        );
        assert_eq!(eamss(b"ACGT", &[255, 128, 20, 14]), [255, 128, 2, 2]);
        assert!(eamss(b"", &[]).is_empty());
    }

    #[test]
    fn skip_limit_counts_non_g_bases_only_when_a_g_precedes_them() {
        assert_eq!(BclParser::skipBy(2, 18, 0, b"GAT"), Some(2));
        assert_eq!(BclParser::skipBy(2, 17, 0, b"GAT"), None);
        assert_eq!(BclParser::skipBy(2, 18, 1, b"GAT"), None);
        assert_eq!(BclParser::skipBy(2, 19, 0, b"CAT"), None);
    }

    #[test]
    fn ten_base_g_run_extends_the_mask() {
        let masked = eamss(
            b"CTACAGAGGGGGGGGCAT",
            &[
                30, 22, 26, 27, 28, 30, 7, 34, 20, 19, 38, 15, 32, 32, 10, 4, 2, 5,
            ],
        );
        assert_eq!(&masked[..5], &[30, 22, 26, 27, 28]);
        assert!(masked[5..].iter().all(|&q| q == 2));
    }

    #[test]
    fn a_short_quality_array_is_out_of_bounds() {
        let mut short = [7, 11];
        let err = BclParser::runEamssForReadInPlace(b"ACGT", &mut short).unwrap_err();
        assert_eq!(err.as_exception(), exceptions::bounds(3, 2));
        assert_eq!(short, [7, 11]);
    }
}
