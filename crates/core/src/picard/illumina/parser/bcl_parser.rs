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
    per_tile_parser::null,
    read_data::SharedBytes,
    readers::{
        bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy,
        bcl_reader::{BclReader, FileList},
    },
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

const EAMSS_M2_GE_THRESHOLD: u8 = 30;
const EAMSS_S1_LT_THRESHOLD: u8 = 15;
const SUPPORTED_TYPES: &[IlluminaDataType] =
    &[IlluminaDataType::BaseCalls, IlluminaDataType::QualityScores];

pub(super) fn exhausted() -> JavaException {
    JavaException {
        class: "java.util.NoSuchElementException",
        message: None,
    }
}

pub(super) fn paths(files: Vec<Option<FileRef>>) -> Vec<Option<PathBuf>> {
    files
        .into_iter()
        .map(|p| p.map(Arc::unwrap_or_clone))
        .collect()
}

fn bounds(index: i32, len: usize) -> JavaException {
    JavaException {
        class: "java.lang.ArrayIndexOutOfBoundsException",
        message: Some(format!("Index {index} out of bounds for length {len}").into()),
    }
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
        tilesToCycleFiles: Option<Rc<RefCell<CycleIlluminaFileMap>>>,
        outputMapping: Option<Rc<OutputMapping>>,
        bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
    ) -> JResult<Self> {
        let mut parser = Self::with_filter(
            directory,
            lane,
            tilesToCycleFiles,
            outputMapping,
            true,
            bclQualityEvaluationStrategy,
        )?;
        // The five-argument Java constructor initializes a second time.
        parser.initialize()?;
        Ok(parser)
    }

    pub fn with_filter(
        directory: Option<&Path>,
        lane: i32,
        tilesToCycleFiles: Option<Rc<RefCell<CycleIlluminaFileMap>>>,
        outputMapping: Option<Rc<OutputMapping>>,
        applyEamssFilter: bool,
        bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
    ) -> JResult<Self> {
        let factory = BclFactory {
            outputMapping: outputMapping.clone(),
            bclQualityEvaluationStrategy,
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

    pub fn runEamssForReadInPlace(
        bases: Option<&SharedBytes>,
        qualities: Option<&SharedBytes>,
    ) -> JResult<()> {
        let bases = bases
            .ok_or_else(|| null(r#"Cannot read the array length because "bases" is null"#))?
            .borrow();
        if bases.is_empty() {
            return Ok(());
        }
        let qualities = qualities.ok_or_else(|| {
            null(r#"Cannot load from byte/boolean array because "qualities" is null"#)
        })?;
        let mut eamssTally = 0i32;
        let mut maxTally = i32::MIN;
        let mut indexOfMax = 0usize;
        {
            let values = qualities.borrow();
            if values.len() < bases.len() {
                return Err(bounds((bases.len() - 1) as i32, values.len()));
            }
            for i in (0..bases.len()).rev() {
                // Java masks the signed quality byte with 0xff first.
                match values[i] {
                    q if q >= EAMSS_M2_GE_THRESHOLD => eamssTally = eamssTally.wrapping_sub(2),
                    q if q < EAMSS_S1_LT_THRESHOLD => eamssTally = eamssTally.wrapping_add(1),
                    _ => {}
                }
                if eamssTally >= maxTally {
                    indexOfMax = i;
                    maxTally = eamssTally;
                }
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
                } else if let Some(skip) = Self::skipBy(i, numGs, exceptions, Some(&bases))? {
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
            // A caller can pass the same array for both parameters. All
            // reads finish before the first write, including a longer tail.
            drop(bases);
            qualities.borrow_mut()[indexOfMax..].fill(Self::MASKING_QUALITY);
        }
        Ok(())
    }

    #[doc(hidden)]
    pub fn skipBy(
        index: i32,
        numGs: i32,
        prevExceptions: i32,
        bases: Option<&[u8]>,
    ) -> JResult<Option<i32>> {
        for backup in 1..=index {
            let exceptionLimit = (numGs.wrapping_add(backup) / 10).max(1);
            if prevExceptions.wrapping_add(backup) > exceptionLimit {
                break;
            }
            let bases = bases.ok_or_else(|| {
                null(r#"Cannot load from byte/boolean array because "bases" is null"#)
            })?;
            let j = index - backup;
            if *bases
                .get(j as usize)
                .ok_or_else(|| bounds(j, bases.len()))?
                == b'G'
            {
                return Ok(Some(backup));
            }
        }
        Ok(None)
    }
}

impl<F: CycleParserFactory> BclParser<F>
where
    F::Parser: CycleFilesParser<Data = BclData>,
{
    pub(super) fn from_base(
        mut base: PerTileCycleParser<F>,
        applyEamssFilter: bool,
    ) -> JResult<Self> {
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
    pub fn next(&mut self) -> JResult<BclData> {
        let data = self.base.next()?;
        if self.applyEamssFilter {
            let bases = data.bases.borrow();
            let qualities = data.qualities.borrow();
            for (i, row) in bases.iter().enumerate() {
                let quality = qualities
                    .get(i)
                    .ok_or_else(|| bounds(i as i32, qualities.len()))?;
                BclParser::runEamssForReadInPlace(row.as_ref(), quality.as_ref())?;
            }
        }
        Ok(data)
    }
}

pub struct BclFactory {
    outputMapping: Option<Rc<OutputMapping>>,
    pub bclQualityEvaluationStrategy: Option<Arc<BclQualityEvaluationStrategy>>,
}

impl CycleParserFactory for BclFactory {
    type Parser = BclDataCycleFileParser;

    fn makeCycleFileParser(
        &mut self,
        _: i32,
        files: Vec<Option<FileRef>>,
    ) -> JResult<Option<Self::Parser>> {
        BclDataCycleFileParser::new(
            Some(&paths(files)),
            self.outputMapping.as_deref(),
            self.bclQualityEvaluationStrategy.clone(),
        )
        .map(Some)
    }

    fn initialize(parser: &mut PerTileCycleParser<Self>) -> JResult<()> {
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
    ) -> JResult<Self> {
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
    fn close(&mut self) -> JResult<()> {
        self.reader.close();
        Ok(())
    }
    fn next(&mut self) -> JResult<BclData> {
        if !self.hasNext()? {
            return Err(exhausted());
        }
        self.reader.next()
    }
    fn hasNext(&mut self) -> JResult<bool> {
        match self.reader.hasNext() {
            Err(e) if e.class == "java.lang.NullPointerException" => Ok(false),
            result => result,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn bytes(data: &[u8]) -> SharedBytes {
        Rc::new(RefCell::new(data.to_vec()))
    }

    #[test]
    fn earliest_tie_and_longer_quality_tail_are_masked() {
        let bases = bytes(b"ACTGGGGTA");
        let qualities = bytes(&[32, 32, 16, 15, 8, 10, 32, 2, 2, 255]);
        BclParser::runEamssForReadInPlace(Some(&bases), Some(&qualities)).unwrap();
        assert_eq!(
            qualities.borrow().as_slice(),
            &[32, 32, 2, 2, 2, 2, 2, 2, 2, 2]
        );
        assert_eq!(bases.borrow().as_slice(), b"ACTGGGGTA");
    }

    #[test]
    fn skip_limit_counts_non_g_bases_only_when_a_g_precedes_them() {
        assert_eq!(BclParser::skipBy(2, 18, 0, Some(b"GAT")).unwrap(), Some(2));
        assert_eq!(BclParser::skipBy(2, 17, 0, Some(b"GAT")).unwrap(), None);
        assert_eq!(BclParser::skipBy(2, 18, 1, Some(b"GAT")).unwrap(), None);
        assert_eq!(BclParser::skipBy(2, 19, 0, Some(b"CAT")).unwrap(), None);
        assert_eq!(BclParser::skipBy(1, i32::MAX, 1, None).unwrap(), None);
        assert_eq!(
            BclParser::skipBy(1, 1, i32::MAX, Some(b"G")).unwrap(),
            Some(1)
        );
    }

    #[test]
    fn ten_base_g_run_extends_the_mask() {
        let bases = bytes(b"CTACAGAGGGGGGGGCAT");
        let qualities = bytes(&[
            30, 22, 26, 27, 28, 30, 7, 34, 20, 19, 38, 15, 32, 32, 10, 4, 2, 5,
        ]);
        BclParser::runEamssForReadInPlace(Some(&bases), Some(&qualities)).unwrap();
        assert_eq!(&qualities.borrow()[..5], &[30, 22, 26, 27, 28]);
        assert!(qualities.borrow()[5..].iter().all(|&q| q == 2));
    }

    #[test]
    fn unsigned_quality_alias_and_short_quality_array() {
        let shared = bytes(&[255, 128, 20, 14]);
        BclParser::runEamssForReadInPlace(Some(&shared), Some(&shared)).unwrap();
        assert_eq!(shared.borrow().as_slice(), &[255, 128, 2, 2]);
        let short = bytes(&[7, 11]);
        let err = BclParser::runEamssForReadInPlace(Some(&shared), Some(&short)).unwrap_err();
        assert_eq!(err, bounds(3, 2));
        assert_eq!(short.borrow().as_slice(), &[7, 11]);
        BclParser::runEamssForReadInPlace(Some(&bytes(b"")), None).unwrap();
    }
}
