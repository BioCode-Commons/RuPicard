//! Port of `picard/illumina/parser/IlluminaDataProviderFactory.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    barcode_parser::BarcodeParser,
    base_illumina_data_provider::Provider,
    bcl_parser::BclParser,
    filter_parser::FilterParser,
    illumina_data_provider::{IlluminaDataProvider, ParserBinding, ProviderParser, TypedParser},
    illumina_data_type::IlluminaDataType as Data,
    illumina_file_map::integer,
    illumina_file_util::{IlluminaFileUtil, SupportedIlluminaFormat as Format, Utility},
    multi_tile_bcl_parser::MultiTileBclParser,
    multi_tile_filter_parser::MultiTileFilterParser,
    multi_tile_locs_parser::MultiTileLocsParser,
    new_illumina_data_provider::{LocationCache, NewIlluminaDataProvider},
    output_mapping::OutputMapping,
    pos_parser::PosParser,
    read_structure::ReadStructure,
    read_type::ReadType,
    readers::{
        bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
        bcl_reader::Wanted,
    },
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, Outcome, null, picard_error},
    lifecycle,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::samtools::util::Log;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cmp::Ordering,
    collections::BTreeSet,
    path::{Path, PathBuf},
    sync::{Arc, Mutex},
};

pub type FormatMap = Vec<(Format, Vec<Data>)>;
type Requested<'a> = Option<&'a [Option<Data>]>;

fn null_collection() -> JavaException {
    null(r#"Cannot invoke "java.util.Collection.size()" because "<parameter1>" is null"#)
}
fn tile_compare(a: &Option<i32>, b: &Option<i32>) -> Ordering {
    let s = a.unwrap_or_default().to_string();
    let t = b.unwrap_or_default().to_string();
    if s.len() != t.len() && (s.starts_with(&t) || t.starts_with(&s)) {
        t.len().cmp(&s.len())
    } else {
        s.cmp(&t)
    }
}

/// The parsers, readers and decoded calls of one `makeDataProvider`. They stay
/// on the thread that made them, while the factory is shared by all threads.
pub type BoxedProvider = Box<dyn Provider>;

pub struct IlluminaDataProviderFactory {
    basecallDirectory: PathBuf,
    barcodesDirectory: PathBuf,
    lane: i32,
    applyEamssFiltering: bool,
    pub formatToDataTypes: FormatMap,
    fileUtil: Mutex<IlluminaFileUtil>,
    pub availableTiles: Vec<Option<i32>>,
    outputMapping: Arc<OutputMapping>,
    strategy: Option<Arc<Strategy>>,
    locations: LocationCache,
    wanted: Wanted,
}
fn log() -> Log {
    lifecycle::log("IlluminaDataProviderFactory")
}
impl IlluminaDataProviderFactory {
    pub fn new(
        base: Option<&Path>,
        lane: i32,
        read: Option<&ReadStructure>,
        strategy: Option<Arc<Strategy>>,
        requested: Requested<'_>,
    ) -> Outcome<Self> {
        Self::with_barcodes(base, None, lane, read, strategy, requested)
    }
    pub fn with_barcodes(
        base: Option<&Path>,
        barcodes: Option<&Path>,
        lane: i32,
        read: Option<&ReadStructure>,
        strategy: Option<Arc<Strategy>>,
        requested: Requested<'_>,
    ) -> Outcome<Self> {
        let requested = requested.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Set.isEmpty()" because "dataTypes" is null"#)
        })?;
        let base = base.map(IOUtil::filePath);
        if requested.is_empty() {
            let name = base
                .as_ref()
                .map_or_else(|| "null".into(), |p| p.display().to_string());
            return Err(picard_error(format!(
                "No data types have been specified for basecall output {name}, lane {lane}"
            ))
            .into());
        }
        let mut util = IlluminaFileUtil::with_barcodes(base.as_deref(), barcodes, lane)?;
        let base = base.expect("file utility checked base");
        let map = Self::determineFormats(Some(requested), Some(&mut util))?;
        let missing = Self::findUnmatchedTypes(Some(requested), Some(&map))?;
        if !missing.is_empty() {
            let names = missing
                .into_iter()
                .flatten()
                .map(|d| d.name())
                .collect::<Vec<_>>()
                .join(", ");
            return Err(picard_error(format!(
                "Could not find a format with available files for the following data types: {names}"
            ))
            .into());
        }
        // Picard joins no strings with the list of the formats as the separator.
        log().debug(["The following file formats will be used by IlluminaDataProvider: "]);
        let formats = map.iter().map(|(f, _)| Some(*f)).collect::<Vec<_>>();
        let mut availableTiles = util.getActualTiles(Some(&formats))?;
        if availableTiles.is_empty() {
            return Err(picard_error(format!(
                "No available tiles were found, make sure that {} has a lane {lane}",
                absolute_path(&base).display()
            ))
            .into());
        }
        availableTiles.sort_by(tile_compare);
        for format in formats {
            util.getUtil(format)?
                .setTilesForPerRunFile(&availableTiles)?;
        }
        let outputMapping = Arc::new(OutputMapping::new(read)?);
        let mut wanted = Wanted::everything(outputMapping.num_output_reads() as usize);
        wanted.qualities = requested.contains(&Some(Data::QualityScores));
        Ok(Self {
            barcodesDirectory: barcodes
                .map(IOUtil::filePath)
                .unwrap_or_else(|| base.clone()),
            basecallDirectory: base,
            lane,
            applyEamssFiltering: true,
            formatToDataTypes: map,
            fileUtil: Mutex::new(util),
            availableTiles,
            outputMapping,
            strategy,
            locations: LocationCache::default(),
            wanted,
        })
    }
    pub fn getOutputReadStructure(&self) -> &ReadStructure {
        self.outputMapping.get_output_read_structure()
    }
    pub fn getAvailableTiles(&self) -> &[Option<i32>] {
        &self.availableTiles
    }
    pub fn setApplyEamssFiltering(&mut self, apply: bool) {
        self.applyEamssFiltering = apply;
    }

    // Equivalence: EQP-READ-VALUES
    /// Leave the reads of all other types empty, for a caller that ignores them.
    /// Their files are still read and their poor qualities still counted.
    pub fn decodeOnly(&mut self, read_type: ReadType) -> JResult<()> {
        let mut reads = self.outputMapping.get_output_descriptors().iterator();
        let mut wanted = Vec::new();
        while reads.has_next() {
            let read = reads.next_java()?;
            wanted.push(read.is_some_and(|read| read.read_type == Some(read_type)));
        }
        self.wanted.reads = wanted.into();
        Ok(())
    }

    // Equivalence: EQP-OPEN-FILES
    /// How many files the provider of one tile has open at the same time: those of
    /// all cycles, and at most one for the filter, the positions and the barcodes.
    pub fn openFiles(&self) -> JResult<usize> {
        Ok(self.outputMapping.get_output_cycles()?.len() + 3)
    }

    pub fn makeDataProvider(&self) -> Outcome<BoxedProvider> {
        self.makeDataProviderForTiles(None)
    }
    pub fn makeDataProviderForTile(&self, tile: Option<i32>) -> Outcome<BoxedProvider> {
        self.makeDataProviderForTiles(Some(&[tile]))
    }
    pub fn makeDataProviderForTiles(
        &self,
        tiles: Option<&[Option<i32>]>,
    ) -> Outcome<BoxedProvider> {
        if tiles.is_some_and(<[_]>::is_empty) {
            return Err(picard_error(
                "Zero length tile list supplied to makeDataProvider, you must specify at least 1 tile OR pass NULL to use all available tiles",
            )
            .into());
        }
        let tiles = Some(tiles.unwrap_or(&self.availableTiles));
        if IlluminaFileUtil::hasCbcls(Some(&self.basecallDirectory), self.lane)? {
            return Ok(Box::new(NewIlluminaDataProvider::new(
                Some(&self.outputMapping),
                Some(&self.basecallDirectory),
                Some(&self.barcodesDirectory),
                self.lane,
                tiles,
                &self.locations,
            )?));
        }
        let mut bindings = Vec::new();
        for (format, types) in &self.formatToDataTypes {
            bindings.push(ParserBinding {
                parser: self.makeParser(*format, tiles)?,
                data_types: types.clone(),
            });
        }
        // The same for the list of the parsers.
        log().debug(["The following parsers will be used by IlluminaDataProvider: "]);
        Ok(Box::new(IlluminaDataProvider::new(
            &self.outputMapping,
            bindings,
            &self.basecallDirectory,
            self.lane,
        )?))
    }

    pub fn findUnmatchedTypes(
        requested: Requested<'_>,
        matched: Option<&FormatMap>,
    ) -> JResult<Vec<Option<Data>>> {
        let mut types = Vec::new();
        for &value in requested.ok_or_else(null_collection)? {
            if !types.contains(&value) {
                types.push(value);
            }
        }
        for (_, values) in matched.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Map.values()" because "formatToMatchedTypes" is null"#)
        })? {
            types.retain(|d| d.is_none_or(|key| !values.contains(&key)));
        }
        Ok(types)
    }

    pub fn determineFormats(
        requested: Requested<'_>,
        mut util: Option<&mut IlluminaFileUtil>,
    ) -> Outcome<FormatMap> {
        let mut support = BTreeSet::new();
        for &t in requested.ok_or_else(null_collection)? {
            let data=t.ok_or_else(||if support.is_empty(){
                null(r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "<parameter1>" is null"#)
            }else{
                exceptions::without_message("java.lang.NullPointerException")
            })?;
            support.insert(data);
        }
        let mut map = FormatMap::new();
        for t in support {
            if let Some(format) = Self::findPreferredAvailableFormat(Some(t), util.as_deref_mut())?
            {
                if let Some((_, types)) = map.iter_mut().find(|(f, _)| *f == format) {
                    types.push(t);
                } else {
                    map.push((format, vec![t]));
                }
            }
        }
        map.sort_by_key(|(format, _)| *format as usize);
        Ok(map)
    }
    pub fn findPreferredAvailableFormat(
        data: Option<Data>,
        util: Option<&mut IlluminaFileUtil>,
    ) -> Outcome<Option<Format>> {
        Self::findPreferredFormatChecked(data, util, true)
    }
    pub fn findPreferredFormat(
        data: Option<Data>,
        util: Option<&mut IlluminaFileUtil>,
    ) -> Outcome<Option<Format>> {
        Self::findPreferredFormatChecked(data, util, false)
    }
    pub fn findPreferredFormatChecked(
        data: Option<Data>,
        mut util: Option<&mut IlluminaFileUtil>,
        check: bool,
    ) -> Outcome<Option<Format>> {
        use Format::*;
        let formats: &[Format] = match data.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.size()" because "preferredFormats" is null"#)
        })? {
            Data::BaseCalls | Data::QualityScores => &[MultiTileBcl, Bcl, Cbcl],
            Data::PF => &[MultiTileFilter, Filter],
            Data::Position => &[MultiTileLocs, Locs, Clocs, Pos],
            Data::Barcodes => &[Barcode],
        };
        for &f in formats {
            if !check {
                return Ok(Some(f));
            }
            let util=util.as_deref_mut().ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.IlluminaFileUtil.getUtil(picard.illumina.parser.IlluminaFileUtil$SupportedIlluminaFormat)" because "fileUtil" is null"#))?;
            if util.getUtil(Some(f))?.filesAvailable()? {
                return Ok(Some(f));
            }
        }
        Ok(None)
    }

    pub fn makeParser(
        &self,
        format: Format,
        requested: Option<&[Option<i32>]>,
    ) -> Outcome<Box<dyn ProviderParser>> {
        let boxed = requested.map(|ts| ts.iter().map(|t| t.map(integer)).collect::<Vec<_>>());
        let tiles = boxed.as_deref();
        let cycles = self.outputMapping.get_output_cycles()?;
        // Hold the lock only to look up the files, not while they are opened.
        let mut fileUtil = self.fileUtil.lock().unwrap_or_else(|e| e.into_inner());
        Ok(match fileUtil.getUtil(Some(format))? {
            Utility::Bcl(util) => {
                let files = util.getFilesForTilesAndCycles(tiles, Some(&cycles))?;
                drop(fileUtil);
                files.assertValid(tiles, Some(&cycles))?;
                Box::new(BclParser::with_filter(
                    Some(&self.basecallDirectory),
                    self.lane,
                    files,
                    Some(self.outputMapping.clone()),
                    self.applyEamssFiltering,
                    self.strategy.clone(),
                    Some(self.wanted.clone()),
                )?)
            }
            Utility::MultiTileBcl(util) => {
                let files = util.getFiles(tiles, Some(&cycles))?;
                let index = util.tileIndex.clone();
                drop(fileUtil);
                files.assertValid(tiles, Some(&cycles))?;
                Box::new(MultiTileBclParser::new(
                    Some(&self.basecallDirectory),
                    self.lane,
                    files,
                    Some(self.outputMapping.clone()),
                    self.applyEamssFiltering,
                    self.strategy.clone(),
                    index,
                    Some(self.wanted.clone()),
                )?)
            }
            Utility::MultiTileFilter(util) => {
                let (index, file) = (util.tileIndex.clone(), util.dataFile.clone());
                drop(fileUtil);
                let parser = MultiTileFilterParser::new(index, requested, file.as_deref())?;
                Box::new(TypedParser::new(
                    "picard.illumina.parser.MultiTileFilterParser",
                    parser,
                ))
            }
            Utility::MultiTileLocs(util) => {
                let (index, file) = (util.tileIndex.clone(), util.dataFile.clone());
                drop(fileUtil);
                let parser =
                    MultiTileLocsParser::new(index, requested, file.as_deref(), self.lane)?;
                Box::new(TypedParser::new(
                    "picard.illumina.parser.MultiTileLocsParser",
                    parser,
                ))
            }
            Utility::Locs(util) => {
                let files = util.getFilesForTiles(tiles)?;
                drop(fileUtil);
                Box::new(TypedParser::new(
                    "picard.illumina.parser.PosParser",
                    PosParser::new(files, Some(format))?,
                ))
            }
            Utility::PerTile(util) => {
                let files = util.getFilesForTiles(tiles)?;
                drop(fileUtil);
                match format {
                    Format::Barcode => Box::new(TypedParser::new(
                        "picard.illumina.parser.BarcodeParser",
                        BarcodeParser::new(files)?,
                    )),
                    Format::Filter => Box::new(TypedParser::new(
                        "picard.illumina.parser.FilterParser",
                        FilterParser::new(files)?,
                    )),
                    _ => Box::new(TypedParser::new(
                        "picard.illumina.parser.PosParser",
                        PosParser::new(files, Some(format))?,
                    )),
                }
            }
            Utility::Cbcl(_) => {
                return Err(picard_error(
                    "Unrecognized data type(Cbcl) found by IlluminaDataProviderFactory!",
                )
                .into());
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn preferences_can_be_queried_without_an_input_directory() {
        let formats = [
            Format::MultiTileLocs,
            Format::MultiTileBcl,
            Format::MultiTileBcl,
            Format::MultiTileFilter,
            Format::Barcode,
        ];
        for (dt, format) in Data::VALUES.into_iter().zip(formats) {
            assert_eq!(
                IlluminaDataProviderFactory::findPreferredFormat(Some(dt), None).unwrap(),
                Some(format)
            );
        }
    }
    #[test]
    fn longer_prefix_precedes_the_shorter_tile_in_name_order() {
        let mut fields = [1, 2, 11, 19, 111].map(Some);
        fields.sort_by(tile_compare);
        assert_eq!(fields, [111, 11, 19, 1, 2].map(Some));
    }
    #[test]
    fn null_insertion_depends_on_the_previous_tree_contents() {
        for (requested, has_message) in [
            ([None, Some(Data::PF)], true),
            ([Some(Data::PF), None], false),
        ] {
            let e =
                IlluminaDataProviderFactory::determineFormats(Some(&requested), None).unwrap_err();
            assert_eq!(e.class(), "java.lang.NullPointerException");
            assert_eq!(e.getMessage().is_some(), has_message);
        }
    }
    #[test]
    fn unmatched_types_use_set_subtraction() {
        let types = [Data::PF, Data::BaseCalls, Data::PF, Data::Position].map(Some);
        let map = vec![
            (Format::Filter, vec![Data::PF]),
            (Format::Bcl, vec![Data::QualityScores, Data::BaseCalls]),
        ];
        assert_eq!(
            IlluminaDataProviderFactory::findUnmatchedTypes(Some(&types), Some(&map)).unwrap(),
            [Some(Data::Position)]
        );
    }
}
