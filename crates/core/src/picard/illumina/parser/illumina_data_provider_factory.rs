//! Port of `picard/illumina/parser/IlluminaDataProviderFactory.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    barcode_parser::BarcodeParser,
    bcl_parser::BclParser,
    cluster_data::ClusterData,
    filter_parser::FilterParser,
    illumina_data_provider::{IlluminaDataProvider, ParserBinding, ParserRef, TypedParser},
    illumina_data_type::IlluminaDataType as Data,
    illumina_file_map::integer,
    illumina_file_util::{IlluminaFileUtil, SupportedIlluminaFormat as Format, Utility},
    multi_tile_bcl_parser::MultiTileBclParser,
    multi_tile_filter_parser::MultiTileFilterParser,
    multi_tile_locs_parser::MultiTileLocsParser,
    new_illumina_data_provider::NewIlluminaDataProvider,
    output_mapping::OutputMapping,
    per_tile_parser::null,
    pos_parser::PosParser,
    read_structure::ReadStructure,
    readers::{
        bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
        cbcl_reader::CbclFailure,
        m_map_backed_iterator_factory::{absolute_path, file_path},
    },
    tile_index::TileIndex,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::{OnceCell, RefCell},
    cmp::Ordering,
    collections::BTreeSet,
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

pub type FormatMap = Vec<(Format, Vec<Data>)>;
type Requested<'a> = Option<&'a [Option<Data>]>;

fn picard(message: impl Into<String>) -> JavaException {
    JavaException {
        class: "picard.PicardException",
        message: Some(message.into().into()),
    }
}
fn shared<T>(value: T) -> Rc<RefCell<T>> {
    Rc::new(RefCell::new(value))
}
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

pub enum Provider<'a> {
    Standard(IlluminaDataProvider<'a>),
    Cbcl(NewIlluminaDataProvider),
}
impl Provider<'_> {
    pub fn is_cbcl(&self) -> bool {
        matches!(self, Self::Cbcl(_))
    }
    pub fn hasNext(&mut self) -> Result<bool, CbclFailure> {
        match self {
            Self::Standard(p) => Ok(p.hasNext()?),
            Self::Cbcl(p) => p.hasNext(),
        }
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Result<Option<ClusterData>, CbclFailure> {
        match self {
            Self::Standard(p) => Ok(Some(p.next()?)),
            Self::Cbcl(p) => p.next(),
        }
    }
    pub fn seekToTile(&mut self, tile: Option<i32>) -> JResult<()> {
        match self {
            Self::Standard(p) => p.seekToTile(tile),
            Self::Cbcl(p) => {
                p.seekToTile(tile);
                Ok(())
            }
        }
    }
    pub fn close(&mut self) -> JResult<()> {
        match self {
            Self::Standard(p) => p.close(),
            Self::Cbcl(p) => p.close(),
        }
    }
}

pub struct IlluminaDataProviderFactory {
    basecallDirectory: PathBuf,
    barcodesDirectory: PathBuf,
    lane: i32,
    applyEamssFiltering: bool,
    pub formatToDataTypes: FormatMap,
    fileUtil: RefCell<IlluminaFileUtil>,
    pub availableTiles: Vec<Option<i32>>,
    outputMapping: Rc<OutputMapping>,
    strategy: Option<Arc<Strategy>>,
    // Multi-tile parsers borrow the same index for their full lifetime.
    // Retain the original index without holding a mutable cache borrow.
    filterIndex: OnceCell<Option<TileIndex>>,
    locsIndex: OnceCell<Option<TileIndex>>,
    bclIndex: OnceCell<Option<Rc<TileIndex>>>,
}
impl IlluminaDataProviderFactory {
    pub fn new(
        base: Option<&Path>,
        lane: i32,
        read: Option<&ReadStructure>,
        strategy: Option<Arc<Strategy>>,
        requested: Requested<'_>,
    ) -> JResult<Self> {
        Self::with_barcodes(base, None, lane, read, strategy, requested)
    }
    pub fn with_barcodes(
        base: Option<&Path>,
        barcodes: Option<&Path>,
        lane: i32,
        read: Option<&ReadStructure>,
        strategy: Option<Arc<Strategy>>,
        requested: Requested<'_>,
    ) -> JResult<Self> {
        let requested = requested.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Set.isEmpty()" because "dataTypes" is null"#)
        })?;
        let base = base.map(file_path);
        if requested.is_empty() {
            let name = base
                .as_ref()
                .map_or_else(|| "null".into(), |p| p.display().to_string());
            return Err(picard(format!(
                "No data types have been specified for basecall output {name}, lane {lane}"
            )));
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
            return Err(picard(format!(
                "Could not find a format with available files for the following data types: {names}"
            )));
        }
        let formats = map.iter().map(|(f, _)| Some(*f)).collect::<Vec<_>>();
        let tiles = util.getActualTiles(Some(&formats))?;
        if tiles.borrow().is_empty() {
            return Err(picard(format!(
                "No available tiles were found, make sure that {} has a lane {lane}",
                absolute_path(&base).display()
            )));
        }
        tiles.borrow_mut().sort_by(tile_compare);
        for format in formats {
            util.getUtil(format)?
                .borrow_mut()
                .setTilesForPerRunFile(Some(tiles.clone()))?;
        }
        let availableTiles = tiles.borrow().clone();
        let outputMapping = Rc::new(OutputMapping::new(read)?);
        Ok(Self {
            barcodesDirectory: barcodes.map(file_path).unwrap_or_else(|| base.clone()),
            basecallDirectory: base,
            lane,
            applyEamssFiltering: true,
            formatToDataTypes: map,
            fileUtil: RefCell::new(util),
            availableTiles,
            outputMapping,
            strategy,
            filterIndex: OnceCell::new(),
            locsIndex: OnceCell::new(),
            bclIndex: OnceCell::new(),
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

    pub fn makeDataProvider(&self) -> Result<Provider<'_>, CbclFailure> {
        self.makeDataProviderForTiles(None)
    }
    pub fn makeDataProviderForTile<'a>(
        &'a self,
        tile: &'a Option<i32>,
    ) -> Result<Provider<'a>, CbclFailure> {
        self.makeDataProviderForTiles(Some(std::slice::from_ref(tile)))
    }
    pub fn makeDataProviderForTiles<'a>(
        &'a self,
        tiles: Option<&'a [Option<i32>]>,
    ) -> Result<Provider<'a>, CbclFailure> {
        if tiles.is_some_and(<[_]>::is_empty) {
            return Err(picard("Zero length tile list supplied to makeDataProvider, you must specify at least 1 tile OR pass NULL to use all available tiles").into());
        }
        let tiles = Some(tiles.unwrap_or(&self.availableTiles));
        if IlluminaFileUtil::hasCbcls(Some(&self.basecallDirectory), self.lane)? {
            return NewIlluminaDataProvider::new(
                Some(&self.outputMapping),
                Some(&self.basecallDirectory),
                Some(&self.barcodesDirectory),
                self.lane,
                tiles,
            )
            .map(Provider::Cbcl);
        }
        let mut bindings = Vec::new();
        for (format, types) in &self.formatToDataTypes {
            bindings.push(ParserBinding {
                parser: Some(self.makeParser(Some(*format), tiles)?),
                data_types: Some(types.iter().copied().map(Some).collect()),
            });
        }
        Ok(Provider::Standard(IlluminaDataProvider::new(
            Some(&self.outputMapping),
            Some(bindings),
            Some(&self.basecallDirectory),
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
    ) -> JResult<FormatMap> {
        let mut support = BTreeSet::new();
        for &t in requested.ok_or_else(null_collection)? {
            let data=t.ok_or_else(||if support.is_empty(){
                null(r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "<parameter1>" is null"#)
            }else{
                JavaException{class:"java.lang.NullPointerException",message:None}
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
    ) -> JResult<Option<Format>> {
        Self::findPreferredFormatChecked(data, util, true)
    }
    pub fn findPreferredFormat(
        data: Option<Data>,
        util: Option<&mut IlluminaFileUtil>,
    ) -> JResult<Option<Format>> {
        Self::findPreferredFormatChecked(data, util, false)
    }
    pub fn findPreferredFormatChecked(
        data: Option<Data>,
        mut util: Option<&mut IlluminaFileUtil>,
        check: bool,
    ) -> JResult<Option<Format>> {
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
            if util.getUtil(Some(f))?.borrow().filesAvailable()? {
                return Ok(Some(f));
            }
        }
        Ok(None)
    }

    pub fn makeParser<'a>(
        &'a self,
        format: Option<Format>,
        requested: Option<&'a [Option<i32>]>,
    ) -> JResult<ParserRef<'a>> {
        let format=format.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.IlluminaFileUtil$SupportedIlluminaFormat.ordinal()" because "format" is null"#))?;
        let boxed = requested.map(|ts| ts.iter().map(|t| t.map(integer)).collect::<Vec<_>>());
        let tiles = boxed.as_deref();
        let entry = self.fileUtil.borrow_mut().getUtil(Some(format))?;
        let parser: ParserRef<'a> = match &mut *entry.borrow_mut() {
            Utility::Bcl(util) => {
                let cycles = self.outputMapping.get_output_cycles()?;
                let files = util.getFilesForTilesAndCycles(tiles, Some(&cycles))?;
                files.assertValid(tiles, Some(&self.outputMapping.get_output_cycles()?))?;
                shared(BclParser::with_filter(
                    Some(&self.basecallDirectory),
                    self.lane,
                    Some(shared(files)),
                    Some(self.outputMapping.clone()),
                    self.applyEamssFiltering,
                    self.strategy.clone(),
                )?)
            }
            Utility::MultiTileBcl(util) => {
                let cycles = self.outputMapping.get_output_cycles()?;
                let files = util.getFiles(tiles, Some(&cycles))?;
                files.assertValid(tiles, Some(&self.outputMapping.get_output_cycles()?))?;
                let index = self
                    .bclIndex
                    .get_or_init(|| util.tileIndex.take().map(Rc::new));
                shared(MultiTileBclParser::new(
                    Some(&self.basecallDirectory),
                    self.lane,
                    Some(shared(files)),
                    Some(self.outputMapping.clone()),
                    self.applyEamssFiltering,
                    self.strategy.clone(),
                    index.clone(),
                )?)
            }
            Utility::MultiTileFilter(util) => {
                let index = self.filterIndex.get_or_init(|| util.tileIndex.take());
                let p = MultiTileFilterParser::new(
                    index.as_ref(),
                    requested,
                    util.dataFile.as_deref(),
                )?;
                shared(TypedParser::new(
                    "picard.illumina.parser.MultiTileFilterParser",
                    p,
                ))
            }
            Utility::MultiTileLocs(util) => {
                let index = self.locsIndex.get_or_init(|| util.tileIndex.take());
                let p = MultiTileLocsParser::new(
                    index.as_ref(),
                    requested,
                    util.dataFile.as_deref(),
                    self.lane,
                )?;
                shared(TypedParser::new(
                    "picard.illumina.parser.MultiTileLocsParser",
                    p,
                ))
            }
            Utility::Locs(util) => {
                let files = Some(shared(util.getFilesForTiles(tiles)?));
                shared(TypedParser::new(
                    "picard.illumina.parser.PosParser",
                    PosParser::new(files, Some(format))?,
                ))
            }
            Utility::PerTile(util) => {
                let files = Some(shared(util.getFilesForTiles(tiles)?));
                match format {
                    Format::Barcode => shared(TypedParser::new(
                        "picard.illumina.parser.BarcodeParser",
                        BarcodeParser::new(files)?,
                    )),
                    Format::Filter => shared(TypedParser::new(
                        "picard.illumina.parser.FilterParser",
                        FilterParser::new(files)?,
                    )),
                    _ => shared(TypedParser::new(
                        "picard.illumina.parser.PosParser",
                        PosParser::new(files, Some(format))?,
                    )),
                }
            }
            Utility::Cbcl(_) => {
                return Err(picard(
                    "Unrecognized data type(Cbcl) found by IlluminaDataProviderFactory!",
                ));
            }
        };
        Ok(parser)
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
            assert_eq!(e.class, "java.lang.NullPointerException");
            assert_eq!(e.message.is_some(), has_message);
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
