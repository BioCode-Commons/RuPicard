//! Port of picard/illumina/parser/FilterParser.java.
#![allow(non_snake_case)]

use super::{
    cycle_illumina_file_map::FileMapRef,
    illumina_data::{IlluminaData, PfData},
    illumina_data_type::IlluminaDataType,
    illumina_parser::IlluminaParser,
    per_tile_parser::{JResult, PerTileParser, TileIterator, null, unsupported},
    readers::filter_file_reader::FilterFileReader,
};
use std::{
    ops::{Deref, DerefMut},
    path::Path,
};

pub struct FilterParser(PerTileParser<FilterIterator>);
pub struct FilterIterator(Option<FilterFileReader>);
pub struct FilterRecord(bool);

impl FilterParser {
    pub fn new(tilesToFiles: Option<FileMapRef>) -> JResult<Self> {
        PerTileParser::new(tilesToFiles, Self::makeTileIterator).map(Self)
    }

    pub fn starting_at(tilesToFiles: Option<FileMapRef>, startingTile: i32) -> JResult<Self> {
        PerTileParser::starting_at(tilesToFiles, startingTile, Self::makeTileIterator).map(Self)
    }

    pub fn makeTileIterator(file: Option<&Path>) -> JResult<FilterIterator> {
        Ok(FilterIterator(Some(FilterFileReader::try_new(file)?)))
    }
}

impl TileIterator for FilterIterator {
    type Data = FilterRecord;
    fn close(&mut self) {
        self.0 = None;
    }
    fn hasNext(&mut self) -> JResult<bool> {
        let reader=self.0.as_ref().ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.readers.FilterFileReader.hasNext()" because "this.reader" is null"#))?;
        Ok(reader.has_next())
    }
    fn next(&mut self) -> JResult<Self::Data> {
        let reader=self.0.as_mut().ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.readers.FilterFileReader.next()" because "this.reader" is null"#))?;
        reader.next().map(FilterRecord)
    }
    fn remove(&self) -> JResult<()> {
        Err(unsupported())
    }
}

impl IlluminaData for FilterRecord {}
impl PfData for FilterRecord {
    fn is_pf(&self) -> bool {
        self.0
    }
}

impl Deref for FilterParser {
    type Target = PerTileParser<FilterIterator>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for FilterParser {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
impl IlluminaParser for FilterParser {
    type Data = FilterRecord;
    fn seekToTile(&mut self, tile: i32) -> JResult<()> {
        self.0.seekToTile(tile)
    }
    fn next(&mut self) -> JResult<Self::Data> {
        self.0.next()
    }
    fn hasNext(&mut self) -> JResult<bool> {
        self.0.hasNext()
    }
    fn getTileOfNextCluster(&mut self) -> JResult<i32> {
        self.0.getTileOfNextCluster()
    }
    fn verifyData(&self, tiles: Option<&[Option<i32>]>, cycles: Option<&[i32]>) -> JResult<()> {
        self.0.verifyData(tiles, cycles)
    }
    fn supportedTypes(&self) -> &'static [IlluminaDataType] {
        &[IlluminaDataType::PF]
    }
    fn close(&mut self) {
        self.0.close();
    }
}
