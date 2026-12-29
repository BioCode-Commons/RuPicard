//! Port of `picard/illumina/parser/MultiTileFilterParser.java` (owner: T33A).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    illumina_data::{IlluminaData, PfData},
    illumina_data_type::IlluminaDataType,
    multi_tile_parser::{MultiTileParser, MultiTileReader},
    readers::filter_file_reader::FilterFileReader,
    tile_index::TileIndex,
};
use crate::helpers::exceptions::Outcome;
use rupicard_jdk::java::lang::throwable::JResult;
use std::{path::Path, sync::Arc};

pub type MultiTileFilterParser = MultiTileParser<FilterInput>;

pub struct FilterInput(FilterFileReader);

impl MultiTileFilterParser {
    pub fn new(
        tileIndex: Option<Arc<TileIndex>>,
        requestedTiles: Option<&[Option<i32>]>,
        filterFile: Option<&Path>,
    ) -> JResult<Self> {
        Self::fromIndex(tileIndex, requestedTiles, &[IlluminaDataType::PF], |_| {
            FilterFileReader::try_new(filterFile).map(FilterInput)
        })
    }
}

impl MultiTileReader for FilterInput {
    type Data = FilterRecord;

    fn readNext(parser: &mut MultiTileFilterParser) -> Outcome<FilterRecord> {
        Ok(FilterRecord(parser.reader.0.next()?))
    }

    fn skipRecords(&mut self, numToSkip: i32) -> JResult<()> {
        self.0.skip_records(numToSkip)
    }

    fn close(&mut self) {}
}

#[derive(Debug)]
pub struct FilterRecord(bool);

impl FilterRecord {
    pub fn isPf(&self) -> bool {
        self.0
    }
}
impl IlluminaData for FilterRecord {}
impl PfData for FilterRecord {
    fn is_pf(&self) -> bool {
        self.isPf()
    }
}
