//! Port of `picard/illumina/parser/MultiTileLocsParser.java` (owner: T33A).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    illumina_data::{IlluminaData, PositionalData},
    illumina_data_type::IlluminaDataType,
    illumina_parser::IlluminaParser,
    multi_tile_parser::{MultiTileParser, MultiTileReader},
    readers::{
        abstract_illumina_position_file_reader::PositionReader, locs_file_reader::LocsFileReader,
        m_map_backed_iterator_factory::require_file,
    },
    tile_index::TileIndex,
};
use crate::helpers::exceptions::{Outcome, null};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{path::Path, sync::Arc};

pub type MultiTileLocsParser = MultiTileParser<LocsInput>;

pub struct LocsInput(LocsFileReader);

impl MultiTileLocsParser {
    pub fn new(
        tileIndex: Option<Arc<TileIndex>>,
        requestedTiles: Option<&[Option<i32>]>,
        locsFile: Option<&Path>,
        lane: i32,
    ) -> JResult<Self> {
        const NULL_TILE: &str = concat!(
            r#"Cannot invoke "java.lang.Integer.intValue()" because the return value of "#,
            r#""java.util.List.get(int)" is null"#,
        );
        Self::fromIndex(
            tileIndex,
            requestedTiles,
            &[IlluminaDataType::Position],
            |tiles| {
                let tileNumber = match tiles {
                    [tile] => tile.ok_or_else(|| null(NULL_TILE))?,
                    _ => -1,
                };
                LocsFileReader::with_lane_and_tile(require_file(locsFile)?, lane, tileNumber)
                    .map(LocsInput)
            },
        )
    }
}

impl MultiTileReader for LocsInput {
    type Data = LocsRecord;

    fn readNext(parser: &mut MultiTileLocsParser) -> Outcome<LocsRecord> {
        // The reader uses the constructor's tile number for validation.
        // The anonymous result instead captures the parser's current tile.
        let tile = parser.getTileOfNextCluster()?;
        let nextVal = parser.reader.0.next()?;
        Ok(LocsRecord {
            x: nextVal.x_qseq_coord,
            y: nextVal.y_qseq_coord,
            lane: nextVal.lane,
            tile,
        })
    }

    fn skipRecords(&mut self, numToSkip: i32) -> JResult<()> {
        self.0.skip_records(numToSkip)
    }

    fn close(&mut self) {
        self.0.close()
    }
}

#[derive(Debug)]
pub struct LocsRecord {
    x: i32,
    y: i32,
    lane: i32,
    tile: i32,
}

impl LocsRecord {
    pub fn getXCoordinate(&self) -> i32 {
        self.x
    }
    pub fn getYCoordinate(&self) -> i32 {
        self.y
    }
    pub fn getLane(&self) -> i32 {
        self.lane
    }
    pub fn getTile(&self) -> i32 {
        self.tile
    }
}
impl IlluminaData for LocsRecord {}
impl PositionalData for LocsRecord {
    fn get_x_coordinate(&self) -> JResult<i32> {
        Ok(self.getXCoordinate())
    }
    fn get_y_coordinate(&self) -> JResult<i32> {
        Ok(self.getYCoordinate())
    }
}
