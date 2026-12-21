//! Port of picard/illumina/parser/PosParser.java.
#![allow(non_snake_case)]

use super::{
    cycle_illumina_file_map::FileMapRef,
    illumina_data::{IlluminaData, PositionalData},
    illumina_data_type::IlluminaDataType,
    illumina_parser::IlluminaParser,
    per_tile_parser::{JResult, JavaException, PerTileParser, TileIterator, null, unsupported},
    readers::{
        abstract_illumina_position_file_reader::{PositionInfo, PositionReader},
        clocs_file_reader::ClocsFileReader,
        locs_file_reader::LocsFileReader,
        pos_file_reader::PosFileReader,
    },
};
use std::{
    ops::{Deref, DerefMut},
    path::Path,
};

/// IlluminaFileUtil.SupportedIlluminaFormat in Java declaration order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SupportedIlluminaFormat {
    Bcl,
    Cbcl,
    Locs,
    Clocs,
    Pos,
    Filter,
    Barcode,
    MultiTileFilter,
    MultiTileLocs,
    MultiTileBcl,
}

pub struct PosParser(PerTileParser<PosIterator>);
pub enum PosIterator {
    Pos(PosFileReader),
    Locs(LocsFileReader),
    Clocs(ClocsFileReader),
}
pub struct PosRecord(PositionInfo);

impl PosParser {
    pub fn new(
        tilesToFiles: Option<FileMapRef>,
        fileType: Option<SupportedIlluminaFormat>,
    ) -> JResult<Self> {
        PerTileParser::new(tilesToFiles, move |file| {
            Self::makeTileIterator(file, fileType)
        })
        .map(Self)
    }
    pub fn starting_at(
        tilesToFiles: Option<FileMapRef>,
        startingTile: i32,
        fileType: Option<SupportedIlluminaFormat>,
    ) -> JResult<Self> {
        PerTileParser::starting_at(tilesToFiles, startingTile, move |file| {
            Self::makeTileIterator(file, fileType)
        })
        .map(Self)
    }
    pub fn makeTileIterator(
        file: Option<&Path>,
        fileType: Option<SupportedIlluminaFormat>,
    ) -> JResult<PosIterator> {
        let format=fileType.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.IlluminaFileUtil$SupportedIlluminaFormat.ordinal()" because "this.fileType" is null"#))?;
        let file = || {
            file.ok_or_else(|| {
                null(r#"Cannot invoke "java.io.File.getName()" because "file" is null"#)
            })
        };
        match format {
            SupportedIlluminaFormat::Pos => PosFileReader::new(file()?).map(PosIterator::Pos),
            SupportedIlluminaFormat::Locs => LocsFileReader::new(file()?).map(PosIterator::Locs),
            SupportedIlluminaFormat::Clocs => ClocsFileReader::new(file()?).map(PosIterator::Clocs),
            _ => Err(JavaException {
                class: "picard.PicardException",
                message: Some(format!("Unrecognized pos file type {format:?}").into()),
            }),
        }
    }
}

impl PosIterator {
    fn reader(&mut self) -> &mut dyn PositionReader {
        match self {
            Self::Pos(x) => x,
            Self::Locs(x) => x,
            Self::Clocs(x) => x,
        }
    }
}

impl TileIterator for PosIterator {
    type Data = PosRecord;
    fn close(&mut self) {
        match self {
            Self::Pos(x) => x.close(),
            Self::Locs(x) => x.close(),
            Self::Clocs(x) => x.close(),
        }
    }
    fn hasNext(&mut self) -> JResult<bool> {
        self.reader().has_next()
    }
    fn next(&mut self) -> JResult<Self::Data> {
        match self {
            // In the pinned PosFileReader, only a missing coordinate in a
            // two-field row yields a message-less NPE from unsafe_next_info.
            // Keep the reader's has_next error paths separate. Remove this
            // adapter when PosFileReader itself carries the Java diagnostic.
            Self::Pos(reader) => reader.next().map_err(|mut e| {
                if e.class == "java.lang.NullPointerException" && e.message.is_none() {
                    e.message = Some(
                        r#"Cannot invoke "String.trim()" because "<parameter1>" is null"#.into(),
                    );
                }
                e
            }),
            Self::Locs(reader) => reader.next(),
            Self::Clocs(reader) => reader.next(),
        }
        .map(PosRecord)
    }
    fn remove(&self) -> JResult<()> {
        Err(unsupported())
    }
}

impl IlluminaData for PosRecord {}
impl PositionalData for PosRecord {
    fn get_x_coordinate(&self) -> JResult<i32> {
        Ok(self.0.x_qseq_coord)
    }
    fn get_y_coordinate(&self) -> JResult<i32> {
        Ok(self.0.y_qseq_coord)
    }
}
impl PosRecord {
    pub fn getLane(&self) -> i32 {
        self.0.lane
    }
    pub fn getTile(&self) -> i32 {
        self.0.tile
    }
}

impl Deref for PosParser {
    type Target = PerTileParser<PosIterator>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for PosParser {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}
impl IlluminaParser for PosParser {
    type Data = PosRecord;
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
        &[IlluminaDataType::Position]
    }
    fn close(&mut self) {
        self.0.close()
    }
}
