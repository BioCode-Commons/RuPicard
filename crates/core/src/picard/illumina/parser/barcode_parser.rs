//! Port of `picard/illumina/parser/BarcodeParser.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    illumina_data::{BarcodeData, IlluminaData},
    illumina_data_type::IlluminaDataType,
    illumina_file_map::IlluminaFileMap,
    illumina_parser::IlluminaParser,
    per_tile_parser::{PerTileParser, TileIterator, unsupported},
    readers::barcode_file_reader::BarcodeFileReader,
};
use crate::helpers::exceptions::Outcome;
use rupicard_jdk::java::lang::throwable::JResult;
use std::{
    ops::{Deref, DerefMut},
    path::Path,
};

pub struct BarcodeParser(PerTileParser<BarcodeDataIterator>);

impl BarcodeParser {
    pub fn new(tilesToFiles: IlluminaFileMap) -> Outcome<Self> {
        PerTileParser::new(tilesToFiles, Self::makeTileIterator).map(Self)
    }

    pub fn starting_at(tilesToFiles: IlluminaFileMap, nextTile: i32) -> Outcome<Self> {
        PerTileParser::starting_at(tilesToFiles, nextTile, Self::makeTileIterator).map(Self)
    }

    pub fn makeTileIterator(file: Option<&Path>) -> Outcome<BarcodeDataIterator> {
        BarcodeDataIterator::new(file)
    }
}

pub struct BarcodeDataIterator(BarcodeFileReader);

impl BarcodeDataIterator {
    pub fn new(file: Option<&Path>) -> Outcome<Self> {
        Ok(Self(BarcodeFileReader::new(file)?))
    }
}

impl TileIterator for BarcodeDataIterator {
    type Data = BarcodeRecord;

    fn close(&mut self) {
        // BasicInputParser.close is infallible and keeps any prefetched row.
        let _ = self.0.close();
    }

    fn hasNext(&mut self) -> Outcome<bool> {
        self.0.hasNext()
    }

    fn next(&mut self) -> Outcome<Self::Data> {
        Ok(BarcodeRecord(Some(self.0.next())))
    }

    fn remove(&self) -> Outcome {
        Err(unsupported().into())
    }
}

/// Picard's anonymous record reads its line when `getBarcode` is called, and
/// the provider does that once per record. Here the line is read at once and
/// a failure waits for `get_barcode`.
pub struct BarcodeRecord(Option<Outcome<Option<String>>>);
impl IlluminaData for BarcodeRecord {}
impl BarcodeData for BarcodeRecord {
    fn get_barcode(&mut self) -> Outcome<Option<String>> {
        self.0.take().unwrap_or(Ok(None))
    }
}

impl Deref for BarcodeParser {
    type Target = PerTileParser<BarcodeDataIterator>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for BarcodeParser {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl IlluminaParser for BarcodeParser {
    type Data = BarcodeRecord;

    fn supportedTypes(&self) -> &'static [IlluminaDataType] {
        &[IlluminaDataType::Barcodes]
    }
    fn seekToTile(&mut self, tile: i32) -> Outcome {
        self.0.seekToTile(tile)
    }
    fn next(&mut self) -> Outcome<Self::Data> {
        self.0.next()
    }
    fn hasNext(&mut self) -> Outcome<bool> {
        self.0.hasNext()
    }
    fn getTileOfNextCluster(&mut self) -> Outcome<i32> {
        self.0.getTileOfNextCluster()
    }
    fn verifyData(&self, tiles: Option<&[Option<i32>]>, cycles: Option<&[i32]>) -> JResult<()> {
        self.0.verifyData(tiles, cycles)
    }
    fn close(&mut self) {
        self.0.close();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{fs, io::Write};

    #[test]
    fn a_failed_line_waits_for_the_getter() {
        let path =
            std::env::temp_dir().join(format!("rupicard-barcode-{}.txt", std::process::id()));
        let mut file = fs::File::create_new(&path).unwrap();
        file.write_all(b"A\tY\tGA\nB\tN\tAA\nC\tY\tTC\n").unwrap();
        drop(file);
        let mut it = BarcodeDataIterator::new(Some(&path)).unwrap();
        fs::remove_file(&path).unwrap();
        for barcode in [Some("GA"), None, Some("TC")] {
            assert!(it.hasNext().unwrap());
            let mut record = it.next().unwrap();
            assert_eq!(record.get_barcode().unwrap().as_deref(), barcode);
        }
        assert!(!it.hasNext().unwrap());
        assert_eq!(
            it.next().unwrap().get_barcode().unwrap_err().class(),
            "java.util.NoSuchElementException"
        );
    }
}
