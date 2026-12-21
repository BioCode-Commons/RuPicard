//! Port of `picard/illumina/parser/BarcodeParser.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    cycle_illumina_file_map::FileMapRef,
    illumina_data::{BarcodeData, BarcodeOutput, IlluminaData},
    illumina_data_type::IlluminaDataType,
    illumina_parser::IlluminaParser,
    per_tile_parser::{JResult, PerTileParser, TileIterator, unsupported},
    readers::barcode_file_reader::BarcodeFileReader,
};
use std::{
    cell::RefCell,
    ops::{Deref, DerefMut},
    path::Path,
    rc::Rc,
};

pub struct BarcodeParser(PerTileParser<BarcodeDataIterator>);

impl BarcodeParser {
    pub fn new(tilesToFiles: Option<FileMapRef>) -> JResult<Self> {
        PerTileParser::new(tilesToFiles, Self::makeTileIterator).map(Self)
    }

    pub fn starting_at(tilesToFiles: Option<FileMapRef>, nextTile: i32) -> JResult<Self> {
        PerTileParser::starting_at(tilesToFiles, nextTile, Self::makeTileIterator).map(Self)
    }

    pub fn makeTileIterator(file: Option<&Path>) -> JResult<BarcodeDataIterator> {
        BarcodeDataIterator::new(file)
    }
}

pub struct BarcodeDataIterator(Rc<RefCell<BarcodeFileReader>>);

impl BarcodeDataIterator {
    pub fn new(file: Option<&Path>) -> JResult<Self> {
        Ok(Self(Rc::new(RefCell::new(BarcodeFileReader::new(file)?))))
    }
}

impl TileIterator for BarcodeDataIterator {
    type Data = BarcodeRecord;

    fn close(&mut self) {
        // BasicInputParser.close is infallible and keeps any prefetched row.
        let _ = self.0.borrow_mut().close();
    }

    fn hasNext(&mut self) -> JResult<bool> {
        self.0.borrow_mut().hasNext()
    }

    fn next(&mut self) -> JResult<Self::Data> {
        // The anonymous Java BarcodeData retains this iterator's reader.
        // next() does not consume anything, even when called more than once.
        Ok(BarcodeRecord(Rc::clone(&self.0)))
    }

    fn remove(&self) -> JResult<()> {
        Err(unsupported())
    }
}

pub struct BarcodeRecord(Rc<RefCell<BarcodeFileReader>>);
impl IlluminaData for BarcodeRecord {}

pub enum DeferredBarcode {}
impl BarcodeOutput for DeferredBarcode {
    type Value<'a> = JResult<Option<String>>;
}
impl BarcodeData<DeferredBarcode> for BarcodeRecord {
    fn get_barcode(&self) -> JResult<Option<String>> {
        self.0.borrow_mut().next()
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
    fn close(&mut self) {
        self.0.close();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{fs, io::Write};

    #[test]
    fn getters_share_the_cursor_and_can_run_after_next() {
        let path =
            std::env::temp_dir().join(format!("rupicard-barcode-{}.txt", std::process::id()));
        let mut file = fs::File::create_new(&path).unwrap();
        file.write_all(b"A\tY\tGA\nB\tN\tAA\nC\tY\tTC\n").unwrap();
        drop(file);
        let mut it = BarcodeDataIterator::new(Some(&path)).unwrap();
        fs::remove_file(&path).unwrap();
        let first = it.next().unwrap();
        let second = it.next().unwrap();
        assert_eq!(second.get_barcode().unwrap().as_deref(), Some("GA"));
        assert_eq!(second.get_barcode().unwrap(), None);
        assert_eq!(first.get_barcode().unwrap().as_deref(), Some("TC"));
        assert!(!it.hasNext().unwrap());
        let late = it.next().unwrap();
        assert_eq!(
            late.get_barcode().unwrap_err().class,
            "java.util.NoSuchElementException"
        );
    }

    #[test]
    fn default_barcode_output_is_still_borrowed() {
        struct Stored(String);
        impl IlluminaData for Stored {}
        impl BarcodeData for Stored {
            fn get_barcode(&self) -> Option<&str> {
                Some(&self.0)
            }
        }
        let data = Stored("TG".into());
        assert_eq!(data.get_barcode(), Some("TG"));
    }
}
