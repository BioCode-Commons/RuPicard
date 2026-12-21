//! Port of `picard/illumina/parser/MultiTileParser.java` (owner: T33A).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    illumina_data::IlluminaData,
    illumina_data_type::IlluminaDataType,
    illumina_parser::IlluminaParser,
    tile_index::{TileIndex, TileIndexIterator, TileIndexRecord},
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{rc::Rc, slice::Iter};

/// Implemented by the fixed-length record readers. The LOCS reader needs
/// the same parser cursor as its caller when it asks for the next tile.
pub trait MultiTileReader: Sized {
    type Data: IlluminaData;
    fn readNext(parser: &mut MultiTileParser<'_, Self>) -> JResult<Self::Data>;
    fn skipRecords(&mut self, numToSkip: i32) -> JResult<()>;
    fn close(&mut self);
}

pub struct MultiTileParser<'a, R> {
    tileIndex: &'a TileIndex,
    tileIndexIterator: TileIndexIterator,
    requestedTilesIterator: Iter<'a, Option<i32>>,
    supportedTypes: &'static [IlluminaDataType],
    nextRecordIndex: i32,
    nextClusterInTile: i32,
    currentTile: Option<Rc<TileIndexRecord>>,
    pub(super) reader: R,
}

pub(super) fn null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

fn picard_error(message: String) -> JavaException {
    JavaException {
        class: "picard.PicardException",
        message: Some(message.into()),
    }
}

fn exhausted() -> JavaException {
    JavaException {
        class: "java.util.NoSuchElementException",
        message: None,
    }
}

impl<'a, R: MultiTileReader> MultiTileParser<'a, R> {
    /// Defer opening the concrete reader until both iterators exist, just
    /// as the superclass constructor runs before the subclass opens a file.
    pub fn fromIndex(
        tileIndex: Option<&'a TileIndex>,
        requestedTiles: Option<&'a [Option<i32>]>,
        supportedTypes: &'static [IlluminaDataType],
        open: impl FnOnce(&[Option<i32>]) -> JResult<R>,
    ) -> JResult<Self> {
        let tileIndex = tileIndex.ok_or_else(|| null(
            r#"Cannot invoke "picard.illumina.parser.TileIndex.iterator()" because "tileIndex" is null"#,
        ))?;
        let tileIndexIterator = tileIndex.iterator();
        let requestedTiles = requestedTiles.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.iterator()" because "requestedTiles" is null"#)
        })?;
        Ok(Self {
            tileIndex,
            tileIndexIterator,
            requestedTilesIterator: requestedTiles.iter(),
            supportedTypes,
            nextRecordIndex: 0,
            nextClusterInTile: 0,
            currentTile: None,
            reader: open(requestedTiles)?,
        })
    }

    fn hasCluster(&self) -> bool {
        self.currentTile
            .as_ref()
            .is_some_and(|t| self.nextClusterInTile < t.num_clusters_in_tile)
    }

    pub fn remove(&self) -> JResult<()> {
        Err(JavaException {
            class: "java.lang.UnsupportedOperationException",
            message: None,
        })
    }

    pub fn readNext(&mut self) -> JResult<R::Data> {
        R::readNext(self)
    }

    pub fn skipRecords(&mut self, numToSkip: i32) -> JResult<()> {
        self.reader.skipRecords(numToSkip)
    }
}

impl<R: MultiTileReader> IlluminaParser for MultiTileParser<'_, R> {
    type Data = R::Data;

    fn seekToTile(&mut self, oneBasedTileNumber: i32) -> JResult<()> {
        while self.tileIndexIterator.has_next() {
            let next = self.tileIndexIterator.next_java()?;
            if next.tile > oneBasedTileNumber {
                // The overshooting entry has already been consumed.
                return Err(picard_error(format!(
                    "Cannot seek backwards: next tile {} > tile sought {oneBasedTileNumber}",
                    next.tile
                )));
            }
            if next.tile == oneBasedTileNumber {
                self.currentTile = Some(next);
                break;
            }
        }
        // At EOF, Picard reuses the previous tile if it ever found one.
        // A failed skip leaves a newly selected tile with the old counters.
        let first = self.currentTile.as_ref().ok_or_else(|| null(
            r#"Cannot read field "indexOfFirstClusterInTile" because "this.currentTile" is null"#,
        ))?.index_of_first_cluster_in_tile;
        if self.nextRecordIndex > first {
            return Err(picard_error(format!(
                "Seem to be in wrong position {} > {first}",
                self.nextRecordIndex
            )));
        }
        self.skipRecords(first.wrapping_sub(self.nextRecordIndex))?;
        self.nextRecordIndex = first;
        self.nextClusterInTile = 0;
        Ok(())
    }

    fn next(&mut self) -> JResult<Self::Data> {
        if !self.hasNext()? {
            return Err(exhausted());
        }
        let record = self.readNext()?;
        self.nextClusterInTile = self.nextClusterInTile.wrapping_add(1);
        self.nextRecordIndex = self.nextRecordIndex.wrapping_add(1);
        Ok(record)
    }

    fn hasNext(&mut self) -> JResult<bool> {
        while !self.hasCluster() {
            let Some(&tile) = self.requestedTilesIterator.next() else {
                return Ok(false);
            };
            // Unboxing happens after next(), so null still consumes one request.
            let tile = tile.ok_or_else(|| null(
                r#"Cannot invoke "java.lang.Integer.intValue()" because the return value of "htsjdk.samtools.util.PeekIterator.next()" is null"#,
            ))?;
            self.seekToTile(tile)?;
        }
        Ok(true)
    }

    fn getTileOfNextCluster(&mut self) -> JResult<i32> {
        if !self.hasNext()? {
            return Err(exhausted());
        }
        if let Some(tile) = &self.currentTile
            && self.nextClusterInTile < tile.num_clusters_in_tile
        {
            return Ok(tile.tile);
        }
        // Keep the Java PeekIterator fallback. A non-null peek is retained
        // for the next next() call, but a null peek is not cached.
        let next = *self
            .requestedTilesIterator
            .as_slice()
            .first()
            .ok_or_else(exhausted)?;
        next.ok_or_else(|| {
            self.requestedTilesIterator.next();
            null(r#"Cannot invoke "java.lang.Integer.intValue()" because the return value of "htsjdk.samtools.util.PeekIterator.peek()" is null"#)
        })
    }

    fn verifyData(&self, tiles: Option<&[Option<i32>]>, _cycles: Option<&[i32]>) -> JResult<()> {
        if let Some(first) = self.tileIndex.verify(tiles)?.into_iter().next() {
            return Err(picard_error(first));
        }
        Ok(())
    }

    fn supportedTypes(&self) -> &'static [IlluminaDataType] {
        self.supportedTypes
    }

    fn close(&mut self) {
        self.reader.close();
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        illumina_data::{PfData, PositionalData},
        multi_tile_filter_parser::MultiTileFilterParser,
        multi_tile_locs_parser::MultiTileLocsParser,
    };
    use super::*;
    use std::{
        fs,
        io::Write,
        path::PathBuf,
        sync::atomic::{AtomicUsize, Ordering},
    };

    struct Fixture(PathBuf);

    impl Fixture {
        fn file(bytes: &[u8]) -> Self {
            static ID: AtomicUsize = AtomicUsize::new(0);
            let path = std::env::temp_dir().join(format!(
                "rupicard-multitile-{}-{}",
                std::process::id(),
                ID.fetch_add(1, Ordering::Relaxed)
            ));
            let mut file = fs::File::create_new(&path).unwrap();
            let fixture = Self(path);
            file.write_all(bytes).unwrap();
            fixture
        }

        fn index(rows: &[(i32, i32)]) -> TileIndex {
            let mut bytes = Vec::new();
            for &(tile, count) in rows {
                bytes.extend(tile.to_le_bytes());
                bytes.extend(count.to_le_bytes());
            }
            TileIndex::new(&Self::file(&bytes).0).unwrap()
        }

        fn filter(records: &[u8]) -> Self {
            let mut bytes = vec![0, 0, 0, 0, 3, 0, 0, 0];
            bytes.extend((records.len() as i32).to_le_bytes());
            bytes.extend(records);
            Self::file(&bytes)
        }
    }

    impl Drop for Fixture {
        fn drop(&mut self) {
            let _ = fs::remove_file(&self.0);
        }
    }

    #[test]
    fn empty_tiles_null_requests_and_bad_pf_bytes_have_distinct_effects() {
        let index = Fixture::index(&[(1, 0), (2, 1), (3, 1), (4, 1)]);
        let file = Fixture::filter(&[0, 255, 1, 0]);
        let requested = [Some(1), None, Some(3), Some(4)];
        let mut parser =
            MultiTileFilterParser::new(Some(&index), Some(&requested), Some(&file.0)).unwrap();
        assert_eq!(parser.supportedTypes(), &[IlluminaDataType::PF]);
        assert_eq!(
            parser.hasNext().unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(parser.getTileOfNextCluster().unwrap(), 3);
        assert_eq!(parser.next().unwrap_err().class, "picard.PicardException");
        assert_eq!(parser.getTileOfNextCluster().unwrap(), 3);
        parser.close();
        assert!(parser.next().unwrap().is_pf());
        assert_eq!(parser.getTileOfNextCluster().unwrap(), 4);
        assert!(!parser.next().unwrap().isPf());
        assert!(!parser.hasNext().unwrap());
        assert_eq!(
            parser.next().unwrap_err().class,
            "java.util.NoSuchElementException"
        );
        assert_eq!(
            parser.remove().unwrap_err().class,
            "java.lang.UnsupportedOperationException"
        );
    }

    #[test]
    fn failed_seeks_consume_index_entries_and_do_not_undo_tile_selection() {
        let index = Fixture::index(&[(1, 3), (2, 1), (3, 2)]);
        let file = Fixture::filter(&[1]);
        let mut parser =
            MultiTileFilterParser::new(Some(&index), Some(&[]), Some(&file.0)).unwrap();
        assert_eq!(
            parser.seekToTile(0).unwrap_err(),
            picard_error("Cannot seek backwards: next tile 1 > tile sought 0".into())
        );
        assert_eq!(
            parser.seekToTile(1).unwrap_err(),
            picard_error("Cannot seek backwards: next tile 2 > tile sought 1".into())
        );
        assert_eq!(
            parser.seekToTile(3).unwrap_err().class,
            "java.lang.IllegalArgumentException"
        );
        assert_eq!(parser.getTileOfNextCluster().unwrap(), 3);
        assert!(parser.next().unwrap().isPf());
        assert_eq!(
            parser.next().unwrap_err().class,
            "java.util.NoSuchElementException"
        );
        assert!(parser.hasNext().unwrap());
        assert_eq!(
            parser.seekToTile(999).unwrap_err().class,
            "java.lang.IllegalArgumentException"
        );
    }

    #[test]
    fn wrapped_first_cluster_is_checked_before_skipping() {
        let index = Fixture::index(&[(1, i32::MAX), (2, 1), (3, 1)]);
        let file = Fixture::filter(&[0]);
        let mut parser =
            MultiTileFilterParser::new(Some(&index), Some(&[Some(3)]), Some(&file.0)).unwrap();
        assert_eq!(
            parser.hasNext().unwrap_err(),
            picard_error("Seem to be in wrong position 0 > -2147483648".into())
        );
        assert_eq!(parser.getTileOfNextCluster().unwrap(), 3);
        assert!(!parser.next().unwrap().isPf());
        assert_eq!(
            parser
                .verifyData(Some(&[Some(8), None]), None)
                .unwrap_err()
                .class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn locs_returns_current_tile_and_keeps_logical_state_after_close() {
        let index = Fixture::index(&[(100, 0), (101, 1), (102, 1), (103, 1)]);
        let mut bytes = vec![1, 0, 0, 0, 0, 0, 128, 63, 3, 0, 0, 0];
        for c in [0.0_f32, 0.0, 1.25, -1.25, 3.0, 4.0] {
            bytes.extend(c.to_le_bytes());
        }
        let file = Fixture::file(&bytes);
        let requested = [Some(100), Some(102), Some(103)];
        let mut parser =
            MultiTileLocsParser::new(Some(&index), Some(&requested), Some(&file.0), -7).unwrap();
        assert_eq!(parser.supportedTypes(), &[IlluminaDataType::Position]);
        let record = parser.next().unwrap();
        assert_eq!(
            (
                record.get_x_coordinate().unwrap(),
                record.get_y_coordinate().unwrap()
            ),
            (1013, 988)
        );
        assert_eq!(parser.getTileOfNextCluster().unwrap(), 103);
        parser.close();
        assert_eq!(
            parser.next().unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(parser.getTileOfNextCluster().unwrap(), 103);
        assert_eq!((record.getLane(), record.getTile()), (-7, 102));
        assert_eq!(
            parser.skipRecords(0).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }
}
