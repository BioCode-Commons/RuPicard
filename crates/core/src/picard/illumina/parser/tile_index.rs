//! Port of `picard/illumina/parser/TileIndex.java` (owner: T33A).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::readers::m_map_backed_iterator_factory::{absolute_path, file_path};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::cell::RefCell;
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufReader, ErrorKind, Read};
use std::path::{Path, PathBuf};
use std::rc::Rc;

#[derive(Debug)]
pub struct TileIndex {
    tile_index_file: PathBuf,
    records: Rc<RefCell<TileRecords>>,
}

#[derive(Debug, Default)]
struct TileRecords {
    tiles: Vec<Rc<TileIndexRecord>>,
    mod_count: i32,
}

fn picard_error(message: String) -> JavaException {
    JavaException {
        class: "picard.PicardException",
        message: Some(message.into()),
    }
}

fn read_error(file: &Path) -> JavaException {
    picard_error(format!("Problem reading {}", absolute_path(file).display()))
}

impl TileIndex {
    pub fn new(tile_index_file: impl AsRef<Path>) -> JResult<Self> {
        let tile_index_file = file_path(tile_index_file.as_ref());
        let file = File::open(&tile_index_file).map_err(|_| read_error(&tile_index_file))?;
        let mut input = BufReader::new(file);
        let mut records = TileRecords::default();
        let mut buf = [0_u8; 8];
        let mut absolute_record_index = 0_i32;
        while Self::read_tile_index_record(&tile_index_file, &mut buf, &mut input)? {
            let tile = i32::from_le_bytes(buf[..4].try_into().unwrap());
            if tile < 0 {
                return Err(picard_error(format!(
                    "Tile number too large in {}",
                    absolute_path(&tile_index_file).display()
                )));
            }
            let num_clusters = i32::from_le_bytes(buf[4..].try_into().unwrap());
            if num_clusters < 0 {
                return Err(picard_error(format!(
                    "Cluster size too large in {}",
                    absolute_path(&tile_index_file).display()
                )));
            }
            let num_tiles = records.tiles.len() as i32;
            records.tiles.push(Rc::new(TileIndexRecord::new(
                tile,
                num_clusters,
                absolute_record_index,
                num_tiles,
            )));
            absolute_record_index = absolute_record_index.wrapping_add(num_clusters);
        }
        Ok(Self {
            tile_index_file,
            records: Rc::new(RefCell::new(records)),
        })
    }

    pub fn try_new(file: Option<&Path>) -> JResult<Self> {
        Self::new(file.ok_or(JavaException {
            class: "java.lang.NullPointerException",
            message: None,
        })?)
    }

    pub fn get_file(&self) -> &Path {
        &self.tile_index_file
    }

    pub fn get_num_tiles(&self) -> i32 {
        self.records.borrow().tiles.len() as i32
    }

    fn read_tile_index_record(file: &Path, buf: &mut [u8], input: &mut impl Read) -> JResult<bool> {
        let mut total_bytes_read = 0;
        while total_bytes_read < buf.len() {
            match input.read(&mut buf[total_bytes_read..]) {
                Ok(0) if total_bytes_read == 0 => return Ok(false),
                Ok(0) => {
                    return Err(picard_error(format!(
                        "{} has incomplete last block",
                        absolute_path(file).display()
                    )));
                }
                Ok(bytes_read) => total_bytes_read += bytes_read,
                Err(err) if err.kind() == ErrorKind::Interrupted => continue,
                Err(_) => return Err(read_error(file)),
            }
        }
        Ok(true)
    }

    pub fn get_tiles(&self) -> Vec<i32> {
        self.records
            .borrow()
            .tiles
            .iter()
            .map(|record| record.tile)
            .collect()
    }

    pub fn verify(&self, expected_tiles: Option<&[Option<i32>]>) -> JResult<Vec<String>> {
        let tile_set: HashSet<i32> = self
            .records
            .borrow()
            .tiles
            .iter()
            .map(|record| record.tile)
            .collect();
        let mut failures = Vec::new();
        for &expected_tile in expected_tiles.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(
                "Cannot invoke \"java.util.List.iterator()\" because \"expectedTiles\" is null"
                    .into(),
            ),
        })? {
            let tile = expected_tile.ok_or_else(|| JavaException {
                class: "java.lang.NullPointerException",
                message: Some("Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Iterator.next()\" is null".into()),
            })?;
            if !tile_set.contains(&tile) {
                failures.push(format!(
                    "Tile {tile} not found in {}",
                    absolute_path(&self.tile_index_file).display()
                ));
            }
        }
        Ok(failures)
    }

    pub fn iterator(&self) -> TileIndexIterator {
        TileIndexIterator {
            records: Rc::clone(&self.records),
            expected_mod_count: self.records.borrow().mod_count,
            cursor: 0,
            last_returned: None,
        }
    }

    pub fn find_tile(&self, tile_number: i32) -> JResult<Rc<TileIndexRecord>> {
        // Preserve the early exit on an out-of-order index and the first duplicate.
        for record in &self.records.borrow().tiles {
            if record.tile == tile_number {
                return Ok(Rc::clone(record));
            }
            if record.tile > tile_number {
                break;
            }
        }
        Err(JavaException {
            class: "java.util.NoSuchElementException",
            message: Some(
                format!(
                    "Tile {tile_number} not found in {}",
                    self.tile_index_file.display()
                )
                .into(),
            ),
        })
    }
}

#[derive(Debug)]
pub struct TileIndexRecord {
    pub tile: i32,
    pub num_clusters_in_tile: i32,
    pub index_of_first_cluster_in_tile: i32,
    pub zero_based_tile_number: i32,
}

impl TileIndexRecord {
    pub fn get_num_clusters_in_tile(&self) -> i32 {
        self.num_clusters_in_tile
    }

    pub fn get_zero_based_tile_number(&self) -> i32 {
        self.zero_based_tile_number
    }

    fn new(
        tile: i32,
        num_clusters_in_tile: i32,
        index_of_first_cluster_in_tile: i32,
        zero_based_tile_number: i32,
    ) -> Self {
        Self {
            tile,
            num_clusters_in_tile,
            index_of_first_cluster_in_tile,
            zero_based_tile_number,
        }
    }
}

/// ArrayList iterators share the backing list and detect changes on next and remove.
#[derive(Debug)]
pub struct TileIndexIterator {
    records: Rc<RefCell<TileRecords>>,
    expected_mod_count: i32,
    cursor: usize,
    last_returned: Option<usize>,
}

impl TileIndexIterator {
    pub fn has_next(&self) -> bool {
        self.cursor != self.records.borrow().tiles.len()
    }

    fn check_for_comodification(&self) -> JResult<()> {
        if self.expected_mod_count != self.records.borrow().mod_count {
            return Err(JavaException {
                class: "java.util.ConcurrentModificationException",
                message: None,
            });
        }
        Ok(())
    }

    pub fn next_java(&mut self) -> JResult<Rc<TileIndexRecord>> {
        self.check_for_comodification()?;
        let records = self.records.borrow();
        let record = records.tiles.get(self.cursor).ok_or(JavaException {
            class: "java.util.NoSuchElementException",
            message: None,
        })?;
        self.last_returned = Some(self.cursor);
        self.cursor += 1;
        Ok(Rc::clone(record))
    }

    pub fn remove(&mut self) -> JResult<()> {
        let index = self.last_returned.ok_or(JavaException {
            class: "java.lang.IllegalStateException",
            message: None,
        })?;
        self.check_for_comodification()?;
        let mut records = self.records.borrow_mut();
        records.tiles.remove(index);
        records.mod_count = records.mod_count.wrapping_add(1);
        self.expected_mod_count = records.mod_count;
        self.cursor = index;
        self.last_returned = None;
        Ok(())
    }
}
