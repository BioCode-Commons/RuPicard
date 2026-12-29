//! Port of `picard/illumina/parser/TileIndex.java` (owner: T33A).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::readers::base_bcl_reader::io_exception;
use crate::helpers::exceptions::{self, Outcome, picard_error};
use crate::helpers::paths::absolute_path;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException, ThrowableRef};
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufReader, ErrorKind, Read};
use std::path::{Path, PathBuf};

#[derive(Debug)]
pub struct TileIndex {
    tile_index_file: PathBuf,
    records: Vec<TileIndexRecord>,
}

fn read_error(file: &Path, cause: JavaException) -> ThrowableRef {
    let text = format!("Problem reading {}", absolute_path(file).display());
    exceptions::caused(picard_error(text), cause)
}

impl TileIndex {
    pub fn new(tile_index_file: impl AsRef<Path>) -> Outcome<Self> {
        let tile_index_file = IOUtil::filePath(tile_index_file.as_ref());
        let file = File::open(&tile_index_file)
            .and_then(|file| match file.metadata()?.is_dir() {
                true => Err(ErrorKind::IsADirectory.into()),
                false => Ok(file),
            })
            .map_err(|e| {
                let cause = exceptions::file_not_found(&tile_index_file, &e);
                read_error(&tile_index_file, cause)
            })?;
        let mut input = BufReader::new(file);
        let mut records = Vec::new();
        let mut buf = [0_u8; 8];
        let mut absolute_record_index = 0_i32;
        while Self::read_tile_index_record(&tile_index_file, &mut buf, &mut input)? {
            let tile = i32::from_le_bytes(buf[..4].try_into().unwrap());
            if tile < 0 {
                return Err(picard_error(format!(
                    "Tile number too large in {}",
                    absolute_path(&tile_index_file).display()
                ))
                .into());
            }
            let num_clusters = i32::from_le_bytes(buf[4..].try_into().unwrap());
            if num_clusters < 0 {
                return Err(picard_error(format!(
                    "Cluster size too large in {}",
                    absolute_path(&tile_index_file).display()
                ))
                .into());
            }
            let num_tiles = records.len() as i32;
            records.push(TileIndexRecord::new(
                tile,
                num_clusters,
                absolute_record_index,
                num_tiles,
            ));
            absolute_record_index = absolute_record_index.wrapping_add(num_clusters);
        }
        Ok(Self {
            tile_index_file,
            records,
        })
    }

    pub fn try_new(file: Option<&Path>) -> Outcome<Self> {
        Self::new(
            file.ok_or_else(|| exceptions::without_message("java.lang.NullPointerException"))?,
        )
    }

    pub fn get_file(&self) -> &Path {
        &self.tile_index_file
    }

    pub fn get_num_tiles(&self) -> i32 {
        self.records.len() as i32
    }

    fn read_tile_index_record(file: &Path, buf: &mut [u8], input: &mut impl Read) -> Outcome<bool> {
        let mut total_bytes_read = 0;
        while total_bytes_read < buf.len() {
            match input.read(&mut buf[total_bytes_read..]) {
                Ok(0) if total_bytes_read == 0 => return Ok(false),
                Ok(0) => {
                    return Err(picard_error(format!(
                        "{} has incomplete last block",
                        absolute_path(file).display()
                    ))
                    .into());
                }
                Ok(bytes_read) => total_bytes_read += bytes_read,
                Err(err) if err.kind() == ErrorKind::Interrupted => continue,
                Err(err) => return Err(read_error(file, io_exception(err))),
            }
        }
        Ok(true)
    }

    pub fn get_tiles(&self) -> Vec<i32> {
        self.records.iter().map(|record| record.tile).collect()
    }

    pub fn verify(&self, expected_tiles: Option<&[Option<i32>]>) -> JResult<Vec<String>> {
        let tile_set: HashSet<i32> = self.records.iter().map(|record| record.tile).collect();
        let mut failures = Vec::new();
        for &expected_tile in expected_tiles.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"java.util.List.iterator()\" because \"expectedTiles\" is null",
            )
        })? {
            let tile = expected_tile.ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Iterator.next()\" is null"))?;
            if !tile_set.contains(&tile) {
                failures.push(format!(
                    "Tile {tile} not found in {}",
                    absolute_path(&self.tile_index_file).display()
                ));
            }
        }
        Ok(failures)
    }

    pub fn iterator(&self) -> std::slice::Iter<'_, TileIndexRecord> {
        self.records.iter()
    }

    pub fn records(&self) -> &[TileIndexRecord] {
        &self.records
    }

    pub fn find_tile(&self, tile_number: i32) -> JResult<&TileIndexRecord> {
        // Preserve the early exit on an out-of-order index and the first duplicate.
        for record in &self.records {
            if record.tile == tile_number {
                return Ok(record);
            }
            if record.tile > tile_number {
                break;
            }
        }
        Err(exceptions::error(
            "java.util.NoSuchElementException",
            format!(
                "Tile {tile_number} not found in {}",
                self.tile_index_file.display()
            ),
        ))
    }
}

#[derive(Clone, Copy, Debug)]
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_directory_is_reported_with_the_cause() {
        let directory = std::env::temp_dir();
        let error = TileIndex::new(&directory).unwrap_err();
        let name = directory.display();
        assert_eq!(
            crate::helpers::uncaught::describe(&error),
            format!(
                "picard.PicardException: Problem reading {name}\n\
                 Caused by: java.io.FileNotFoundException: {name} (Is a directory)"
            )
        );
    }
}
