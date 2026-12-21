//! Port of `picard/illumina/parser/readers/ClocsFileReader.java` (owner: T33A).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::abstract_illumina_position_file_reader::{
    AbstractIlluminaPositionFileReader, JResult, PositionInfo, PositionReader,
};
use super::locs_file_reader::{BinaryInput, absolute_path, exception};
use crate::picard::util::unsigned_type_util::u_int_to_long;
use std::path::Path;

const HEADER_SIZE: usize = 5;
const IMAGE_WIDTH: i64 = 2048;
const BLOCK_SIZE: i64 = 25;
const NUM_BINS_IN_ROW: i64 = (IMAGE_WIDTH + BLOCK_SIZE - 1) / BLOCK_SIZE;

#[derive(Debug)]
pub struct ClocsFileReader {
    base: AbstractIlluminaPositionFileReader,
    num_bins: i64,
    byte_iterator: BinaryInput,
    x_offset: f32,
    y_offset: f32,
    current_bin: i64,
    num_clusters_in_bin: i32,
    current_cluster_in_bin: i64,
}

impl ClocsFileReader {
    pub fn new(file: impl AsRef<Path>) -> JResult<Self> {
        let base = AbstractIlluminaPositionFileReader::new(file)?;
        let (byte_iterator, header) = BinaryInput::open::<HEADER_SIZE>(base.get_file())?;
        let num_bins = u_int_to_long(i32::from_le_bytes(header[1..].try_into().unwrap()));
        let mut reader = Self {
            base,
            num_bins,
            byte_iterator,
            x_offset: 0.0,
            y_offset: 0.0,
            current_bin: 0,
            num_clusters_in_bin: 0,
            current_cluster_in_bin: 0,
        };
        // Picard reads the first count even if the header declares zero bins.
        reader.start_block()?;
        reader.check_and_advance_bin()?;
        Ok(reader)
    }

    fn check_and_advance_bin(&mut self) -> JResult<()> {
        while self.current_cluster_in_bin >= i64::from(self.num_clusters_in_bin)
            && self.current_bin < self.num_bins
        {
            if (self.current_bin + 1) % NUM_BINS_IN_ROW == 0 {
                self.x_offset = 0.0;
                self.y_offset += BLOCK_SIZE as f32;
            } else {
                self.x_offset += BLOCK_SIZE as f32;
            }
            self.current_bin += 1;
            if self.current_bin < self.num_bins {
                self.start_block()?;
            }
        }
        Ok(())
    }

    fn start_block(&mut self) -> JResult<()> {
        let [count] = self.byte_iterator.read_element()?;
        self.num_clusters_in_bin = i32::from(count);
        self.current_cluster_in_bin = 0;
        Ok(())
    }

    // Unlike LocsFileReader.close(), this method leaves the iterator usable.
    pub fn close(&mut self) {}
}

impl PositionReader for ClocsFileReader {
    fn base(&self) -> &AbstractIlluminaPositionFileReader {
        &self.base
    }

    fn unsafe_next_info(&mut self) -> JResult<PositionInfo> {
        let [x] = self.byte_iterator.read_element()?;
        let [y] = self.byte_iterator.read_element()?;
        let x_pos = f32::from(x) / 10.0 + self.x_offset;
        let y_pos = f32::from(y) / 10.0 + self.y_offset;
        self.current_cluster_in_bin += 1;
        // A missing count in the next bin fails before the current position is returned.
        self.check_and_advance_bin()?;
        PositionInfo::new(x_pos, y_pos, self.base.get_lane(), self.base.get_tile())
    }

    fn make_exception_msg(&self) -> String {
        let file = self
            .base
            .get_file()
            .file_name()
            .unwrap_or_default()
            .to_string_lossy();
        // Preserve the missing equals sign after yOffset and unmatched open parenthesis.
        format!(
            "ClocsFileReader(file={file}, lane={}, tile={}, currentBin={}, numBins={}, xOffset={}, yOffset{}, currentBlock={}, numBlocks={}",
            self.base.get_lane(),
            self.base.get_tile(),
            self.current_bin,
            self.num_bins,
            offset_string(self.x_offset),
            offset_string(self.y_offset),
            self.current_cluster_in_bin,
            self.num_clusters_in_bin,
        )
    }

    fn has_next(&mut self) -> JResult<bool> {
        let remain = self.current_cluster_in_bin < i64::from(self.num_clusters_in_bin)
            || self.current_bin < self.num_bins - 1;
        if !remain && self.byte_iterator.remaining() > 0 {
            return Err(exception(
                "picard.PicardException",
                format!(
                    "Read the number of expected bins( {}) but still had more elements in file( {}) ",
                    self.num_bins,
                    absolute_path(self.base.get_file()).display(),
                ),
            ));
        }
        Ok(remain)
    }
}

// Offsets are nonnegative integer multiples of the bin size, stored as Java floats.
fn offset_string(value: f32) -> String {
    if value < 10_000_000.0 {
        return format!("{value:.1}");
    }
    let scientific = format!("{value:E}");
    if scientific.contains('.') {
        scientific
    } else {
        scientific.replace('E', ".0E")
    }
}
