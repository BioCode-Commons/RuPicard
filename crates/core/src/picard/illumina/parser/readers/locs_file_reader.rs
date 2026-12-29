//! Port of `picard/illumina/parser/readers/LocsFileReader.java` (owner: T33A).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::abstract_illumina_position_file_reader::{
    AbstractIlluminaPositionFileReader, JResult, PositionInfo, PositionReader,
};
use super::m_map_backed_iterator_factory::readability_error;
use crate::helpers::exceptions::{self, Outcome, error, picard_error};
use crate::helpers::paths::absolute_path;
use crate::picard::util::unsigned_type_util::u_int_to_long;
use std::fs::File;
use std::io::{BufReader, Read, Seek, SeekFrom};
use std::path::Path;

const HEADER_SIZE: usize = 12;
const FLOAT_SIZE: i32 = 4;

/// The two position readers need byte and float access to a fixed, signed-int
/// buffer extent. Keep the cursor relative to byte zero so skipRecords can
/// also move backwards into a LOCS header, as it can with a Java ByteBuffer.
#[derive(Debug)]
pub(super) struct BinaryInput {
    reader: BufReader<File>,
    position: i32,
    limit: i32,
}

impl BinaryInput {
    pub(super) fn open<const H: usize>(file: &Path) -> JResult<(Self, [u8; H])> {
        let metadata = file
            .metadata()
            .map_err(|_| readability_error(file, "Cannot read non-existent file"))?;
        if metadata.is_dir() {
            return Err(readability_error(
                file,
                "Cannot read file because it is a directory",
            ));
        }
        let size = metadata.len();
        let short_header = || {
            error(
                "picard.PicardException",
                format!(
                    "Header size({H}) is greater than file size({size}) for file {}",
                    absolute_path(file).display()
                ),
            )
        };
        // Opening a FIFO would block, while the Java header check sees its zero length.
        if !metadata.is_file() && size < H as u64 {
            return Err(short_header());
        }
        let input = File::open(file).map_err(|e| {
            if e.kind() == std::io::ErrorKind::PermissionDenied {
                readability_error(file, "File exists but is not readable")
            } else {
                error(
                    "picard.PicardException",
                    format!("IOException opening cluster binary file {}", file.display()),
                )
            }
        })?;
        if size < H as u64 {
            return Err(short_header());
        }
        let limit = i32::try_from(size).map_err(|_| {
            error(
                "java.lang.IllegalArgumentException",
                "Size exceeds Integer.MAX_VALUE",
            )
        })?;
        let mut buffer = Self {
            reader: BufReader::new(input),
            position: 0,
            limit,
        };
        let header = buffer.read_element()?;
        Ok((buffer, header))
    }

    pub(super) fn remaining(&self) -> i32 {
        self.limit - self.position
    }

    pub(super) fn read_element<const N: usize>(&mut self) -> JResult<[u8; N]> {
        // BinaryFileIterator.next() throws with no message if an element is incomplete.
        let exhausted = || exceptions::without_message("java.util.NoSuchElementException");
        if self.remaining() < N as i32 {
            return Err(exhausted());
        }
        let mut bytes = [0; N];
        self.reader
            .read_exact(&mut bytes)
            .map_err(|_| exhausted())?;
        self.position += N as i32;
        Ok(bytes)
    }

    fn skip_floats(&mut self, count: i32) -> JResult<()> {
        let new_position = self.position.wrapping_add(count.wrapping_mul(FLOAT_SIZE));
        if new_position > self.limit {
            return Err(error(
                "java.lang.IllegalArgumentException",
                format!("newPosition > limit: ({new_position} > {})", self.limit),
            ));
        }
        if new_position < 0 {
            return Err(error(
                "java.lang.IllegalArgumentException",
                format!("newPosition < 0: ({new_position} < 0)"),
            ));
        }
        self.reader
            .seek(SeekFrom::Start(new_position as u64))
            .map_err(|e| picard_error(e.to_string()))?;
        self.position = new_position;
        Ok(())
    }
}

#[derive(Debug)]
pub struct LocsFileReader {
    base: AbstractIlluminaPositionFileReader,
    bb_iterator: Option<BinaryInput>,
    num_clusters: i64,
    next_cluster: i32,
}

impl LocsFileReader {
    pub fn new(file: impl AsRef<Path>) -> JResult<Self> {
        Self::initialize(AbstractIlluminaPositionFileReader::new(file)?)
    }

    pub fn with_lane_and_tile(file: impl AsRef<Path>, lane: i32, tile: i32) -> JResult<Self> {
        Self::initialize(AbstractIlluminaPositionFileReader::with_lane_and_tile(
            file, lane, tile,
        ))
    }

    fn initialize(base: AbstractIlluminaPositionFileReader) -> JResult<Self> {
        let file = base.get_file();
        let (input, header) = BinaryInput::open::<HEADER_SIZE>(file)?;
        let first = i32::from_le_bytes(header[..4].try_into().unwrap());
        if first != 1 {
            return Err(error(
                "picard.PicardException",
                format!("First header byte of locs files should be 1 value found({first})"),
            ));
        }
        let version = f32::from_le_bytes(header[4..8].try_into().unwrap());
        if version != 1.0 {
            // Picard deliberately reports the first integer even on a version failure.
            return Err(error(
                "picard.PicardException",
                format!("First header byte of locs files should be 1.0 value found({first})"),
            ));
        }
        let num_clusters = u_int_to_long(i32::from_le_bytes(header[8..].try_into().unwrap()));
        let expected = num_clusters * 2;
        let actual = i64::from(input.remaining() / FLOAT_SIZE);
        // The count of complete floats is checked before any partial trailing float.
        if actual != expected {
            return Err(error(
                "picard.PicardException",
                format!(
                    "Expected {expected} elements in file but found {actual} elements! File({})",
                    absolute_path(file).display()
                ),
            ));
        }
        if input.remaining() % FLOAT_SIZE != 0 {
            let bytes = HEADER_SIZE as i64 + expected * i64::from(FLOAT_SIZE);
            return Err(error(
                "picard.PicardException",
                format!(
                    "Malformed file, expected {bytes} bytes in file, found {} bytes for file({})",
                    input.limit,
                    absolute_path(file).display()
                ),
            ));
        }
        Ok(Self {
            base,
            bb_iterator: Some(input),
            num_clusters,
            next_cluster: 0,
        })
    }

    pub fn close(&mut self) {
        self.bb_iterator = None;
    }

    pub fn skip_records(&mut self, num_to_skip: i32) -> JResult<()> {
        let input = self.bb_iterator.as_mut().ok_or_else(|| error(
            "java.lang.NullPointerException",
            r#"Cannot invoke "picard.illumina.parser.readers.BinaryFileIterator.skipElements(int)" because "this.bbIterator" is null"#,
        ))?;
        // Skipping changes only the byte position. hasNext still uses nextCluster.
        input.skip_floats(num_to_skip.wrapping_mul(2))
    }
}

impl PositionReader for LocsFileReader {
    fn unsafe_next_info(&mut self) -> Outcome<PositionInfo> {
        let input = self.bb_iterator.as_mut().ok_or_else(|| error(
            "java.lang.NullPointerException",
            r#"Cannot invoke "picard.illumina.parser.readers.BinaryFileIterator.next()" because "this.bbIterator" is null"#,
        ))?;
        let x = f32::from_le_bytes(input.read_element()?);
        let y = f32::from_le_bytes(input.read_element()?);
        self.next_cluster = self.next_cluster.wrapping_add(1);
        Ok(PositionInfo::new(
            x,
            y,
            self.base.get_lane(),
            self.base.get_tile(),
        )?)
    }

    fn make_exception_msg(&self) -> String {
        format!(
            "LocsFileReader(file={}, numClusters={}) ",
            absolute_path(self.base.get_file()).display(),
            self.num_clusters
        )
    }

    fn has_next(&mut self) -> Outcome<bool> {
        Ok(i64::from(self.next_cluster) < self.num_clusters)
    }
}
