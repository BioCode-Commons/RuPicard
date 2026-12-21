//! Port of `picard/illumina/parser/readers/MMapBackedIteratorFactory.java` (owner: T33A).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::locs_file_reader::exception;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::cell::RefCell;
use std::fmt::{Debug, Write};
use std::fs::File;
use std::io::{BufReader, Read};
use std::ops::{Deref, DerefMut};
use std::path::{Path, PathBuf};
use std::rc::Rc;

/// Subsequent reads overwrite the same backing array. Retain a copy to keep a record.
pub type SharedByteBuffer = Rc<RefCell<ByteBuffer>>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ByteOrder {
    LittleEndian,
    BigEndian,
}

/// The state carried by the heap ByteBuffers returned by Picard. Their backing
/// arrays have a fixed length, even when a caller shortens the visible limit.
#[derive(Debug)]
pub struct ByteBuffer {
    bytes: Vec<u8>,
    position: i32,
    limit: i32,
    mark: Option<i32>,
    order: ByteOrder,
}

impl Deref for ByteBuffer {
    type Target = [u8];

    fn deref(&self) -> &Self::Target {
        self.array()
    }
}

impl DerefMut for ByteBuffer {
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.array_mut()
    }
}

fn check_position(position: i32, limit: i32) -> JResult<()> {
    if position > limit {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!("newPosition > limit: ({position} > {limit})"),
        ));
    }
    if position < 0 {
        return Err(exception(
            "java.lang.IllegalArgumentException",
            format!("newPosition < 0: ({position} < 0)"),
        ));
    }
    Ok(())
}

impl ByteBuffer {
    pub(crate) fn little_endian(bytes: Vec<u8>) -> Self {
        // Both header and payload lengths have passed the Java array checks.
        Self {
            limit: bytes.len() as i32,
            bytes,
            position: 0,
            mark: None,
            order: ByteOrder::LittleEndian,
        }
    }

    pub fn array(&self) -> &[u8] {
        &self.bytes
    }

    pub fn array_mut(&mut self) -> &mut [u8] {
        &mut self.bytes
    }

    pub fn capacity(&self) -> i32 {
        self.bytes.len() as i32
    }

    pub fn remaining(&self) -> i32 {
        self.limit - self.position
    }

    pub fn has_remaining(&self) -> bool {
        self.position < self.limit
    }

    pub fn order(&self) -> ByteOrder {
        self.order
    }

    pub fn set_order(&mut self, order: ByteOrder) {
        self.order = order;
    }

    pub fn position(&self) -> i32 {
        self.position
    }

    pub fn set_position(&mut self, position: i32) -> JResult<()> {
        check_position(position, self.limit)?;
        self.position = position;
        if self.mark.is_some_and(|m| m > position) {
            self.mark = None;
        }
        Ok(())
    }

    pub fn limit(&self) -> i32 {
        self.limit
    }

    pub fn set_limit(&mut self, limit: i32) -> JResult<()> {
        if limit > self.capacity() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("newLimit > capacity: ({limit} > {})", self.capacity()),
            ));
        }
        if limit < 0 {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                format!("newLimit < 0: ({limit} < 0)"),
            ));
        }
        self.limit = limit;
        if self.position > limit {
            self.set_position(limit)?;
        }
        Ok(())
    }

    pub fn mark(&mut self) {
        self.mark = Some(self.position);
    }

    pub fn reset(&mut self) -> JResult<()> {
        self.position = self
            .mark
            .ok_or_else(|| no_message("java.nio.InvalidMarkException"))?;
        Ok(())
    }

    pub fn rewind(&mut self) {
        self.position = 0;
        self.mark = None;
    }

    pub fn flip(&mut self) {
        self.limit = self.position;
        self.rewind();
    }

    pub fn clear(&mut self) {
        self.limit = self.capacity();
        self.rewind();
    }

    fn checked_index(&self, index: i32, width: i32) -> JResult<usize> {
        if index < 0 || index > self.limit - width {
            return Err(no_message("java.lang.IndexOutOfBoundsException"));
        }
        Ok(index as usize)
    }

    // Relative operations fail before the cursor moves. Absolute access uses
    // the same limit and reports IndexOutOfBoundsException.
    fn read_at<const N: usize>(&self, index: i32) -> JResult<[u8; N]> {
        let offset = self.checked_index(index, N as i32)?;
        let mut bytes = [0; N];
        bytes.copy_from_slice(&self.bytes[offset..offset + N]);
        if self.order == ByteOrder::BigEndian {
            bytes.reverse();
        }
        Ok(bytes)
    }
    fn read_next<const N: usize>(&mut self) -> JResult<[u8; N]> {
        if self.remaining() < N as i32 {
            return Err(no_message("java.nio.BufferUnderflowException"));
        }
        let value = self.read_at(self.position)?;
        self.position += N as i32;
        Ok(value)
    }
    fn write_at<const N: usize>(&mut self, index: i32, mut bytes: [u8; N]) -> JResult<()> {
        let offset = self.checked_index(index, N as i32)?;
        if self.order == ByteOrder::BigEndian {
            bytes.reverse();
        }
        self.bytes[offset..offset + N].copy_from_slice(&bytes);
        Ok(())
    }
    fn write_next<const N: usize>(&mut self, bytes: [u8; N]) -> JResult<()> {
        if self.remaining() < N as i32 {
            return Err(no_message("java.nio.BufferOverflowException"));
        }
        self.write_at(self.position, bytes)?;
        self.position += N as i32;
        Ok(())
    }

    pub fn get(&mut self) -> JResult<i8> {
        Ok(i8::from_le_bytes(self.read_next()?))
    }
    pub fn get_at(&self, index: i32) -> JResult<i8> {
        Ok(i8::from_le_bytes(self.read_at(index)?))
    }
    pub fn put(&mut self, value: i8) -> JResult<()> {
        self.write_next(value.to_le_bytes())
    }
    pub fn put_at(&mut self, index: i32, value: i8) -> JResult<()> {
        self.write_at(index, value.to_le_bytes())
    }

    pub fn get_short(&mut self) -> JResult<i16> {
        Ok(i16::from_le_bytes(self.read_next()?))
    }
    pub fn get_short_at(&self, index: i32) -> JResult<i16> {
        Ok(i16::from_le_bytes(self.read_at(index)?))
    }
    pub fn put_short(&mut self, value: i16) -> JResult<()> {
        self.write_next(value.to_le_bytes())
    }
    pub fn put_short_at(&mut self, index: i32, value: i16) -> JResult<()> {
        self.write_at(index, value.to_le_bytes())
    }

    pub fn get_char(&mut self) -> JResult<u16> {
        Ok(u16::from_le_bytes(self.read_next()?))
    }
    pub fn get_char_at(&self, index: i32) -> JResult<u16> {
        Ok(u16::from_le_bytes(self.read_at(index)?))
    }
    pub fn put_char(&mut self, value: u16) -> JResult<()> {
        self.write_next(value.to_le_bytes())
    }
    pub fn put_char_at(&mut self, index: i32, value: u16) -> JResult<()> {
        self.write_at(index, value.to_le_bytes())
    }

    pub fn get_int(&mut self) -> JResult<i32> {
        Ok(i32::from_le_bytes(self.read_next()?))
    }
    pub fn get_int_at(&self, index: i32) -> JResult<i32> {
        Ok(i32::from_le_bytes(self.read_at(index)?))
    }
    pub fn put_int(&mut self, value: i32) -> JResult<()> {
        self.write_next(value.to_le_bytes())
    }
    pub fn put_int_at(&mut self, index: i32, value: i32) -> JResult<()> {
        self.write_at(index, value.to_le_bytes())
    }

    pub fn get_long(&mut self) -> JResult<i64> {
        Ok(i64::from_le_bytes(self.read_next()?))
    }
    pub fn get_long_at(&self, index: i32) -> JResult<i64> {
        Ok(i64::from_le_bytes(self.read_at(index)?))
    }
    pub fn put_long(&mut self, value: i64) -> JResult<()> {
        self.write_next(value.to_le_bytes())
    }
    pub fn put_long_at(&mut self, index: i32, value: i64) -> JResult<()> {
        self.write_at(index, value.to_le_bytes())
    }

    pub fn get_float(&mut self) -> JResult<f32> {
        Ok(f32::from_le_bytes(self.read_next()?))
    }
    pub fn get_float_at(&self, index: i32) -> JResult<f32> {
        Ok(f32::from_le_bytes(self.read_at(index)?))
    }
    pub fn put_float(&mut self, value: f32) -> JResult<()> {
        self.write_next(value.to_le_bytes())
    }
    pub fn put_float_at(&mut self, index: i32, value: f32) -> JResult<()> {
        self.write_at(index, value.to_le_bytes())
    }

    pub fn get_double(&mut self) -> JResult<f64> {
        Ok(f64::from_le_bytes(self.read_next()?))
    }
    pub fn get_double_at(&self, index: i32) -> JResult<f64> {
        Ok(f64::from_le_bytes(self.read_at(index)?))
    }
    pub fn put_double(&mut self, value: f64) -> JResult<()> {
        self.write_next(value.to_le_bytes())
    }
    pub fn put_double_at(&mut self, index: i32, value: f64) -> JResult<()> {
        self.write_at(index, value.to_le_bytes())
    }
}

pub(crate) fn absolute_path(file: &Path) -> PathBuf {
    super::locs_file_reader::absolute_path(file)
}

pub(crate) fn require_file(file: Option<&Path>) -> JResult<&Path> {
    file.ok_or_else(|| {
        exception(
            "java.lang.IllegalArgumentException",
            "Cannot check readability of null file.",
        )
    })
}

/// Match java.io.File's Unix separator handling without resolving symlinks or dot segments.
pub(crate) fn file_path(file: &Path) -> PathBuf {
    let Some(name) = file.to_str() else {
        return file.to_owned();
    };
    if !name.ends_with('/') && !name.contains("//") {
        return file.to_owned();
    }
    let mut path = String::with_capacity(name.len());
    for ch in name.chars() {
        if ch != '/' || !path.ends_with('/') {
            path.push(ch);
        }
    }
    if path.len() > 1 && path.ends_with('/') {
        path.pop();
    }
    PathBuf::from(path)
}

fn readability_error(file: &Path, reason: &str, directory: bool) -> JavaException {
    let mut uri = String::from("file://");
    for &byte in absolute_path(file).as_os_str().as_encoded_bytes() {
        if byte.is_ascii_alphanumeric() || b"-_.!~*'();/:@&=+$,".contains(&byte) {
            uri.push(char::from(byte));
        } else {
            write!(uri, "%{byte:02X}").unwrap();
        }
    }
    if directory && !uri.ends_with('/') {
        uri.push('/');
    }
    exception("htsjdk.samtools.SAMException", format!("{reason}: {uri}"))
}

fn io_error(file: &Path) -> JavaException {
    exception(
        "picard.PicardException",
        format!("IOException opening cluster binary file {}", file.display()),
    )
}

fn no_message(class: &'static str) -> JavaException {
    JavaException {
        class,
        message: None,
    }
}

fn array_length(size: i32) -> JResult<usize> {
    if size >= i32::MAX - 1 {
        return Err(exception(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        ));
    }
    usize::try_from(size)
        .map_err(|_| exception("java.lang.NegativeArraySizeException", size.to_string()))
}

/// Java maps the whole file, exposing a fixed int-sized limit. Use bounded
/// buffered reads with the same byte positions, including the header.
#[derive(Debug)]
struct FileBuffer {
    input: BufReader<File>,
    position: i32,
    limit: i32,
}

impl FileBuffer {
    fn remaining(&self) -> i32 {
        self.limit - self.position
    }

    fn read_exact(&mut self, bytes: &mut [u8]) -> JResult<()> {
        if bytes.len() > self.remaining() as usize {
            return Err(no_message("java.nio.BufferUnderflowException"));
        }
        self.input
            .read_exact(bytes)
            .map_err(|_| no_message("java.nio.BufferUnderflowException"))?;
        self.position += bytes.len() as i32;
        Ok(())
    }

    fn read_number<const N: usize>(&mut self) -> JResult<[u8; N]> {
        let mut bytes = [0; N];
        self.read_exact(&mut bytes)?;
        Ok(bytes)
    }

    fn read_block(&mut self, output: &mut Vec<u8>, length: usize) -> JResult<()> {
        // Check the available bytes before materializing a caller-specified
        // width. A short final record leaves both position and data unchanged.
        if length > self.remaining() as usize {
            return Err(no_message("java.nio.BufferUnderflowException"));
        }
        if output.len() != length {
            output
                .try_reserve_exact(length.saturating_sub(output.len()))
                .map_err(|_| exception("java.lang.OutOfMemoryError", "Java heap space"))?;
            output.resize(length, 0);
        }
        self.read_exact(output)
    }
}

pub struct MMapBackedIteratorFactory;

impl MMapBackedIteratorFactory {
    pub fn get_integer_iterator(
        header_size: i32,
        file: impl AsRef<Path>,
    ) -> JResult<BinaryFileIterator<i32>> {
        let (header, file, buffer) = Self::open(header_size, file.as_ref())?;
        Ok(IntegerMMapIterator::create(header, file, buffer))
    }

    pub fn get_byte_iterator(
        header_size: i32,
        file: impl AsRef<Path>,
    ) -> JResult<BinaryFileIterator<i8>> {
        let (header, file, buffer) = Self::open(header_size, file.as_ref())?;
        Ok(ByteMMapIterator::create(header, file, buffer))
    }

    pub fn get_float_iterator(
        header_size: i32,
        file: impl AsRef<Path>,
    ) -> JResult<BinaryFileIterator<f32>> {
        let (header, file, buffer) = Self::open(header_size, file.as_ref())?;
        Ok(FloatMMapIterator::create(header, file, buffer))
    }

    pub fn get_long_iterator(
        header_size: i32,
        file: impl AsRef<Path>,
    ) -> JResult<BinaryFileIterator<i64>> {
        let (header, file, buffer) = Self::open(header_size, file.as_ref())?;
        Ok(LongMMapIterator::create(header, file, buffer))
    }

    pub fn get_byte_buffer_iterator(
        header_size: i32,
        element_size: i32,
        file: impl AsRef<Path>,
    ) -> JResult<BinaryFileIterator<SharedByteBuffer>> {
        let (header, file, buffer) = Self::open(header_size, file.as_ref())?;
        ByteBufferMMapIterator::create(header, file, element_size, buffer)
    }

    fn open(header_size: i32, file: &Path) -> JResult<(Vec<u8>, PathBuf, FileBuffer)> {
        let file = file_path(file);
        let input = Self::check_factory_vars(header_size, Some(&file))?;
        let mut buffer = Self::get_buffer(&file, input)?;
        let header = Self::get_header(&mut buffer, header_size)?;
        Ok((header, file, buffer))
    }

    fn check_factory_vars(header_size: i32, file: Option<&Path>) -> JResult<File> {
        let file = require_file(file)?;
        let path = if file.as_os_str().is_empty() {
            Path::new(".")
        } else {
            file
        };
        let metadata = path
            .metadata()
            .map_err(|_| readability_error(file, "Cannot read non-existent file", false))?;
        if metadata.is_dir() {
            return Err(readability_error(
                file,
                "Cannot read file because it is a directory",
                true,
            ));
        }
        let open_file = || {
            File::open(file).map_err(|error| {
                if error.kind() == std::io::ErrorKind::PermissionDenied {
                    readability_error(file, "File exists but is not readable", false)
                } else {
                    io_error(file)
                }
            })
        };
        // Check readability before the header for regular files. A FIFO must
        // pass the length check before opening it could block waiting for data.
        let input = metadata.is_file().then(open_file).transpose()?;
        if header_size < 0 {
            return Err(exception(
                "picard.PicardException",
                format!(
                    "Header size cannot be negative.  HeaderSize({header_size}) for file {}",
                    absolute_path(file).display(),
                ),
            ));
        }
        if header_size as u64 > metadata.len() {
            return Err(exception(
                "picard.PicardException",
                format!(
                    "Header size({header_size}) is greater than file size({}) for file {}",
                    metadata.len(),
                    absolute_path(file).display(),
                ),
            ));
        }
        match input {
            Some(input) => Ok(input),
            None => open_file(),
        }
    }

    fn get_buffer(file: &Path, input: File) -> JResult<FileBuffer> {
        let length = input.metadata().map_err(|_| io_error(file))?.len();
        let limit = i32::try_from(length).map_err(|_| {
            exception(
                "java.lang.IllegalArgumentException",
                "Size exceeds Integer.MAX_VALUE",
            )
        })?;
        Ok(FileBuffer {
            input: BufReader::new(input),
            position: 0,
            limit,
        })
    }

    fn get_header(buffer: &mut FileBuffer, header_size: i32) -> JResult<Vec<u8>> {
        let mut header = Vec::new();
        buffer.read_block(&mut header, array_length(header_size)?)?;
        Ok(header)
    }
}

trait Element<T>: Debug {
    fn get_element(&mut self, buffer: &mut FileBuffer) -> JResult<T>;
}

#[derive(Debug)]
struct MMapBackedIterator<T> {
    buffer: FileBuffer,
    decoder: Box<dyn Element<T>>,
}

impl<T> MMapBackedIterator<T> {
    fn create(
        header: Vec<u8>,
        file: PathBuf,
        size: i32,
        buffer: FileBuffer,
        decoder: impl Element<T> + 'static,
    ) -> BinaryFileIterator<T> {
        BinaryFileIterator::new(
            header,
            file,
            size,
            Self {
                buffer,
                decoder: Box::new(decoder),
            },
        )
    }

    fn has_next(&self, element_size: i32) -> bool {
        self.buffer.remaining() >= element_size
    }

    fn skip_elements(&mut self, count: i32, element_size: i32) -> JResult<()> {
        let offset = count.wrapping_mul(element_size);
        let position = self.buffer.position.wrapping_add(offset);
        check_position(position, self.buffer.limit)?;
        self.buffer
            .input
            .seek_relative(i64::from(position) - i64::from(self.buffer.position))
            .map_err(|error| exception("picard.PicardException", error.to_string()))?;
        self.buffer.position = position;
        Ok(())
    }

    fn get_element(&mut self) -> JResult<T> {
        self.decoder.get_element(&mut self.buffer)
    }

    fn iterator(owner: &mut BinaryFileIterator<T>) -> &mut BinaryFileIterator<T> {
        owner
    }
}

#[derive(Debug)]
struct IntegerMMapIterator;

impl IntegerMMapIterator {
    fn create(header: Vec<u8>, file: PathBuf, buffer: FileBuffer) -> BinaryFileIterator<i32> {
        MMapBackedIterator::create(header, file, 4, buffer, Self)
    }
}

impl Element<i32> for IntegerMMapIterator {
    fn get_element(&mut self, buffer: &mut FileBuffer) -> JResult<i32> {
        Ok(i32::from_le_bytes(buffer.read_number()?))
    }
}

#[derive(Debug)]
struct ByteMMapIterator;

impl ByteMMapIterator {
    fn create(header: Vec<u8>, file: PathBuf, buffer: FileBuffer) -> BinaryFileIterator<i8> {
        MMapBackedIterator::create(header, file, 1, buffer, Self)
    }
}

impl Element<i8> for ByteMMapIterator {
    fn get_element(&mut self, buffer: &mut FileBuffer) -> JResult<i8> {
        Ok(i8::from_le_bytes(buffer.read_number()?))
    }
}

#[derive(Debug)]
struct FloatMMapIterator;

impl FloatMMapIterator {
    fn create(header: Vec<u8>, file: PathBuf, buffer: FileBuffer) -> BinaryFileIterator<f32> {
        MMapBackedIterator::create(header, file, 4, buffer, Self)
    }
}

impl Element<f32> for FloatMMapIterator {
    fn get_element(&mut self, buffer: &mut FileBuffer) -> JResult<f32> {
        Ok(f32::from_le_bytes(buffer.read_number()?))
    }
}

#[derive(Debug)]
struct LongMMapIterator;

impl LongMMapIterator {
    fn create(header: Vec<u8>, file: PathBuf, buffer: FileBuffer) -> BinaryFileIterator<i64> {
        MMapBackedIterator::create(header, file, 8, buffer, Self)
    }
}

impl Element<i64> for LongMMapIterator {
    fn get_element(&mut self, buffer: &mut FileBuffer) -> JResult<i64> {
        Ok(i64::from_le_bytes(buffer.read_number()?))
    }
}

#[derive(Debug)]
struct ByteBufferMMapIterator {
    local_buffer: Option<SharedByteBuffer>,
    size: usize,
}

impl ByteBufferMMapIterator {
    fn create(
        header: Vec<u8>,
        file: PathBuf,
        element_size: i32,
        buffer: FileBuffer,
    ) -> JResult<BinaryFileIterator<SharedByteBuffer>> {
        let size = array_length(element_size)?;
        let decoder = Self {
            local_buffer: None,
            size,
        };
        Ok(MMapBackedIterator::create(
            header,
            file,
            element_size,
            buffer,
            decoder,
        ))
    }
}

impl Element<SharedByteBuffer> for ByteBufferMMapIterator {
    fn get_element(&mut self, buffer: &mut FileBuffer) -> JResult<SharedByteBuffer> {
        if let Some(shared) = &self.local_buffer {
            // Picard sets position(0) even if the mapped read then fails.
            // Writing the array bypasses the caller's limit and leaves the
            // position at zero, preserving byte order and any mark at zero.
            let mut local = shared.borrow_mut();
            local.set_position(0)?;
            buffer.read_exact(local.array_mut())?;
            return Ok(Rc::clone(shared));
        }
        // Materialize a requested width only once a complete record exists.
        let mut bytes = Vec::new();
        buffer.read_block(&mut bytes, self.size)?;
        let shared = Rc::new(RefCell::new(ByteBuffer::little_endian(bytes)));
        self.local_buffer = Some(Rc::clone(&shared));
        Ok(shared)
    }
}

#[derive(Debug)]
pub struct BinaryFileIterator<T> {
    file: PathBuf,
    file_size: i64,
    element_size: i32,
    header: Vec<u8>,
    mapped: MMapBackedIterator<T>,
}

impl<T> BinaryFileIterator<T> {
    fn new(
        header: Vec<u8>,
        file: PathBuf,
        element_size: i32,
        mapped: MMapBackedIterator<T>,
    ) -> Self {
        let file_size = i64::from(mapped.buffer.limit);
        Self {
            file,
            file_size,
            element_size,
            header,
            mapped,
        }
    }

    /// Each header request returns independent bytes in the file's little-endian order.
    pub fn get_header_bytes(&self) -> Vec<u8> {
        self.header.clone()
    }

    /// A fresh header has independent cursor state, byte order and storage.
    pub fn get_header_buffer(&self) -> ByteBuffer {
        ByteBuffer::little_endian(self.get_header_bytes())
    }

    pub fn assert_total_elements_equal(&self, expected: i64) -> JResult<()> {
        let count = self.get_elements_in_file()?;
        if count != expected {
            return Err(exception(
                "picard.PicardException",
                format!(
                    "Expected {expected} elements in file but found {count} elements! File({})",
                    absolute_path(&self.file).display(),
                ),
            ));
        }
        if self.get_extra_bytes()? != 0 {
            let bytes = self.header.len() as i64 + expected * i64::from(self.element_size);
            return Err(exception(
                "picard.PicardException",
                format!(
                    "Malformed file, expected {bytes} bytes in file, found {} bytes for file({})",
                    self.file_size,
                    absolute_path(&self.file).display(),
                ),
            ));
        }
        Ok(())
    }

    pub fn get_element_size(&self) -> i32 {
        self.element_size
    }

    pub fn get_extra_bytes(&self) -> JResult<i64> {
        Ok(self.file_size
            - self.header.len() as i64
            - self.get_elements_in_file()? * i64::from(self.element_size))
    }

    pub fn get_elements_in_file(&self) -> JResult<i64> {
        if self.element_size == 0 {
            return Err(exception("java.lang.ArithmeticException", "/ by zero"));
        }
        Ok((self.file_size - self.header.len() as i64) / i64::from(self.element_size))
    }

    pub fn get_file(&self) -> &Path {
        &self.file
    }

    /// Java Iterator.next reports exhaustion with an exception rather than Option.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<T> {
        if !self.has_next() {
            return Err(no_message("java.util.NoSuchElementException"));
        }
        self.get_element()
    }

    pub fn remove(&self) -> JResult<()> {
        Err(no_message("java.lang.UnsupportedOperationException"))
    }

    pub fn iterator(&mut self) -> &mut Self {
        MMapBackedIterator::iterator(self)
    }

    pub fn get_element(&mut self) -> JResult<T> {
        self.mapped.get_element()
    }

    pub fn skip_elements(&mut self, count: i32) -> JResult<()> {
        self.mapped.skip_elements(count, self.element_size)
    }

    pub fn has_next(&self) -> bool {
        self.mapped.has_next(self.element_size)
    }
}
