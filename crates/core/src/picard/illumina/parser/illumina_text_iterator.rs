//! Port of `picard/illumina/parser/IlluminaTextIterator.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    cycle_illumina_file_map::FileMapRef,
    per_tile_parser::{JResult, JavaException, null},
};
use crate::picard::util::{
    abstract_input_parser::{Fields, InputParser, ParseError},
    basic_input_parser::BasicInputParser,
};
use std::path::{Path, PathBuf};

fn exception(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}

fn parser_error(error: ParseError) -> JavaException {
    match error {
        ParseError::Open(path, _) => exception(
            "htsjdk.samtools.SAMException",
            format!("Error opening file: {path}"),
        ),
        ParseError::Exhausted => JavaException {
            class: "java.util.NoSuchElementException",
            message: None,
        },
        ParseError::Wide { .. } | ParseError::Read(..) => {
            exception("picard.PicardException", error.to_string())
        }
        ParseError::AlreadyIterating => {
            exception("java.lang.IllegalStateException", error.to_string())
        }
        ParseError::NegativeWidth(_) => {
            exception("java.lang.NegativeArraySizeException", error.to_string())
        }
        ParseError::EmptyInputs => {
            exception("java.lang.IllegalArgumentException", error.to_string())
        }
        ParseError::Remove => {
            exception("java.lang.UnsupportedOperationException", error.to_string())
        }
    }
}

fn input_path(file: Option<&Path>) -> JResult<String> {
    let path = file.ok_or_else(|| {
        exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "java.nio.file.Path.getFileName()" because "path" is null"#,
        )
    })?;
    // IOUtil checks the extension before opening the path. The Unix root
    // has no file name. The empty File path resolves to the working directory.
    if !path.as_os_str().is_empty()
        && path
            .as_os_str()
            .as_encoded_bytes()
            .iter()
            .all(|&b| b == b'/')
    {
        return Err(exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "java.nio.file.Path.toString()" because the return value of "java.nio.file.Path.getFileName()" is null"#,
        ));
    }
    let path = if path.as_os_str().is_empty() {
        std::env::current_dir()
            .map_err(|_| exception("htsjdk.samtools.SAMException", "Error opening file: "))?
            .to_string_lossy()
            .into_owned()
    } else {
        path.to_string_lossy().into_owned()
    };

    Ok(path)
}

/// BasicInputParser with the Java exceptions and gzip retry behavior shared
/// by the two Illumina text readers.
pub(super) struct TextRows {
    text_iterator: BasicInputParser,
    gzip_error: Option<JavaException>,
}

impl TextRows {
    pub(super) fn from_parser(text_iterator: BasicInputParser) -> Self {
        Self {
            text_iterator,
            gzip_error: None,
        }
    }

    pub(super) fn files<'a>(
        grouped: bool,
        files: impl IntoIterator<Item = Option<&'a Path>>,
    ) -> JResult<Self> {
        let mut paths = Vec::new();
        for file in files {
            match input_path(file) {
                Ok(path) => paths.push(path),
                Err(error) => {
                    // Java opens files left to right. A bad earlier path takes
                    // precedence over a later null file or root directory.
                    if !paths.is_empty() {
                        BasicInputParser::files(grouped, &paths).map_err(parser_error)?;
                    }
                    return Err(error);
                }
            }
        }
        BasicInputParser::files(grouped, &paths)
            .map(Self::from_parser)
            .map_err(parser_error)
    }

    // A corrupt trailer leaves the JDK gzip stream in a failed state. The
    // pinned Rust decoder reports InvalidInput once and then signals EOF.
    // Keep the failure on reads, without losing the parser's pending row.
    fn read_error(&mut self, error: ParseError) -> JavaException {
        let bad_gzip = matches!(&error, ParseError::Read(path, cause)
            if cause.kind() == std::io::ErrorKind::InvalidInput
            && ruhtsjdk::htsjdk::samtools::util::IOUtil::hasGzipFileExtension(path));
        let thrown = parser_error(error);
        if bad_gzip {
            self.gzip_error = Some(thrown.clone());
        }
        thrown
    }

    pub(super) fn has_next(&mut self) -> JResult<bool> {
        if let Some(error) = &self.gzip_error {
            // Java's hasNext() can still observe a previously prefetched row.
            if self.text_iterator.peek().is_some() {
                return Ok(true);
            }
            return Err(error.clone());
        }
        self.text_iterator
            .has_next()
            .map_err(|e| self.read_error(e))
    }

    pub(super) fn next_fields(&mut self) -> JResult<Fields> {
        if let Some(error) = &self.gzip_error {
            return Err(error.clone());
        }
        self.text_iterator
            .next_fields()
            .map_err(|e| self.read_error(e))
    }

    pub(super) fn close(&mut self) {
        self.text_iterator.close();
    }
}

pub struct IlluminaTextIterator {
    lane: i32,
    current_tile: i32,
    files: FileMapRef,
    grouped: bool,
    parser: Option<TextRows>,
}

fn first_tile(files: &FileMapRef) -> JResult<i32> {
    files
        .borrow()
        .keys()
        .next()
        .map(|key| **key)
        .ok_or_else(|| parser_error(ParseError::Exhausted))
}

impl IlluminaTextIterator {
    pub fn new(lane: i32, files: Option<FileMapRef>) -> JResult<Self> {
        let files = files.ok_or_else(|| null(r#"Cannot invoke "picard.illumina.parser.IlluminaFileMap.firstKey()" because "files" is null"#))?;
        let current_tile = first_tile(&files)?;
        Ok(Self {
            lane,
            current_tile,
            files,
            grouped: true,
            parser: None,
        })
    }

    pub fn with_grouping(lane: i32, files: Option<FileMapRef>, grouped: bool) -> JResult<Self> {
        let mut it = Self::new(lane, files)?;
        it.grouped = grouped;
        it.current_tile = first_tile(&it.files)?;
        Ok(it)
    }

    pub fn seekToTile(&mut self, tile: i32) -> JResult<()> {
        if let Some(p) = &mut self.parser {
            p.close();
        }
        self.current_tile = tile;
        self.initializeParser()
    }

    #[doc(hidden)]
    pub fn initializeParser(&mut self) -> JResult<()> {
        let subset = self.files.borrow().getFilesStartingAt(self.current_tile);
        let paths = subset
            .iter()
            .map(|file| file.as_deref().map(PathBuf::as_path));
        // A failed assignment after seek leaves the closed old parser in place.
        self.parser = Some(TextRows::files(self.grouped, paths)?);
        Ok(())
    }

    fn parser(&mut self) -> JResult<&mut TextRows> {
        if self.parser.is_none() {
            self.initializeParser()?;
        }
        Ok(self.parser.as_mut().expect("initializeParser succeeded"))
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<Fields> {
        if !self.hasNext()? {
            return Err(parser_error(ParseError::Exhausted));
        }
        self.parser()?.next_fields()
    }

    pub fn remove(&self) -> JResult<()> {
        Err(exception(
            "java.lang.UnsupportedOperationException",
            "Remove is not supported by IlluminaTextIterator",
        ))
    }

    pub fn hasNext(&mut self) -> JResult<bool> {
        self.parser()?.has_next()
    }

    pub fn getLane(&self) -> i32 {
        self.lane
    }

    pub fn getCurrentFilename(&mut self) -> JResult<&str> {
        Ok(self.parser()?.text_iterator.getFileName())
    }

    pub fn validateLane(&self, lane: i32) -> JResult<()> {
        if lane != self.getLane() {
            return Err(exception(
                "picard.PicardException",
                format!("Lane number mismatch: {lane} != {}", self.getLane()),
            ));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::illumina::parser::illumina_file_map::{IlluminaFileMap, integer};
    use std::{cell::RefCell, io::Cursor, rc::Rc};

    #[test]
    fn map_is_shared_and_open_is_deferred() {
        let files = Rc::new(RefCell::new(IlluminaFileMap::new()));
        files.borrow_mut().insert(integer(7), None);
        let mut it = IlluminaTextIterator::new(i32::MIN, Some(files.clone())).unwrap();
        assert_eq!(it.getLane(), i32::MIN);
        assert_eq!(
            it.validateLane(1).unwrap_err().class,
            "picard.PicardException"
        );
        assert_eq!(
            it.hasNext().unwrap_err().class,
            "java.lang.NullPointerException"
        );
        files.borrow_mut().clear();
        assert_eq!(
            it.getCurrentFilename().unwrap_err().class,
            "java.lang.IllegalArgumentException"
        );
    }

    #[test]
    fn failed_seek_preserves_the_closed_parser_and_its_pending_row() {
        let files = Rc::new(RefCell::new(IlluminaFileMap::new()));
        files.borrow_mut().insert(integer(1), None);
        let mut it = IlluminaTextIterator::with_grouping(1, Some(files), false).unwrap();
        it.parser = Some(TextRows::from_parser(
            BasicInputParser::streams(false, vec![Box::new(Cursor::new(b"Q\tY\tX\n"))]).unwrap(),
        ));
        assert!(it.hasNext().unwrap());
        assert_eq!(
            it.seekToTile(2).unwrap_err().class,
            "java.lang.IllegalArgumentException"
        );
        assert!(it.hasNext().unwrap());
        assert_eq!(it.next().unwrap_err().class, "picard.PicardException");
    }

    #[test]
    fn a_failed_gzip_lookahead_keeps_the_pending_row() {
        for pending in [false, true] {
            let mut rows = TextRows::from_parser(
                BasicInputParser::streams(false, vec![Box::new(Cursor::new(b"AA Y GG\n"))])
                    .unwrap(),
            );
            if pending {
                assert!(rows.has_next().unwrap());
            }
            let err = rows.read_error(ParseError::Read(
                "input.txt.gz".to_owned(),
                std::io::ErrorKind::InvalidInput.into(),
            ));
            for _ in 0..2 {
                assert_eq!(
                    rows.has_next(),
                    if pending { Ok(true) } else { Err(err.clone()) }
                );
                assert_eq!(rows.next_fields().unwrap_err(), err);
            }
        }
    }
}
