//! Port of `picard/illumina/parser/IlluminaTextIterator.java` (owner: T33A).
#![allow(non_snake_case)]

use super::illumina_file_map::IlluminaFileMap;
use crate::helpers::exceptions::{Outcome, raised};
use crate::helpers::paths::absolute_path;
use crate::picard::util::{
    abstract_input_parser::{Fields, InputParser, ParseError},
    basic_input_parser::BasicInputParser,
};
use rupicard_jdk::java::lang::throwable::ThrowableRef;
use std::path::{Path, PathBuf};

fn parser_error(error: ParseError) -> ThrowableRef {
    error.exception()
}

fn input_path(file: Option<&Path>) -> Outcome<String> {
    let path = file.ok_or_else(|| {
        raised(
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
        return Err(raised(
            "java.lang.NullPointerException",
            r#"Cannot invoke "java.nio.file.Path.toString()" because the return value of "java.nio.file.Path.getFileName()" is null"#,
        ));
    }
    let path = if path.as_os_str().is_empty() {
        &absolute_path(path)
    } else {
        path
    };
    Ok(path.to_string_lossy().into_owned())
}

/// BasicInputParser with the Java exceptions and gzip retry behavior shared
/// by the two Illumina text readers.
pub(super) struct TextRows {
    text_iterator: BasicInputParser,
    gzip_error: Option<ThrowableRef>,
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
    ) -> Outcome<Self> {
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
    fn read_error(&mut self, error: ParseError) -> ThrowableRef {
        let bad_gzip = matches!(&error, ParseError::Read(path, cause)
            if cause.kind() == std::io::ErrorKind::InvalidInput
            && ruhtsjdk::htsjdk::samtools::util::IOUtil::hasGzipFileExtension(path));
        let thrown = parser_error(error);
        if bad_gzip {
            self.gzip_error = Some(thrown.clone());
        }
        thrown
    }

    pub(super) fn has_next(&mut self) -> Outcome<bool> {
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

    pub(super) fn next_fields(&mut self) -> Outcome<Fields> {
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
    files: IlluminaFileMap,
    grouped: bool,
    parser: Option<TextRows>,
}

fn first_tile(files: &IlluminaFileMap) -> Outcome<i32> {
    files
        .keys()
        .next()
        .map(|key| **key)
        .ok_or_else(|| parser_error(ParseError::Exhausted))
}

impl IlluminaTextIterator {
    pub fn new(lane: i32, files: IlluminaFileMap) -> Outcome<Self> {
        let current_tile = first_tile(&files)?;
        Ok(Self {
            lane,
            current_tile,
            files,
            grouped: true,
            parser: None,
        })
    }

    pub fn with_grouping(lane: i32, files: IlluminaFileMap, grouped: bool) -> Outcome<Self> {
        let mut it = Self::new(lane, files)?;
        it.grouped = grouped;
        it.current_tile = first_tile(&it.files)?;
        Ok(it)
    }

    pub fn seekToTile(&mut self, tile: i32) -> Outcome {
        if let Some(p) = &mut self.parser {
            p.close();
        }
        self.current_tile = tile;
        self.initializeParser()
    }

    #[doc(hidden)]
    pub fn initializeParser(&mut self) -> Outcome {
        let subset = self.files.getFilesStartingAt(self.current_tile);
        let paths = subset
            .iter()
            .map(|file| file.as_deref().map(PathBuf::as_path));
        // A failed assignment after seek leaves the closed old parser in place.
        self.parser = Some(TextRows::files(self.grouped, paths)?);
        Ok(())
    }

    fn parser(&mut self) -> Outcome<&mut TextRows> {
        if self.parser.is_none() {
            self.initializeParser()?;
        }
        Ok(self.parser.as_mut().expect("initializeParser succeeded"))
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Outcome<Fields> {
        if !self.hasNext()? {
            return Err(parser_error(ParseError::Exhausted));
        }
        self.parser()?.next_fields()
    }

    pub fn remove(&self) -> Outcome {
        Err(raised(
            "java.lang.UnsupportedOperationException",
            "Remove is not supported by IlluminaTextIterator",
        ))
    }

    pub fn hasNext(&mut self) -> Outcome<bool> {
        self.parser()?.has_next()
    }

    pub fn getLane(&self) -> i32 {
        self.lane
    }

    pub fn getCurrentFilename(&mut self) -> Outcome<&str> {
        Ok(self.parser()?.text_iterator.getFileName())
    }

    pub fn validateLane(&self, lane: i32) -> Outcome {
        if lane != self.getLane() {
            return Err(raised(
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
    use crate::picard::illumina::parser::illumina_file_map::integer;
    use std::io::Cursor;

    #[test]
    fn open_is_deferred() {
        let mut files = IlluminaFileMap::new();
        files.insert(integer(7), None);
        let mut it = IlluminaTextIterator::new(i32::MIN, files).unwrap();
        assert_eq!(it.getLane(), i32::MIN);
        assert_eq!(
            it.validateLane(1).unwrap_err().class(),
            "picard.PicardException"
        );
        assert_eq!(
            it.hasNext().unwrap_err().class(),
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn failed_seek_preserves_the_closed_parser_and_its_pending_row() {
        let mut files = IlluminaFileMap::new();
        files.insert(integer(1), None);
        let mut it = IlluminaTextIterator::with_grouping(1, files, false).unwrap();
        it.parser = Some(TextRows::from_parser(
            BasicInputParser::streams(false, vec![Box::new(Cursor::new(b"Q\tY\tX\n"))]).unwrap(),
        ));
        assert!(it.hasNext().unwrap());
        assert_eq!(
            it.seekToTile(2).unwrap_err().class(),
            "java.lang.IllegalArgumentException"
        );
        assert!(it.hasNext().unwrap());
        assert_eq!(it.next().unwrap_err().class(), "picard.PicardException");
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
            let cause = err.getCause().unwrap();
            assert_eq!(cause.class(), "htsjdk.samtools.util.RuntimeIOException");
            for _ in 0..2 {
                match rows.has_next() {
                    Ok(more) => assert!(more && pending),
                    Err(again) => assert!(again.ptr_eq(&err) && !pending),
                }
                assert!(rows.next_fields().unwrap_err().ptr_eq(&err));
            }
        }
    }
}
