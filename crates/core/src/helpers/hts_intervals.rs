//! Input of interval and feature files.
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::util::{IOUtil, Locatable},
    tribble::{
        AbstractFeatureReader, AsciiFeatureCodec, TribbleException,
        readers::{LineIteratorImpl, SynchronousLineReader, TabixReader},
    },
};
use std::io::{self, Read};

/// AbstractFeatureReader decompresses block-compressed feature streams even
/// when no side index is supplied. Do not infer compression from the first row.
fn open_features(input: &str) -> NativeResult<Box<dyn Read>> {
    if !IOUtil::hasBlockCompressedExtension(input) {
        return Ok(IOUtil::openFileForReading(input)?);
    }
    let stream = AbstractFeatureReader::openCompressedForReading(input);
    Ok(stream.map_err(|e| bad_header(input, e))?)
}

/// The factory of the readers loads a Tabix index beside the file, also if nobody makes a query.
/// So a damaged one ends the command.
fn load_index(path: &str) -> io::Result<()> {
    if AbstractFeatureReader::isTabix(path, None)? {
        TabixReader::new(path).map_err(|e| {
            if !exceptions::is_instance(&e, "java.io.IOException") {
                return e;
            }
            let message = "Unable to create BasicFeatureReader using feature file ";
            malformed(path, message.into(), e)
        })?;
    }
    Ok(())
}

/// The features of a file, as the iterator of `TribbleIndexedFeatureReader` returns them: it has
/// read the next one before it returns one, and it throws these exceptions. That reader opens the
/// file twice. Here it is opened once, so a pipe is read completely.
pub(crate) struct Features<'a, C: AsciiFeatureCodec> {
    /// The name in the messages.
    path: &'a str,
    codec: C,
    lines: LineIteratorImpl<SynchronousLineReader<Box<dyn Read>>>,
    next: Option<C::Record>,
}
impl<'a, C: AsciiFeatureCodec> Features<'a, C> {
    pub(crate) fn open(path: &'a str, mut codec: C) -> NativeResult<(Option<C::Header>, Self)> {
        load_index(path)?;
        let mut lines = LineIteratorImpl::new(SynchronousLineReader::new(open_features(path)?));
        let header = codec
            .readActualHeader(&mut lines)
            .map_err(|e| bad_header(path, e))?;
        let mut features = Self {
            path,
            codec,
            lines,
            next: None,
        };
        features.next = features.read(None)?;
        Ok((header, features))
    }

    /// `readNextRecord`, after the record `last`.
    fn read(&mut self, last: Option<&C::Record>) -> io::Result<Option<C::Record>> {
        let Self {
            path, codec, lines, ..
        } = self;
        let next = lines.find_map(|line| line.and_then(|line| codec.decodeLine(&line)).transpose());
        next.transpose().map_err(|mut e| {
            let inner = e
                .get_mut()
                .and_then(|e| e.downcast_mut::<TribbleException>());
            if let Some(inner) = inner {
                inner.setSource(Some(path));
                return e;
            }
            if !exceptions::is_instance(&e, "java.lang.NumberFormatException") {
                return e;
            }
            let place = match last {
                Some(last) => {
                    let contig = last.getContig().unwrap_or("null");
                    let (start, end) = (last.getStart(), last.getEnd());
                    format!("just after record at: {contig}:{start}-{end}")
                }
                None => "at the first record".into(),
            };
            let source = "LineIteratorImpl(SynchronousLineReader)";
            malformed(path, format!("Error parsing {source} {place}"), e)
        })
    }
}
impl<C: AsciiFeatureCodec> Iterator for Features<'_, C> {
    type Item = io::Result<C::Record>;
    fn next(&mut self) -> Option<Self::Item> {
        let feature = self.next.take()?;
        Some(self.read(Some(&feature)).map(|next| {
            self.next = next;
            feature
        }))
    }
}

/// What `readHeader` throws if the file cannot be decompressed or its header cannot be read.
fn bad_header(path: &str, cause: io::Error) -> io::Error {
    let exception = exceptions::of(&cause);
    let message = exception.getMessage().map(|text| text.to_string_lossy());
    let message = message.as_deref().unwrap_or("null");
    malformed(
        path,
        format!("Unable to parse header with error: {message}"),
        cause,
    )
}
fn malformed(path: &str, message: String, cause: io::Error) -> io::Error {
    io::Error::other(TribbleException::malformedFeatureFileWithCause(
        message, path, cause,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::uncaught::describe;
    use ruhtsjdk::htsjdk::tribble::{IntervalList::IntervalListCodec, bed::BEDCodec};
    use std::io::Write;

    #[test]
    fn damaged_lines_have_the_errors_of_tribble() {
        let path = std::env::temp_dir().join(format!("tribble-{}", std::process::id()));
        let path = path.to_str().unwrap();
        // The names of the features before the error, and the error.
        let read = |rows: &str| {
            std::fs::write(path, format!("@HD\tVN:1.6\n@SQ\tSN:1\tLN:9\n{rows}")).unwrap();
            let (_, features) = match Features::open(path, IntervalListCodec::new()) {
                Ok(open) => open,
                Err(e) => return (None, describe(&*e)),
            };
            let (mut names, mut error) = (String::new(), String::new());
            for feature in features {
                match feature {
                    Ok(feature) => names += feature.getName().unwrap(),
                    Err(e) => error += &describe(&e),
                }
            }
            (Some(names), error)
        };
        let good = "1\t1\t2\t+\ta\n1\t3\t4\t+\tb\n";
        assert_eq!(read(good), (Some("ab".into()), String::new()));
        let malformed = |text: &str, cause: &str| {
            let class = "htsjdk.tribble.TribbleException$MalformedFeatureFile";
            format!("{class}: {text}, for input source: {path}\nCaused by: java.lang.{cause}")
        };
        let number = |place: &str| {
            let text = format!("Error parsing LineIteratorImpl(SynchronousLineReader) {place}");
            malformed(&text, "NumberFormatException: For input string: \"x\"")
        };
        // The feature before the damaged line is lost, because the reader is one ahead. A line that
        // gives no feature is not the last one.
        let bad = "2\t1\t2\t+\tz\n1\tx\t2\t+\tc\n";
        let after = number("just after record at: 1:3-4");
        assert_eq!(read(&(good.to_owned() + bad)), (Some("a".into()), after));
        assert_eq!(read(bad), (None, number("at the first record")));
        let fields = "htsjdk.tribble.TribbleException: Invalid interval record contains 2 fields";
        let fields = format!("{fields}: 1\t1, for input source: {path}");
        assert_eq!(
            read(&(good.to_owned() + "1\t1\n")),
            (Some("a".into()), fields)
        );
        // Other exceptions pass as they are.
        let illegal = "java.lang.IllegalArgumentException: Invalid strand field: ?";
        assert_eq!(read("1\t1\t2\t?\ta\n"), (None, illegal.into()));
        let header = "Unable to parse header with error: For input string: \"x\"";
        let header = malformed(header, "NumberFormatException: For input string: \"x\"");
        assert_eq!(read("@SQ\tSN:2\tLN:x\n"), (None, header));
        std::fs::remove_file(path).unwrap();
    }

    /// The reader of the lines fills its buffer of 8192 characters before it gives the first one.
    #[test]
    fn a_cut_file_fails_in_the_round_of_java() {
        let path = std::env::temp_dir().join(format!("cut-{}.bed.gz", std::process::id()));
        let path = path.to_str().unwrap();
        // The number of features before the error, and the error.
        let read = |rows: usize| {
            let mut gzip = IOUtil::openFileForWriting(path).unwrap();
            for row in 0..rows {
                writeln!(gzip, "1\t{row}\t{}", row + 1).unwrap();
            }
            gzip.close().unwrap();
            let bytes = std::fs::read(path).unwrap();
            std::fs::write(path, &bytes[..bytes.len() - 9]).unwrap();
            match Features::open(path, BEDCodec::new()) {
                Ok((_, features)) => {
                    let mut count = 0;
                    let error = features
                        .map(|feature| feature.map(|_| count += 1))
                        .find_map(Result::err);
                    (Some(count), describe(&error.unwrap()))
                }
                Err(e) => (None, describe(&*e)),
            }
        };
        let end = "java.io.EOFException: Unexpected end of ZLIB input stream";
        let wrapped = format!("htsjdk.samtools.util.RuntimeIOException: {end}\nCaused by: {end}");
        let class = "htsjdk.tribble.TribbleException$MalformedFeatureFile";
        let text = "Unable to parse header with error";
        let header =
            format!("{class}: {text}: {end}, for input source: {path}\nCaused by: {wrapped}");
        assert_eq!(read(20), (None, header));
        let (count, error) = read(20_000);
        assert_eq!(error, wrapped);
        assert!(count.unwrap() > 15_000);
        // Without a complete gzip header there is no text at all.
        for (bytes, message, cause) in [
            (&b""[..], "null", "java.io.EOFException"),
            (
                b"1\t2\t3\n",
                "Not in GZIP format",
                "java.util.zip.ZipException: Not in GZIP format",
            ),
        ] {
            std::fs::write(path, bytes).unwrap();
            let error = describe(&*Features::open(path, BEDCodec::new()).err().unwrap());
            let expected =
                format!("{class}: {text}: {message}, for input source: {path}\nCaused by: {cause}");
            assert_eq!(error, expected);
        }
        std::fs::remove_file(path).unwrap();
    }
}
