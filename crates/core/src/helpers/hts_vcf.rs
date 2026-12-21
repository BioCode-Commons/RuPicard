//! File and input error adapters for legacy VCF readers.
use super::hts_precheck::VcfBlocks;
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::{throwable, throwable_from};
use ruhtsjdk::htsjdk::{tribble::TribbleException, variant::vcf::VCFCodecError};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::runtime;
use std::borrow::Cow;
use std::error::Error;
use std::io;

/// Match RuHTSJDK VCFWriter's VCFEncoder.VCF_CHARSET (ISO-8859-1)
/// for final output written outside VCFWriter. Convert before indexing
/// or BGZF compression. SortingCollection spills still use UTF-8.
pub(crate) fn vcf_bytes(text: &str) -> Cow<'_, [u8]> {
    if text.is_ascii() {
        return Cow::Borrowed(text.as_bytes());
    }
    Cow::Owned(
        text.chars()
            .map(|c| u8::try_from(c).unwrap_or(b'?'))
            .collect(),
    )
}

pub(crate) fn file<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    field: &str,
) -> Result<JavaString, Fault> {
    match arguments::field_get(clp.ch, Target::Object(clp.carrier), class, field)? {
        Value::File(path) => Ok(path),
        v => Err(Fault::Internal(format!("{field} is {v:?}"))),
    }
}

// The unindexed Tribble path uses gzip even for a BGZF file. Header
// decoding can wrap the same I/O failure as a VCFCodecError. Match only
// observed decoder diagnostics. Tabix has its own reader and CRC policy.
fn gzip_exception(
    e: &(dyn Error + 'static),
    input: &JavaString,
) -> Option<(&'static str, &'static str)> {
    const TRAILER: &str = "corrupt gzip stream does not have a matching checksum";
    const SHORT: &str = "incomplete deflate stream";
    const DAMAGED: &str = "corrupt deflate stream";
    let diagnostic = if let Some(err) = e.downcast_ref::<io::Error>() {
        match err.kind() {
            io::ErrorKind::InvalidInput => err.to_string(),
            io::ErrorKind::UnexpectedEof if err.to_string() == SHORT => {
                return Some((
                    "java.io.EOFException",
                    "Unexpected end of ZLIB input stream",
                ));
            }
            _ => return None,
        }
    } else {
        let codec = e.downcast_ref::<VCFCodecError>()?;
        if codec.className() != "java.io.IOException" {
            return None;
        }
        codec.getMessage()?.to_owned()
    };
    match diagnostic.as_str() {
        TRAILER => Some(("java.util.zip.ZipException", "Corrupt GZIP trailer")),
        DAMAGED => {
            let mut file = std::fs::File::open(input.to_string_exact()?).ok()?;
            VcfBlocks::reserved_block_type(&mut file)
                .ok()?
                .then_some(("java.util.zip.ZipException", "invalid block type"))
        }
        _ => None,
    }
}

fn header_error<T: Transport>(ch: &mut Channel<T>, input: &JavaString, wrapped: Fault) -> Fault {
    let Fault::Thrown(ref cause) = wrapped else {
        return wrapped;
    };
    let uri = match runtime::hts_path_uri_string(ch, input) {
        Ok(Some(s)) => s,
        Ok(None) => return Fault::Internal("missing input URI".into()),
        Err(f) => return f,
    };
    let mut text = JavaString::of("Unable to parse header with error: ");
    if let Some(message) = cause.message() {
        text.0.extend_from_slice(&message.0);
    }
    text.0.extend(", for input source: ".encode_utf16());
    text.0.extend(uri.0);
    throwable(
        ch,
        "htsjdk.tribble.TribbleException$MalformedFeatureFile",
        Some(&text),
        Some(cause),
    )
}

// The whole-file Tribble iterator sets the input source on a codec exception.
// The library can instead carry it inside an I/O error from advancing the cursor.
pub(crate) fn read_error<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    error: io::Error,
) -> Fault {
    if input.to_string_lossy().ends_with(".vcf.gz") {
        let msg = error.to_string();
        if error.kind() == io::ErrorKind::UnexpectedEof
            && msg.starts_with("Premature end of file: ")
        {
            return throwable(
                ch,
                "htsjdk.samtools.FileTruncatedException",
                Some(&JavaString::of(&msg)),
                None,
            );
        }
        if msg.starts_with("GZIP ISIZE mismatch: ") {
            return throwable(
                ch,
                "htsjdk.samtools.SAMFormatException",
                Some(&JavaString::of("Did not inflate expected amount")),
                None,
            );
        }
    }
    const TRIBBLE: &str = "htsjdk.tribble.TribbleException";
    let mut cause: Option<&dyn Error> = Some(&error);
    let mut header = false;
    while let Some(e) = cause {
        if input.to_string_lossy().ends_with(".vcf.gz")
            && let Some((class, message)) = gzip_exception(e, input)
        {
            let zip = throwable(ch, class, Some(&JavaString::of(message)), None);
            let Fault::Thrown(zip) = zip else { return zip };
            let wrapped = throwable_from(ch, "htsjdk.samtools.util.RuntimeIOException", &zip);
            if header {
                return header_error(ch, input, wrapped);
            }
            return wrapped;
        }
        header |= e.downcast_ref::<TribbleException>().is_some_and(|t| {
            t.getClassName() == "htsjdk.tribble.TribbleException$MalformedFeatureFile"
                && t.getMessage()
                    .starts_with("Unable to parse header with error: ")
        });
        // InvalidHeader(String) itself adds the initial description.
        // TribbleIndexedFeatureReader.readHeader wraps this exception.
        if header
            && let Some(codec) = e.downcast_ref::<VCFCodecError>()
            && codec.className() == "htsjdk.tribble.TribbleException$InvalidHeader"
            && let Some(text) = codec
                .getMessage()
                .and_then(|s| s.strip_prefix("Your input file has a malformed header: "))
        {
            let cause = throwable(ch, codec.className(), Some(&JavaString::of(text)), None);
            return header_error(ch, input, cause);
        }
        if let Some(codec) = e.downcast_ref::<VCFCodecError>()
            && codec.className() == TRIBBLE
            && let Some(message) = codec.getMessage()
        {
            let uri = match runtime::hts_path_uri_string(ch, input) {
                Ok(Some(s)) => s,
                Ok(None) => return Fault::Internal("missing input URI".into()),
                Err(f) => return f,
            };
            let mut text = JavaString::of(&format!("{message}, for input source: "));
            text.0.extend(uri.0);
            return throwable(ch, TRIBBLE, Some(&text), None);
        }
        if let Some(t) = e.downcast_ref::<TribbleException>()
            && t.getClassName() == TRIBBLE
            && t.getCause().is_none()
        {
            return throwable(ch, TRIBBLE, Some(&JavaString::of(&t.getMessage())), None);
        }
        cause = match e.downcast_ref::<io::Error>().and_then(io::Error::get_ref) {
            Some(inner) => Some(inner),
            None => e.source(),
        };
    }
    Fault::Internal(format!("unmapped VCF read error: {error:?}"))
}

pub(crate) fn unmapped(e: impl std::fmt::Display) -> Fault {
    Fault::Internal(format!("unmapped VCF error: {e}"))
}

#[cfg(test)]
fn seek_score(count: i64, bases: i64, longest: i32, width: i32) -> f64 {
    let width = f64::from(width);
    width * (count as f64 / bases as f64) * (f64::from(longest) / width).ceil()
}

#[cfg(test)]
mod tests {
    use super::seek_score;

    #[test]
    fn seek_time_tie_and_neighbors() {
        assert!(seek_score(0, 0, 0, 2000).is_nan());
        assert!(seek_score(3, 79, 1, 2000) > 75.);
        assert_eq!(seek_score(3, 80, 1, 2000), 75.);
        assert!(seek_score(3, 81, 1, 2000) < 75.);
    }

    #[test]
    fn running_span_can_create_a_tie() {
        assert!(seek_score(3, 160, 2000, 2000) < 75.);
        assert_eq!(seek_score(3, 160, 2001, 2000), 75.);
    }
}
