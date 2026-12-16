//! Port of `picard/cmdline/CommandLineSyntaxTranslater.java` (owner: S0C):
//! Picard's legacy `KEY=VALUE` syntax, its detection and its conversion.
//!
//! String handling works on UTF-16 units, as Java's does. `split` is the JDK's
//! (L1, L191). `startsWith`, `contains` and `replace` with fixed text are plain
//! steps in Rust (oracle: rust-tests/s0c `oracle.rs`).

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime::{self, Level};

use super::command_line_program::SYNTAX_TRANSITION_URL;
use crate::picard::picard_exception::throwable;

/// The class (its `Log` name).
pub const CLASS: &str = "picard.cmdline.CommandLineSyntaxTranslater";

const BARCLAY_SHORT_OPTION_PREFIX: &str = "-";
const BARCLAY_LONG_OPTION_PREFIX: &str = "--";
const LEGACY_VALUE_SEPARATOR: &str = "=";

// What one call of SPLIT gets. Stock splits one argument at a time; here the texts of a call, their
// parts and the answer are in the JVM's heap together (L339, L360). Besides its letters an argument
// takes about 160 bytes there, three Strings and an array, so this many of them 160 KiB.
const SPLIT_COUNT: usize = 1024;
// The letters are there three times, at most two bytes each: 192 KiB for this many bytes, which is what
// the response buffer has at the start. Both together are less than 512 KiB. A longer argument goes
// alone, as in stock. Linux takes none of more than 128 KiB.
const SPLIT_BYTES: usize = 64 << 10;

fn units(s: &str) -> Vec<u16> {
    s.encode_utf16().collect()
}

/// First index of `needle` in `s` at or after `from`.
fn index_of(s: &[u16], needle: &[u16], from: usize) -> Option<usize> {
    if needle.is_empty() || needle.len() > s.len() {
        return None;
    }
    (from..=s.len() - needle.len()).find(|&i| &s[i..i + needle.len()] == needle)
}

fn starts_with(s: &JavaString, prefix: &str) -> bool {
    s.units().starts_with(&units(prefix))
}

fn contains(s: &JavaString, needle: &str) -> bool {
    index_of(s.units(), &units(needle), 0).is_some()
}

/// `String.replace(CharSequence, CharSequence)`: every non-overlapping
/// occurrence, left to right.
fn replace(s: &[u16], target: &str, replacement: &str) -> Vec<u16> {
    let t = units(target);
    let r = units(replacement);
    let mut out = Vec::with_capacity(s.len());
    let mut at = 0;
    while let Some(i) = index_of(s, &t, at) {
        out.extend_from_slice(&s[at..i]);
        out.extend_from_slice(&r);
        at = i + t.len();
    }
    out.extend_from_slice(&s[at..]);
    out
}

/// `isLegacyPicardStyle(argv)`: true when some argument is `KEY=VALUE`
/// without a leading dash and none starts with a dash. With both, stock
/// warns through `Log` and answers false.
pub fn is_legacy_picard_style<T: Transport>(
    ch: &mut Channel<T>,
    argv: &[JavaString],
) -> Result<bool, Fault> {
    let any_legacy = argv.iter().any(|arg| {
        !starts_with(arg, BARCLAY_SHORT_OPTION_PREFIX)
            && !starts_with(arg, BARCLAY_LONG_OPTION_PREFIX)
            && contains(arg, LEGACY_VALUE_SEPARATOR)
    });
    if any_legacy
        && argv.iter().any(|arg| {
            starts_with(arg, BARCLAY_SHORT_OPTION_PREFIX)
                || starts_with(arg, BARCLAY_LONG_OPTION_PREFIX)
        })
    {
        let message = format!(
            "!!!!!!Possible mixed (legacy and new style) arguments detected!!!!!!!\n\
             Assuming new-style arguments are intended. See: {SYNTAX_TRANSITION_URL}"
        );
        runtime::log(ch, CLASS, Level::Warning, None, &[Value::str(&message)])?;
        return Ok(false);
    }
    Ok(any_legacy)
}

/// `convertPicardStyleToPosixStyle(argv)`: each `KEY=VALUE` becomes `-KEY`
/// and `VALUE`; anything without a separator stays as it is. The value of
/// `EXTRA_ARGUMENT` (CollectMultipleMetrics) gets `--` after each `::` and a
/// space for each separator.
pub fn convert_picard_style_to_posix_style<T: Transport>(
    ch: &mut Channel<T>,
    argv: &[JavaString],
) -> Result<Vec<JavaString>, Fault> {
    let mut converted = Vec::with_capacity(2 * argv.len());
    if argv.is_empty() {
        return Ok(converted);
    }
    // stock splits them one by one, and nothing happens in between
    let mut split = |some| runtime::split(ch, LEGACY_VALUE_SEPARATOR, 2, some);
    let mut pairs = Vec::with_capacity(argv.len());
    let (mut first, mut bytes) = (0, 0);
    for (i, arg) in argv.iter().enumerate() {
        let more = 2 * arg.units().len();
        if i > first && (i - first == SPLIT_COUNT || bytes + more > SPLIT_BYTES) {
            pairs.extend(split(&argv[first..i])?);
            (first, bytes) = (i, 0);
        }
        bytes += more;
    }
    pairs.extend(split(&argv[first..])?);
    for (original, mut pair) in argv.iter().zip(pairs) {
        match pair.len() {
            1 => converted.push(original.clone()), // assume positional arg
            2 => {
                let mut value = pair.pop().unwrap_or_default().0;
                let key = pair.pop().unwrap_or_default();
                if key.eq_str("EXTRA_ARGUMENT") {
                    value = replace(&value, "::", &format!("::{BARCLAY_LONG_OPTION_PREFIX}"));
                    value = replace(&value, LEGACY_VALUE_SEPARATOR, " ");
                }
                // "-" for every name: the CLP accepts a long name after it too
                let mut name = units(BARCLAY_SHORT_OPTION_PREFIX);
                name.extend_from_slice(key.units());
                converted.push(JavaString(name));
                converted.push(JavaString(value));
            }
            _ => {
                let mut m = units("Cannot convert this argument: ");
                m.extend_from_slice(original.units());
                return Err(throwable(
                    ch,
                    "java.lang.RuntimeException",
                    Some(&JavaString(m)),
                    None,
                ));
            }
        }
    }
    Ok(converted)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replace_is_non_overlapping_left_to_right() {
        let r = |s: &str, t: &str, x: &str| String::from_utf16(&replace(&units(s), t, x)).unwrap();
        assert_eq!(r("Tool::ARG=1", "::", "::--"), "Tool::--ARG=1");
        assert_eq!(r("::::", "::", "::--"), "::--::--");
        assert_eq!(r(":::", "::", "::--"), "::--:");
        assert_eq!(r("a=b=c", "=", " "), "a b c");
        assert_eq!(r("none", "=", " "), "none");
    }
}
