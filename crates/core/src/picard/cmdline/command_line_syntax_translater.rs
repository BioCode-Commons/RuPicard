//! Port of `picard/cmdline/CommandLineSyntaxTranslater.java` (owner: S0C):
//! Picard's legacy `KEY=VALUE` syntax, its detection and its conversion.
//!
//! String handling works on UTF-16 units, as Java's does. `split("=", 2)`
//! is the Javadoc's definition for a one-character literal delimiter and a
//! positive limit: no match gives the string itself, else the parts before
//! and after the first match (oracle: rust-tests/s0c `translater.rs`).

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

/// `s.split(LEGACY_VALUE_SEPARATOR, 2)`.
fn split_pair(s: &JavaString) -> Vec<Vec<u16>> {
    let sep = units(LEGACY_VALUE_SEPARATOR);
    match index_of(s.units(), &sep, 0) {
        None => vec![s.units().to_vec()],
        Some(i) => vec![s.units()[..i].to_vec(), s.units()[i + sep.len()..].to_vec()],
    }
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
    for original in argv {
        let mut pair = split_pair(original);
        match pair.len() {
            1 => converted.push(original.clone()), // assume positional arg
            2 => {
                let mut value = pair.pop().unwrap_or_default();
                let key = pair.pop().unwrap_or_default();
                if key == units("EXTRA_ARGUMENT") {
                    value = replace(&value, "::", &format!("::{BARCLAY_LONG_OPTION_PREFIX}"));
                    value = replace(&value, LEGACY_VALUE_SEPARATOR, " ");
                }
                // "-" for every name: the CLP accepts a long name after it too
                let mut name = units(BARCLAY_SHORT_OPTION_PREFIX);
                name.extend_from_slice(&key);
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

    fn j(s: &str) -> JavaString {
        JavaString::of(s)
    }

    #[test]
    fn split_pair_follows_java_split_with_limit_two() {
        let p = |s: &str| {
            split_pair(&j(s))
                .iter()
                .map(|u| String::from_utf16(u).unwrap())
                .collect::<Vec<_>>()
        };
        assert_eq!(p("I=a.bam"), ["I", "a.bam"]);
        assert_eq!(p("I="), ["I", ""]);
        assert_eq!(p("=x"), ["", "x"]);
        assert_eq!(p("="), ["", ""]);
        assert_eq!(p("a=b=c"), ["a", "b=c"]);
        assert_eq!(p("plain"), ["plain"]);
        assert_eq!(p(""), [""]);
    }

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
