//! Port of `picard/cmdline/CommandLineSyntaxTranslater.java` (owner: S0C):
//! Picard's legacy `KEY=VALUE` syntax, its detection and its conversion,
//! in UTF-16 units as in Java.

use rupicard_jdk::java::lang::j_str::JStr;

use super::command_line_program::SYNTAX_TRANSITION_URL;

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

fn starts_with(s: &JStr, prefix: &str) -> bool {
    s.as_units().starts_with(&units(prefix))
}

fn contains(s: &JStr, needle: &str) -> bool {
    index_of(s.as_units(), &units(needle), 0).is_some()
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

#[derive(Clone, Copy, PartialEq, Eq)]
enum Syntax {
    Legacy,
    Modern,
    Mixed,
}

fn classify(argv: &[JStr]) -> Syntax {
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
        Syntax::Mixed
    } else if any_legacy {
        Syntax::Legacy
    } else {
        Syntax::Modern
    }
}

fn mixed_warning() -> String {
    format!(
        "!!!!!!Possible mixed (legacy and new style) arguments detected!!!!!!!\n\
             Assuming new-style arguments are intended. See: {SYNTAX_TRANSITION_URL}"
    )
}

pub struct CommandLineSyntaxTranslater;
#[allow(non_snake_case)]
impl CommandLineSyntaxTranslater {
    pub fn isLegacyPicardStyle(argv: &[JStr]) -> bool {
        let syntax = classify(argv);
        if syntax == Syntax::Mixed {
            crate::helpers::lifecycle::log(CLASS).warn([mixed_warning()]);
        }
        syntax == Syntax::Legacy
    }
    /// Match String.split("=", 2), including an empty value and later '=' signs.
    pub fn convertPicardStyleToPosixStyle(argv: &[JStr]) -> Vec<JStr> {
        let mut converted = Vec::with_capacity(2 * argv.len());
        for arg in argv {
            let Some(pos) = arg.as_units().iter().position(|&ch| ch == u16::from(b'=')) else {
                converted.push(arg.clone());
                continue;
            };
            let key = &arg.as_units()[..pos];
            let mut value = arg.as_units()[pos + 1..].to_vec();
            if key.iter().copied().eq("EXTRA_ARGUMENT".encode_utf16()) {
                value = replace(&value, "::", &format!("::{BARCLAY_LONG_OPTION_PREFIX}"));
                value = replace(&value, LEGACY_VALUE_SEPARATOR, " ");
            }
            let mut name = units(BARCLAY_SHORT_OPTION_PREFIX);
            name.extend_from_slice(key);
            converted.push(JStr::from_units(name));
            converted.push(JStr::from_units(value));
        }
        converted
    }
}
#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn preserve_empty_values_equals_and_nested_args() {
        let args = ["I=foo=bar", "O=", "position", "EXTRA_ARGUMENT=x=a::flag=b"].map(JStr::from);
        assert!(CommandLineSyntaxTranslater::isLegacyPicardStyle(&args));
        let values = CommandLineSyntaxTranslater::convertPicardStyleToPosixStyle(&args);
        let expected = [
            "-I",
            "foo=bar",
            "-O",
            "",
            "position",
            "-EXTRA_ARGUMENT",
            "x a::--flag b",
        ]
        .map(JStr::from);
        assert_eq!(values, expected);
        assert!(!CommandLineSyntaxTranslater::isLegacyPicardStyle(&[
            JStr::from("--INPUT"),
            JStr::from("a=b")
        ]));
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
