//! Port of `picard/sam/util/ReadNameParser.java` (owner: U-SAMUTIL).

use super::{physical_location::PhysicalLocation, physical_location_int::PhysicalLocationInt};
use ruhtsjdk::htsjdk::samtools::util::Log;
use rupicard_jdk::java::lang::{
    character, integer,
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use rupicard_jdk::java::util::regex::pattern::Pattern;

/// Read-name configuration shared by the location parser and optical duplicate finder.
/// Construction does not compile custom regular expressions.
#[derive(Debug, Clone)]
pub struct ReadNameParser {
    pub read_name_regex: Option<String>,
    pub warn_on_unmatched_names: bool,
    pub(crate) warning_source: &'static str,
    read_name_stored: Option<String>,
    physical_location_stored: PhysicalLocationInt,
    tmp_location_fields: [i32; 3],
    use_optimized_default_parsing: bool,
    read_name_pattern: Option<Pattern>,
    warned_about_regex_not_matching: bool,
}

impl Default for ReadNameParser {
    fn default() -> Self {
        Self::new()
    }
}

fn put(tokens: &mut [i32], i: usize, value: i32) -> JResult<()> {
    let len = tokens.len();
    let target = tokens.get_mut(i).ok_or_else(|| JavaException {
        class: "java.lang.ArrayIndexOutOfBoundsException",
        message: Some(format!("Index {i} out of bounds for length {len}").into()),
    })?;
    *target = value;
    Ok(())
}

#[allow(non_snake_case)]
impl ReadNameParser {
    pub const DEFAULT_READ_NAME_REGEX: &'static str =
        "<optimized capture of last three ':' separated fields as numeric values>";

    pub fn new() -> Self {
        Self::with_regex(Some(Self::DEFAULT_READ_NAME_REGEX))
    }
    pub fn with_regex(regex: Option<&str>) -> Self {
        Self::with_log(regex, false)
    }
    pub fn with_log(regex: Option<&str>, log: bool) -> Self {
        Self {
            read_name_regex: regex.map(str::to_owned),
            warn_on_unmatched_names: log,
            warning_source: "picard.sam.util.ReadNameParser",
            read_name_stored: None,
            physical_location_stored: PhysicalLocationInt::default(),
            tmp_location_fields: [0; 3],
            use_optimized_default_parsing: regex == Some(Self::DEFAULT_READ_NAME_REGEX),
            read_name_pattern: None,
            warned_about_regex_not_matching: false,
        }
    }

    fn readLocationInformation(
        &mut self,
        name: &str,
        loc: &mut dyn PhysicalLocation,
    ) -> JResult<bool> {
        let Some(regex) = self.read_name_regex.as_deref() else {
            return Ok(false);
        };

        // A single field starting with an ASCII letter fails before any
        // token or location is written. Keep the original first warning.
        if self.use_optimized_default_parsing
            && (self.warned_about_regex_not_matching || !self.warn_on_unmatched_names)
            && name.as_bytes().first().is_some_and(u8::is_ascii_alphabetic)
            && !name.as_bytes().contains(&b':')
        {
            return Ok(false);
        }

        let mut parse = || -> JResult<bool> {
            if self.use_optimized_default_parsing {
                let fields =
                    Self::getLastThreeFields(name, u16::from(b':'), &mut self.tmp_location_fields)?;
                if !matches!(fields, 5 | 7) {
                    return Ok(false);
                }
                loc.setTile(self.tmp_location_fields[0] as i16);
                loc.setX(self.tmp_location_fields[1]);
                loc.setY(self.tmp_location_fields[2]);
                return Ok(true);
            }

            let pattern = match &self.read_name_pattern {
                Some(pattern) => pattern,
                None => self.read_name_pattern.insert(Pattern::compile(regex)?),
            };
            let Some(groups) = pattern.matches(name)? else {
                return Ok(false);
            };
            // Matcher.group throws for a missing group but returns null for
            // a group that did not participate in this particular match.
            let number = |index: usize| {
                let group = groups.get(index).ok_or_else(|| JavaException {
                    class: "java.lang.IndexOutOfBoundsException",
                    message: Some(format!("No group {index}").into()),
                })?;
                integer::parseInt(group.as_ref())
            };
            // Each setter precedes the next lookup. A later failure leaves
            // the fields already written to the caller's location intact.
            loc.setTile(number(1)? as i16);
            loc.setX(number(2)?);
            loc.setY(number(3)?);
            Ok(true)
        };
        let result = parse();
        let cause = match &result {
            Ok(false) => None,
            Err(err) if err.class == "java.lang.NumberFormatException" => Some(err),
            _ => return result,
        };

        if self.warn_on_unmatched_names && !self.warned_about_regex_not_matching {
            let log = Log::getInstance(self.warning_source);
            if let Some(err) = cause {
                log.warnLazy(|| {
                    // The upstream warning appends the result of getMessage().
                    let message: &dyn std::fmt::Display = match &err.message {
                        Some(text) => text,
                        None => &"null",
                    };
                    format!(
                        "A field field parsed out of a read name was expected to contain an integer and did not. Read name: {name}. Cause: {message}"
                    )
                });
            } else {
                let prefix = if self.use_optimized_default_parsing {
                    "Default "
                } else {
                    ""
                };
                let hint = if self.use_optimized_default_parsing {
                    "You may need to specify a READ_NAME_REGEX in order to correctly identify optical duplicates."
                } else {
                    "Your regex may not be correct."
                };
                log.warnLazy(|| format!(
                    "{prefix}READ_NAME_REGEX '{regex}' did not match read name '{name}'.  {hint}  Note that this message will not be emitted again even if other read names do not match the regex."
                ));
            }
            self.warned_about_regex_not_matching = true;
        }
        Ok(false)
    }

    pub fn addLocationInformation(
        &mut self,
        name: &str,
        loc: &mut dyn PhysicalLocation,
    ) -> JResult<bool> {
        if self.read_name_stored.as_deref() == Some(name) {
            loc.setTile(self.physical_location_stored.getTile());
            loc.setX(self.physical_location_stored.getX());
            loc.setY(self.physical_location_stored.getY());
            return Ok(true);
        }

        if !self.readLocationInformation(name, loc)? {
            return Ok(false);
        }
        // Cache the values returned by the target, including any narrowing
        // performed by PhysicalLocationShort. A failed read never evicts them.
        name.clone_into(self.read_name_stored.get_or_insert_with(String::new));
        self.physical_location_stored.setX(loc.getX());
        self.physical_location_stored.setY(loc.getY());
        self.physical_location_stored.setTile(loc.getTile());
        Ok(true)
    }

    /// Picard walks from the last character toward the start. It updates
    /// the output as each field parses, retaining the suffix on exceptions.
    pub fn getLastThreeFields(name: &str, delim: u16, tokens: &mut [i32]) -> JResult<i32> {
        if name.is_ascii() {
            return Self::last_fields(name.as_bytes(), delim, tokens);
        }
        Self::last_fields(&name.encode_utf16().collect::<Vec<_>>(), delim, tokens)
    }

    // An ASCII byte is already a complete Java char. Share the reverse
    // scan so a failing field leaves exactly the same suffix in tokens.
    fn last_fields<T: Copy + Into<u16>>(
        units: &[T],
        delim: u16,
        tokens: &mut [i32],
    ) -> JResult<i32> {
        let mut end = units.len();
        let mut count = 0i32;
        for i in (0..end).rev() {
            if i == 0 || units[i].into() == delim {
                if count < 3 {
                    let start = if i == 0 { 0 } else { i + 1 };
                    let n = Self::parse_units(&units[start..end])?;
                    put(tokens, 2 - count as usize, n)?;
                    end = i;
                }
                count += 1;
            }
        }
        if count < 3 {
            for i in (0..3).rev() {
                put(tokens, i, -1)?;
            }
            return Ok(-1);
        }
        Ok(count)
    }

    pub fn rapidParseInt(input: &str) -> JResult<i32> {
        if input.is_ascii() {
            Self::parse_units(input.as_bytes())
        } else {
            Self::parse_units(&input.encode_utf16().collect::<Vec<_>>())
        }
    }

    fn parse_units<T: Copy + Into<u16>>(units: &[T]) -> JResult<i32> {
        let negative = units
            .first()
            .is_some_and(|c| (*c).into() == u16::from(b'-'));
        let mut digits = false;
        let mut n = 0_i32;
        for &ch in &units[usize::from(negative)..] {
            let ch = ch.into();
            if ch.wrapping_sub(48) > 9 && (ch < 128 || !character::isDigit(ch)) {
                break;
            }
            // Java uses Character.isDigit but subtracts ASCII '0' even
            // for digits from other scripts.
            n = n.wrapping_mul(10).wrapping_add(i32::from(ch) - 48);
            digits = true;
        }
        if !digits {
            let mut message = JStr::from("String '");
            message.push_jstr(&JStr::from_slice(
                &units.iter().copied().map(Into::into).collect::<Vec<_>>(),
            ));
            message.push_str("' did not start with a parsable number.");
            return Err(JavaException {
                class: "java.lang.NumberFormatException",
                message: Some(message),
            });
        }
        Ok(if negative { n.wrapping_neg() } else { n })
    }
}

#[cfg(test)]
mod tests {
    use super::super::physical_location_short::PhysicalLocationShort;
    use super::{PhysicalLocationInt, ReadNameParser as Parser};

    #[test]
    fn parse_backwards_keeps_partial_state() {
        let mut a = [55, 66, 77];
        let err = Parser::getLastThreeFields("a:b:+2:37:-3#2", 58, &mut a).unwrap_err();
        assert_eq!(err.class, "java.lang.NumberFormatException");
        assert_eq!(a, [55, 37, -3]);
        assert_eq!(Parser::getLastThreeFields("3:2", 58, &mut a).unwrap(), -1);
        assert_eq!(a, [-1; 3]);
        assert_eq!(
            Parser::getLastThreeFields(":M:R:8:9:10", 58, &mut a).unwrap(),
            5
        );
        assert_eq!(a, [8, 9, 10]);
    }

    #[test]
    fn ascii_scan_matches_utf16_including_partial_writes() {
        for name in [
            "",
            ":",
            "1:2",
            ":3:2:1",
            "a:b:-1:20:33#1",
            "a:b:+1:2:3",
            "x:1::2",
            "1:2:4294967295",
            "a:4:-:2",
        ] {
            for len in 0..=3 {
                let mut a = [99; 3];
                let mut b = a;
                let units: Vec<_> = name.encode_utf16().collect();
                let ascii = Parser::getLastThreeFields(name, 58, &mut a[..len]);
                let wide = Parser::last_fields(&units, 58, &mut b[..len]);
                assert_eq!(
                    ascii.map_err(|e| (e.class, e.message)),
                    wide.map_err(|e| (e.class, e.message))
                );
                assert_eq!(a, b);
            }
        }
    }

    #[test]
    fn java_digit_prefixes_and_overflow() {
        assert_eq!(Parser::rapidParseInt("-2147483648B").unwrap(), i32::MIN);
        assert_eq!(Parser::rapidParseInt("4294967295").unwrap(), -1);
        assert_eq!(Parser::rapidParseInt("\u{0661}").unwrap(), 0x661 - 48);
        assert!(Parser::rapidParseInt("+11").is_err());
    }

    #[test]
    fn only_successful_reads_replace_the_cached_target_coordinates() {
        let mut parser = Parser::new();
        let mut short = PhysicalLocationShort::default();
        let mut full = PhysicalLocationInt::default();
        let name = "instrument:3:65537:70000:-80000#0";
        assert!(parser.addLocationInformation(name, &mut short).unwrap());
        assert_eq!((short.tile, short.x, short.y), (1, 4464, -14464));
        short.x = 0;
        for bad in ["3:4:5", "a:b:c:1:2:3", "a:b:1:+2:3"] {
            assert!(!parser.addLocationInformation(bad, &mut full).unwrap());
            assert_eq!((full.tile, full.x, full.y), (-1, -1, -1));
        }
        assert!(!parser.warned_about_regex_not_matching);
        assert!(parser.addLocationInformation(name, &mut full).unwrap());
        assert_eq!((full.tile, full.x, full.y), (1, 4464, -14464));
        assert!(
            parser
                .addLocationInformation("a:b:c:d:4:5:6", &mut full)
                .unwrap()
        );
        assert!(parser.addLocationInformation(name, &mut full).unwrap());
        assert_eq!((full.tile, full.x, full.y), (1, 70000, -80000));
        assert!(parser.read_name_pattern.is_none());
    }

    #[test]
    fn disabled_and_invalid_patterns_do_not_warn_or_update_the_cache() {
        let mut loc = PhysicalLocationInt::default();
        let mut disabled = Parser::with_log(None, true);
        assert!(
            !disabled
                .addLocationInformation("a:b:1:2:3", &mut loc)
                .unwrap()
        );
        assert!(!disabled.warned_about_regex_not_matching);

        let mut invalid = Parser::with_log(Some("["), true);
        for _ in 0..2 {
            let err = invalid
                .addLocationInformation("a:b:1:2:3", &mut loc)
                .unwrap_err();
            assert_eq!(err.class, "java.util.regex.PatternSyntaxException");
            assert!(invalid.read_name_pattern.is_none());
            assert!(invalid.read_name_stored.is_none());
            assert!(!invalid.warned_about_regex_not_matching);
        }
        assert_eq!((loc.tile, loc.x, loc.y), (-1, -1, -1));
    }

    #[test]
    fn partial_writes_survive_numeric_failures_but_do_not_poison_the_cache() {
        let mut parser = Parser::with_log(Some("(.+):(.+):(.+)"), true);
        let mut loc = PhysicalLocationInt::default();
        let good = "+65535:-2:\u{0663}";
        assert!(parser.addLocationInformation(good, &mut loc).unwrap());
        assert_eq!((loc.tile, loc.x, loc.y), (-1, -2, 3));
        assert!(parser.read_name_pattern.is_some());
        assert!(
            !parser
                .addLocationInformation("7:8:2147483648", &mut loc)
                .unwrap()
        );
        assert_eq!((loc.tile, loc.x, loc.y), (7, 8, 3));
        assert!(parser.warned_about_regex_not_matching);
        assert!(!parser.addLocationInformation("no-match", &mut loc).unwrap());
        assert_eq!(parser.read_name_stored.as_deref(), Some(good));
        assert!(parser.addLocationInformation(good, &mut loc).unwrap());
        assert_eq!((loc.tile, loc.x, loc.y), (-1, -2, 3));
    }

    #[test]
    fn missing_optional_and_extra_groups_follow_matcher_semantics() {
        let mut loc = PhysicalLocationInt::default();
        let mut parser = Parser::with_log(Some("([0-9]+):([0-9]+)"), true);
        let err = parser.addLocationInformation("5:6", &mut loc).unwrap_err();
        assert_eq!(
            err.to_string(),
            "java.lang.IndexOutOfBoundsException: No group 3"
        );
        assert_eq!((loc.tile, loc.x, loc.y), (5, 6, -1));
        assert!(!parser.warned_about_regex_not_matching);
        let mut parser = Parser::with_regex(Some("([0-9]+):([0-9]+)?:([0-9]+)"));
        assert!(!parser.addLocationInformation("7::3", &mut loc).unwrap());
        assert_eq!((loc.tile, loc.x, loc.y), (7, 6, -1));
        let mut parser = Parser::with_regex(Some("(1)(2)(3)(4)"));
        assert!(!parser.addLocationInformation("X1234", &mut loc).unwrap());
        assert!(parser.addLocationInformation("1234", &mut loc).unwrap());
        assert_eq!((loc.tile, loc.x, loc.y), (1, 2, 3));
    }
}
