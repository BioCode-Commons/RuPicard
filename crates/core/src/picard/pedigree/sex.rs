//! Port of picard.pedigree.Sex.
#![allow(non_snake_case)]

use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use std::fmt;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum Sex {
    Male,
    Female,
    Unknown,
    NotReported,
}

impl Sex {
    pub const ALL: [Self; 4] = [Self::Male, Self::Female, Self::Unknown, Self::NotReported];

    const CODES: [(&'static str, i32); Self::ALL.len()] = [
        Self::initCode("M", 1),
        Self::initCode("F", 2),
        Self::initCode("U", -9),
        Self::initCode("N", -9),
    ];

    const fn initCode(symbol: &'static str, code: i32) -> (&'static str, i32) {
        (symbol, code)
    }

    pub const fn name(self) -> &'static str {
        match self {
            Self::Male => "Male",
            Self::Female => "Female",
            Self::Unknown => "Unknown",
            Self::NotReported => "NotReported",
        }
    }

    pub const fn toCode(self) -> i32 {
        Self::CODES[self as usize].1
    }

    pub const fn fromCode(code: i32) -> Self {
        if code == Self::Male.toCode() {
            Self::Male
        } else if code == Self::Female.toCode() {
            Self::Female
        } else {
            Self::Unknown
        }
    }

    pub const fn toSymbol(self) -> &'static str {
        Self::CODES[self as usize].0
    }

    pub fn fromString<'a>(sex_string: impl Into<Option<&'a str>>) -> NativeResult<Self> {
        let text = sex_string.into().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"String.equalsIgnoreCase(String)\" because \"sexString\" is null",
            )
        })?;
        // The Kelvin sign is the only non-ASCII character equal ignoring
        // case to a letter in one of these four names or symbols on JDK 17.
        let folded;
        let candidate = if text.contains('\u{212a}') {
            folded = text.replace('\u{212a}', "k");
            folded.as_str()
        } else {
            text
        };
        Self::ALL
            .into_iter()
            .find(|s| {
                candidate.eq_ignore_ascii_case(s.toSymbol())
                    || candidate.eq_ignore_ascii_case(s.name())
            })
            .ok_or_else(|| {
                exceptions::error(
                    "picard.PicardException",
                    format!("Unrecognized Sex string: {text}"),
                )
                .into()
            })
    }
}

impl fmt::Display for Sex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}
