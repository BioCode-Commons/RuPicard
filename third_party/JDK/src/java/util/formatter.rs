//! The floating-point conversions of `java.util.Formatter` without flags and width, as
//! `java_behavior::decimal` gives them.
use java_behavior::decimal::{Flags, FormatSpec, format_double, format_float};

const fn plain(conversion: u8) -> FormatSpec {
    FormatSpec {
        conversion,
        precision: None,
        width: None,
        flags: Flags {
            left: false,
            plus: false,
            zero: false,
            group: false,
            space: false,
            paren: false,
        },
    }
}

/// `%f` of a `double`.
pub fn fixed(value: f64) -> String {
    let mut text = String::new();
    format_double(&plain(b'f'), value, &mut text).expect("a conversion without flags");
    text
}

/// `%f` of a `float`.
pub fn fixed_float(value: f32) -> String {
    let mut text = String::new();
    format_float(&plain(b'f'), value, &mut text).expect("a conversion without flags");
    text
}

/// `%g` of a `double`.
pub fn general(value: f64) -> String {
    let mut text = String::new();
    format_double(&plain(b'g'), value, &mut text).expect("a conversion without flags");
    text
}
