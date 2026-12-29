//! `java.text.DecimalFormat`. The conversions are those of `java_behavior::decimal`.
pub use java_behavior::decimal::{DecimalFormat, RoundingMode};

/// `new DecimalFormat(pattern)` for a pattern written in the source.
pub fn with_pattern(pattern: &'static str) -> DecimalFormat {
    DecimalFormat::from_pattern(pattern).expect("a valid pattern")
}

/// `format.format(value)`. Only `RoundingMode::Unnecessary` can fail, and no caller sets it.
pub fn format(format: &DecimalFormat, value: f64) -> String {
    let mut text = String::new();
    format
        .format_double(value, &mut text)
        .expect("a rounding mode which always gives a result");
    text
}
