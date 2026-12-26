//! Barclay 5.0.0 StrictBooleanConverter, used for optional Boolean operands.
pub struct StrictBooleanConverter;

impl StrictBooleanConverter {
    /// An unconvertible token is left for the next option or positional argument.
    pub fn convert(value: &str) -> Option<&'static str> {
        if value.eq_ignore_ascii_case("true") || value.eq_ignore_ascii_case("t") {
            Some("true")
        } else if value.eq_ignore_ascii_case("false")
            || value.eq_ignore_ascii_case("f")
            // String.equalsIgnoreCase also uppercases U+017F (long s) to S.
            || value.eq_ignore_ascii_case("falſe")
        {
            Some("false")
        } else {
            None
        }
    }
}
