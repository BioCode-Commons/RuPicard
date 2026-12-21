//! Java 17 boundary cases for HTSJDK FormatUtil's six fractional places.

/// Override only the ranges where the locked formatter and Java disagree.
/// Displayed text must not change the original numeric field.
pub fn override_double(value: f64) -> Option<String> {
    if value.abs() == 0.0000005 {
        // Java rounds the leading five in 5.0E-7 before removing the zero.
        return Some(
            if value.is_sign_negative() {
                "-0.000001"
            } else {
                "0.000001"
            }
            .into(),
        );
    }
    if value.abs() < 8589934592.0 || !value.is_finite() {
        return None;
    }
    // From 2^33 on the binary64 spacing exceeds one millionth. Expand
    // Java's significant digits, including its treatment of large integers.
    let s = rupicard_jdk::java::lang::double::toString(value.abs());
    let (digits, exp) = s.split_once('E')?;
    let places = exp.parse::<usize>().ok()?.checked_add(1)?;
    let mut text = digits.replace('.', "");
    if text.len() > places {
        text.insert(places, '.');
        while text.ends_with('0') {
            text.pop();
        }
        if text.ends_with('.') {
            text.pop();
        }
    } else {
        text.extend(std::iter::repeat_n('0', places - text.len()));
    }
    if value.is_sign_negative() {
        text.insert(0, '-');
    }
    Some(text)
}

#[cfg(test)]
mod tests {
    use super::override_double;

    #[test]
    fn first_millionth_and_java_large_decimal() {
        assert_eq!(override_double(-0.0000005).as_deref(), Some("-0.000001"));
        assert_eq!(override_double(0.0000005_f64.next_down()), None);
        assert_eq!(override_double(0.0000005_f64.next_up()), None);
        assert_eq!(
            override_double(4611686018427387904.0).as_deref(),
            Some("4611686018427387900")
        );
        assert_eq!(override_double(f64::INFINITY), None);
    }
}
