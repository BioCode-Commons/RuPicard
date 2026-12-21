//! StringUtils operations used by Picard. Java char values are UTF-16 units.

pub fn is_empty(value: Option<&str>) -> bool {
    value.is_none_or(str::is_empty)
}

pub fn repeat(unit: u16, count: i32) -> Vec<u16> {
    vec![unit; count.max(0) as usize]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_includes_null_and_excludes_whitespace() {
        assert!(is_empty(None));
        assert!(is_empty(Some("")));
        assert!(!is_empty(Some(" ")));
    }

    #[test]
    fn repeating_a_unit_preserves_surrogates() {
        assert_eq!(repeat(0xd83d, 2), [0xd83d, 0xd83d]);
        assert!(repeat(65, 0).is_empty());
        assert!(repeat(65, -2).is_empty());
    }
}
