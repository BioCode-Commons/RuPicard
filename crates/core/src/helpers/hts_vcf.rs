#[cfg(test)]
fn seek_score(count: i64, bases: i64, longest: i32, width: i32) -> f64 {
    let width = f64::from(width);
    width * (count as f64 / bases as f64) * (f64::from(longest) / width).ceil()
}

#[cfg(test)]
mod tests {
    use super::seek_score;

    #[test]
    fn seek_time_tie_and_neighbors() {
        assert!(seek_score(0, 0, 0, 2000).is_nan());
        assert!(seek_score(3, 79, 1, 2000) > 75.);
        assert_eq!(seek_score(3, 80, 1, 2000), 75.);
        assert!(seek_score(3, 81, 1, 2000) < 75.);
    }

    #[test]
    fn running_span_can_create_a_tie() {
        assert!(seek_score(3, 160, 2000, 2000) < 75.);
        assert_eq!(seek_score(3, 160, 2001, 2000), 75.);
    }
}
