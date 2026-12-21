//! Port of `picard/sam/util/RepresentativeReadIndexer.java` (owner: U-SAMUTIL).

/// The three Java fields are signed int values, including both file indices.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RepresentativeReadIndexer {
    pub read_index_in_file: i32,
    pub set_size: i32,
    pub representative_read_index_in_file: i32,
}

impl Default for RepresentativeReadIndexer {
    fn default() -> Self {
        Self {
            read_index_in_file: -1,
            set_size: -1,
            representative_read_index_in_file: -1,
        }
    }
}
