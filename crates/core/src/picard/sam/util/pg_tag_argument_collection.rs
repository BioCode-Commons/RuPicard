//! Port of `picard/sam/util/PGTagArgumentCollection.java` (owner: S0C).

#[allow(non_snake_case)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PGTagArgumentCollection {
    pub ADD_PG_TAG_TO_READS: bool,
}

impl Default for PGTagArgumentCollection {
    fn default() -> Self {
        Self {
            ADD_PG_TAG_TO_READS: true,
        }
    }
}
