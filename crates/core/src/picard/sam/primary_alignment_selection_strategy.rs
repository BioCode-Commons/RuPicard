//! Port of `picard/sam/PrimaryAlignmentSelectionStrategy.java` (owner: T20).
// See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::hits_for_insert::{HitsForInsert, argument, null};
use rupicard_jdk::java::lang::throwable::JResult;

pub trait PrimaryAlignmentSelectionStrategy {
    fn pickPrimaryAlignment(&mut self, hitsForInsert: Option<&mut HitsForInsert>) -> JResult<()>;
}

pub(super) fn require_hits<'a>(
    hits: Option<&'a mut HitsForInsert>,
    name: &str,
) -> JResult<&'a mut HitsForInsert> {
    let hits = hits.ok_or_else(|| {
        null(&format!(
            r#"Cannot invoke "picard.sam.HitsForInsert.numHits()" because "{name}" is null"#
        ))
    })?;
    if hits.numHits() == 0 {
        return Err(argument("No alignments to pick from"));
    }
    Ok(hits)
}

/// Keep only the selected ends aligned. The remaining entries must have null mates.
pub(super) fn stagger(hits: &mut HitsForInsert) {
    let first = hits.firstOfPairOrFragment.len();
    if first > 1 && hits.secondOfPair.len() > 1 {
        hits.secondOfPair
            .splice(1..1, std::iter::repeat_n(None, first - 1));
    }
}
