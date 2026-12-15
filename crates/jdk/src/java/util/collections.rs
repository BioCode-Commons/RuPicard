// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.Collections.shuffle(List, Random)`, as its Javadoc specifies: traverse the list
//! backwards from the last element up to the second, swapping each position `i - 1` with a
//! position chosen by `rnd.nextInt(i)` from the first element up to it. (A non-random-access list
//! is shuffled through an array, which gives the same order.)
//!
//! `Collections.shuffle(List)` without a `Random` uses a generator that is not seeded
//! reproducibly, so it has no deterministic equivalent.

#![allow(non_snake_case)]

use super::random::Random;

/// `Collections.shuffle(list, rnd)`.
pub fn shuffle<T>(list: &mut [T], rnd: &mut Random) {
    let mut i = list.len();
    while i > 1 {
        let j = match rnd.nextIntBounded(i as i32) {
            Ok(j) => j as usize,
            Err(_) => unreachable!("i > 1"),
        };
        list.swap(i - 1, j);
        i -= 1;
    }
}
