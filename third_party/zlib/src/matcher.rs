//! Incremental LZ77 parsing for the gzip streams written by the BFQ converter.
//! A failed conversion exposes just the bits emitted by completed blocks.
//! The search order and symbol counts therefore matter even for readers that
//! only compare decompressed bytes.
//!
//! Java compresses with zlib. This file follows the algorithm and the tables of deflate.c in zlib
//! 1.3.1. It is an altered version, written in Rust, and not the original software. Its notice is
//! in ../LICENSE.

use super::huffman::{Bits, Token};

const HISTORY: usize = 1 << 15;
const MIN_LEN: usize = 3;
const MAX_LEN: usize = 258;
const LOOKAHEAD: usize = MAX_LEN + MIN_LEN + 1;
const MAX_DISTANCE: usize = HISTORY - LOOKAHEAD;
/// Two histories, and what a word reaches behind the last of their bytes.
const WINDOW: usize = 2 * HISTORY + 256 + 8;
const BLOCK_TOKENS: usize = (1 << 14) - 1;

struct Search {
    good: usize,
    lazy: usize,
    nice: usize,
    depth: usize,
    fast: bool,
}

impl Search {
    fn for_level(level: u8) -> Self {
        // Levels 1–3 use the lazy limit as the largest match for which to
        // index intermediate positions. Levels 4–9 defer a choice by one byte.
        let (good, lazy, nice, depth) = match level {
            1 => (4, 4, 8, 4),
            2 => (4, 5, 16, 8),
            3 => (4, 6, 32, 32),
            4 => (4, 4, 16, 16),
            5 => (8, 16, 32, 32),
            6 => (8, 16, 128, 128),
            7 => (8, 32, 128, 256),
            8 => (32, 128, 258, 1024),
            9 => (32, 258, 258, 4096),
            _ => panic!("match search requires compression level 1 through 9"),
        };
        Self {
            good,
            lazy,
            nice,
            depth,
            fast: level <= 3,
        }
    }
}

#[derive(Clone, Copy)]
struct Choice {
    len: usize,
    distance: u16,
}

impl Choice {
    const LITERAL: Self = Self {
        len: 1,
        distance: 0,
    };
}

/// The number of equal bytes at the start of two slices of the same length.
fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    let ((a_words, a_rest), (b_words, b_rest)) = (a.as_chunks::<8>(), b.as_chunks::<8>());
    for (i, (x, y)) in a_words.iter().zip(b_words).enumerate() {
        let differs = u64::from_le_bytes(*x) ^ u64::from_le_bytes(*y);
        if differs != 0 {
            return 8 * i + differs.trailing_zeros() as usize / 8;
        }
    }
    let rest = a_rest.iter().zip(b_rest).take_while(|(x, y)| x == y);
    8 * a_words.len() + rest.count()
}

/// The low 15 bits of the rolling key depend on exactly these three bytes.
/// Computing the key directly also handles positions skipped by a fast match.
fn key(a: u8, b: u8, c: u8) -> usize {
    ((usize::from(a) << 10) ^ (usize::from(b) << 5) ^ usize::from(c)) & (HISTORY - 1)
}

/// Eight bytes of the window.
fn word(bytes: &[u8; WINDOW], start: u16, offset: u8) -> u64 {
    let start = usize::from(start) + usize::from(offset);
    u64::from_le_bytes(bytes[start..start + 8].try_into().expect("eight bytes"))
}

/// A longer match than one of `best` bytes has the same `best + 1` bytes. This is where the last
/// eight of them begin, and the bits of a word there that belong to them.
fn needed(best: usize) -> (u8, u64) {
    let unused = 7usize.saturating_sub(best);
    ((best + unused - 7) as u8, u64::MAX >> (8 * unused))
}

pub(crate) struct Matcher {
    search: Search,
    // Both tables use the current window origin and zero as the end marker.
    heads: Box<[u16; HISTORY]>,
    previous: Box<[u16; HISTORY]>,
    bytes: Box<[u8; WINDOW]>,
    /// The end of the input in `bytes`
    end: usize,
    cursor: usize,
    pending: Option<Choice>,
    tokens: Vec<Token>,
    raw_start: Option<usize>,
}

impl Matcher {
    pub(crate) fn new(level: u8) -> Self {
        Self {
            search: Search::for_level(level),
            heads: Box::new([0; HISTORY]),
            previous: Box::new([0; HISTORY]),
            bytes: Box::new([0; WINDOW]),
            end: 0,
            cursor: 0,
            pending: None,
            tokens: Vec::with_capacity(BLOCK_TOKENS),
            raw_start: Some(0),
        }
    }

    pub(crate) fn feed(&mut self, mut data: &[u8], last: bool, bits: &mut Bits) {
        loop {
            if self.end - self.cursor < LOOKAHEAD {
                // Sliding is tied to a refill, including a refill at EOF.
                if self.cursor >= HISTORY + MAX_DISTANCE {
                    self.slide();
                }
                let n = data.len().min(2 * HISTORY - self.end);
                self.bytes[self.end..][..n].copy_from_slice(&data[..n]);
                self.end += n;
                data = &data[n..];
                if !last && self.end - self.cursor < LOOKAHEAD {
                    return;
                }
                if self.cursor == self.end {
                    // A final deferred literal belongs to the final block,
                    // even when it exactly fills the symbol buffer.
                    if self.pending.take().is_some() {
                        self.tokens
                            .push(Token::Literal(self.bytes[self.cursor - 1]));
                    }
                    self.flush_block(bits, true);
                    return;
                }
            }
            if self.search.fast {
                self.fast_step(bits);
            } else {
                self.lazy_step(bits);
            }
        }
    }

    fn slide(&mut self) {
        self.bytes.copy_within(HISTORY..self.end, 0);
        self.end -= HISTORY;
        self.cursor -= HISTORY;
        self.raw_start = self.raw_start.and_then(|i| i.checked_sub(HISTORY));
        for table in [&mut self.heads, &mut self.previous] {
            for entry in table.iter_mut() {
                *entry = entry.saturating_sub(HISTORY as u16);
            }
        }
    }

    fn insert(&mut self, index: usize) -> usize {
        let b = &self.bytes[index..];
        let head = std::mem::replace(&mut self.heads[key(b[0], b[1], b[2])], index as u16);
        self.previous[index & (HISTORY - 1)] = head;
        usize::from(head)
    }

    /// `insert` for each position from `start` to `end`.
    fn insert_range(&mut self, start: usize, end: usize) {
        if start < end {
            let span = &self.bytes[start..end + MIN_LEN - 1];
            for (index, &[a, b, c]) in (start..).zip(span.array_windows()) {
                let head = std::mem::replace(&mut self.heads[key(a, b, c)], index as u16);
                self.previous[index & (HISTORY - 1)] = head;
            }
        }
    }

    /// Walk newest to oldest. A tie always keeps the nearer candidate, and
    /// a deferred match only needs to be replaced by a strictly longer one.
    fn choose(&mut self, prior: usize) -> Choice {
        let at = self.cursor;
        let limit = (self.end - at).min(MAX_LEN);
        if limit < MIN_LEN {
            return Choice::LITERAL;
        }
        let candidate = self.insert(at);
        let cutoff = at.saturating_sub(MAX_DISTANCE);
        if candidate < cutoff || prior >= self.search.lazy || prior >= limit {
            return Choice::LITERAL;
        }
        self.longest(candidate, prior, limit)
    }

    /// The search of `choose` from its first candidate on.
    fn longest(&self, mut candidate: usize, prior: usize, limit: usize) -> Choice {
        let at = self.cursor;
        let cutoff = at.saturating_sub(MAX_DISTANCE);
        let depth = if prior >= self.search.good {
            self.search.depth / 4
        } else {
            self.search.depth
        };
        let mut best = prior;
        let mut choice = Choice::LITERAL;
        let bytes = &*self.bytes;
        let (mut offset, mut mask) = needed(best);
        let mut wanted = word(bytes, at as u16, offset);
        for _ in 0..depth {
            if candidate == 0 {
                break;
            }
            if (word(bytes, candidate as u16, offset) ^ wanted) & mask == 0 {
                let n = common_prefix(&bytes[candidate..][..limit], &bytes[at..][..limit]);
                if n > best {
                    best = n;
                    choice = Choice {
                        len: n,
                        distance: (at - candidate) as u16,
                    };
                    if n == limit || n >= self.search.nice {
                        break;
                    }
                    (offset, mask) = needed(best);
                    wanted = word(bytes, at as u16, offset);
                }
            }
            candidate = usize::from(self.previous[candidate & (HISTORY - 1)]);
            // Only the first link can be exactly MAX_DISTANCE away.
            if candidate <= cutoff {
                break;
            }
        }
        choice
    }

    fn fast_step(&mut self, bits: &mut Bits) {
        let choice = self.choose(MIN_LEN - 1);
        let start = self.cursor;
        self.cursor += choice.len;
        if choice.len <= self.search.lazy && self.end - self.cursor >= MIN_LEN {
            self.insert_range(start + 1, self.cursor);
        }
        self.commit(start, choice, bits);
    }

    fn lazy_step(&mut self, bits: &mut Bits) {
        let previous = self.pending.take();
        let min = previous.map_or(MIN_LEN - 1, |p| p.len.max(MIN_LEN - 1));
        let mut here = self.choose(min);
        if here.len == MIN_LEN && here.distance > 4096 {
            here = Choice::LITERAL;
        }
        if let Some(pending) = previous {
            let start = self.cursor - 1;
            if pending.len >= MIN_LEN && here.len <= pending.len {
                let end = start + pending.len;
                // The current position was already indexed by choose().
                let stop = end.min(self.end - (MIN_LEN - 1));
                self.insert_range(self.cursor + 1, stop);
                self.cursor = end;
                self.commit(start, pending, bits);
                return;
            }
            // The deferred byte is emitted before advancing this position.
            self.commit(start, Choice::LITERAL, bits);
        }
        self.pending = Some(here);
        self.cursor += 1;
    }

    fn commit(&mut self, start: usize, choice: Choice, bits: &mut Bits) {
        debug_assert_eq!(self.cursor, start + choice.len);
        self.tokens.push(if choice.len == 1 {
            Token::Literal(self.bytes[start])
        } else {
            Token::Match {
                len: choice.len as u16,
                distance: choice.distance,
            }
        });
        if self.tokens.len() == BLOCK_TOKENS {
            self.flush_block(bits, false);
        }
    }

    fn flush_block(&mut self, bits: &mut Bits, last: bool) {
        let raw = self
            .raw_start
            .filter(|&start| self.cursor - start <= usize::from(u16::MAX))
            .map(|start| &self.bytes[start..self.cursor]);
        bits.block(&self.tokens, raw, last);
        self.tokens.clear();
        self.raw_start = Some(self.cursor);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `longest` byte by byte
    fn plain(matcher: &Matcher, mut candidate: usize, prior: usize, limit: usize) -> Choice {
        let (at, bytes) = (matcher.cursor, &matcher.bytes);
        let cutoff = at.saturating_sub(MAX_DISTANCE);
        let short = prior >= matcher.search.good;
        let mut choice = Choice::LITERAL;
        let mut best = prior;
        for _ in 0..matcher.search.depth / if short { 4 } else { 1 } {
            if candidate == 0 {
                break;
            }
            let equal = |&n: &usize| n < limit && bytes[candidate + n] == bytes[at + n];
            let len = (0..).take_while(equal).count();
            if len > best {
                best = len;
                let distance = (at - candidate) as u16;
                choice = Choice { len, distance };
                if len == limit || len >= matcher.search.nice {
                    break;
                }
            }
            candidate = usize::from(matcher.previous[candidate & (HISTORY - 1)]);
            if candidate <= cutoff {
                break;
            }
        }
        choice
    }

    #[test]
    fn words_find_the_matches_of_single_bytes() {
        let mut state = 1u64;
        let mut below = |n: usize| {
            state = state.wrapping_mul(0x5851_f42d_4c95_7f2d).wrapping_add(11);
            (state >> 33) as usize % n
        };
        let mut lengths = [0; MAX_LEN + 1];
        for level in 1..=9 {
            let mut matcher = Matcher::new(level);
            let mut bits = Bits::default();
            let mut data = Vec::new();
            for round in 0..1000 {
                // New bytes from a small alphabet, or a copy of old ones
                let start = data.len();
                let n = 1 + below(400);
                if below(2) == 0 && start > 400 {
                    let from = start - 400 + below(400 - n.min(399));
                    data.extend_from_within(from..(from + n).min(start));
                } else {
                    let letters = [1, 2, 4, 200][below(4)];
                    data.extend((0..n).map(|_| below(letters) as u8));
                }
                matcher.feed(&data[start..], false, &mut bits);
                let limit = (matcher.end - matcher.cursor).min(MAX_LEN);
                if limit <= MIN_LEN || matcher.cursor == 0 {
                    continue;
                }
                let candidate = matcher.cursor - 1 - below(matcher.cursor.min(MAX_DISTANCE));
                let most = 1 + below(MAX_LEN);
                let prior = 2 + below(limit.min(most).max(3) - 2);
                let found = matcher.longest(candidate, prior, limit);
                let expected = plain(&matcher, candidate, prior, limit);
                let pair = |choice: Choice| (choice.len, choice.distance);
                assert_eq!(pair(found), pair(expected), "level {level}, round {round}");
                lengths[found.len] += 1;
            }
        }
        let seen = lengths.iter().filter(|&&n| n > 0).count();
        assert!(lengths[1] > 500 && seen > 100, "{} {seen}", lengths[1]);
    }
}
