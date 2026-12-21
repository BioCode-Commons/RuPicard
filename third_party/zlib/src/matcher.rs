//! Incremental LZ77 parsing for the gzip streams written by the BFQ converter.
//! A failed conversion exposes just the bits emitted by completed blocks.
//! The search order and symbol counts therefore matter even for readers that
//! only compare decompressed bytes.

use super::huffman::{Bits, Token};

const HISTORY: usize = 1 << 15;
const MIN_LEN: usize = 3;
const MAX_LEN: usize = 258;
const LOOKAHEAD: usize = MAX_LEN + MIN_LEN + 1;
const MAX_DISTANCE: usize = HISTORY - LOOKAHEAD;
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

pub(crate) struct Matcher {
    search: Search,
    // Both tables use the current window origin and zero as the end marker.
    heads: Vec<u16>,
    previous: Vec<u16>,
    bytes: Vec<u8>,
    cursor: usize,
    pending: Option<Choice>,
    tokens: Vec<Token>,
    raw_start: Option<usize>,
}

impl Matcher {
    pub(crate) fn new(level: u8) -> Self {
        Self {
            search: Search::for_level(level),
            heads: vec![0; HISTORY],
            previous: vec![0; HISTORY],
            bytes: Vec::with_capacity(2 * HISTORY),
            cursor: 0,
            pending: None,
            tokens: Vec::with_capacity(BLOCK_TOKENS),
            raw_start: Some(0),
        }
    }

    pub(crate) fn feed(&mut self, mut data: &[u8], last: bool, bits: &mut Bits) {
        loop {
            if self.bytes.len() - self.cursor < LOOKAHEAD {
                // Sliding is tied to a refill, including a refill at EOF.
                if self.cursor >= HISTORY + MAX_DISTANCE {
                    self.slide();
                }
                let n = data.len().min(2 * HISTORY - self.bytes.len());
                self.bytes.extend_from_slice(&data[..n]);
                data = &data[n..];
                if !last && self.bytes.len() - self.cursor < LOOKAHEAD {
                    return;
                }
                if self.cursor == self.bytes.len() {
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
        self.bytes.copy_within(HISTORY.., 0);
        self.bytes.truncate(self.bytes.len() - HISTORY);
        self.cursor -= HISTORY;
        self.raw_start = self.raw_start.and_then(|i| i.checked_sub(HISTORY));
        for entry in self.heads.iter_mut().chain(&mut self.previous) {
            *entry = entry.saturating_sub(HISTORY as u16);
        }
    }

    /// The low 15 bits of the rolling key depend on exactly these three bytes.
    /// Computing the key directly also handles positions skipped by a fast match.
    fn insert(&mut self, index: usize) -> usize {
        let b = &self.bytes[index..];
        let key = ((usize::from(b[0]) << 10) ^ (usize::from(b[1]) << 5) ^ usize::from(b[2]))
            & (HISTORY - 1);
        let head = std::mem::replace(&mut self.heads[key], index as u16);
        self.previous[index & (HISTORY - 1)] = head;
        usize::from(head)
    }

    /// Walk newest to oldest. A tie always keeps the nearer candidate, and
    /// a deferred match only needs to be replaced by a strictly longer one.
    fn choose(&mut self, prior: usize) -> Choice {
        let at = self.cursor;
        let limit = (self.bytes.len() - at).min(MAX_LEN);
        if limit < MIN_LEN {
            return Choice::LITERAL;
        }
        let mut candidate = self.insert(at);
        let cutoff = at.saturating_sub(MAX_DISTANCE);
        if candidate < cutoff || prior >= self.search.lazy || prior >= limit {
            return Choice::LITERAL;
        }
        let depth = if prior >= self.search.good {
            self.search.depth / 4
        } else {
            self.search.depth
        };
        let mut best = prior;
        let mut choice = Choice::LITERAL;
        let target = &self.bytes[at..at + limit];
        for _ in 0..depth {
            if candidate == 0 {
                break;
            }
            let past = &self.bytes[candidate..candidate + limit];
            if past[best] == target[best] && past[..2] == target[..2] {
                let mut n = 2;
                while n < limit && past[n] == target[n] {
                    n += 1;
                }
                if n > best {
                    best = n;
                    choice = Choice {
                        len: n,
                        distance: (at - candidate) as u16,
                    };
                    if n == limit || n >= self.search.nice {
                        break;
                    }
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
        if choice.len <= self.search.lazy && self.bytes.len() - self.cursor >= MIN_LEN {
            for i in start + 1..self.cursor {
                self.insert(i);
            }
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
                let stop = end.min(self.bytes.len() - (MIN_LEN - 1));
                for i in self.cursor + 1..stop {
                    self.insert(i);
                }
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
