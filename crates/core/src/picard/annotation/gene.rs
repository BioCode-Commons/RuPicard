//! Port of `picard/annotation/Gene.java` (owner: T29).
use super::locus_function::LocusFunction;
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::functions::{Container, Key, Order, Step};

pub(crate) struct Gene {
    pub name: String,
    pub chr: String,
    pub start: i32,
    pub end: i32,
    pub negative: bool,
    pub transcripts: Vec<usize>,
}
impl Gene {
    pub fn key(&self) -> Key {
        Key::Gene(
            JavaString::of(&self.chr),
            self.start,
            self.end,
            self.negative,
            JavaString::of(&self.name),
        )
    }
}

pub(crate) struct Transcript {
    pub gene: usize,
    pub name: String,
    pub start: i32,
    pub end: i32,
    pub coding_start: i32,
    pub coding_end: i32,
    pub exons: Vec<(i32, i32)>,
    pub length: usize,
}
impl Transcript {
    pub fn key(&self) -> Key {
        Key::Transcript(
            JavaString::of(&self.name),
            [self.start, self.end, self.coding_start, self.coding_end],
        )
    }

    pub fn add_block(&self, start: i32, functions: &mut [LocusFunction], coverage: &mut [i32]) {
        use LocusFunction::*;
        let end = start + functions.len() as i32 - 1;
        for i in start.max(self.start)..=end.min(self.end) {
            let f = &mut functions[(i - start) as usize];
            *f = (*f).max(Intronic);
        }
        let mut offset = 0;
        for &(lo, hi) in &self.exons {
            if lo > end {
                break;
            }
            for i in start.max(lo)..=end.min(hi) {
                if (self.start..=self.end).contains(&i) {
                    let f = &mut functions[(i - start) as usize];
                    *f = (*f).max(if (self.coding_start..=self.coding_end).contains(&i) {
                        Coding
                    } else {
                        Utr
                    });
                }
                // Gene.Transcript.addCoverageCounts uses an exclusive upper
                // bound even though the caller passes the inclusive block end.
                if i < end {
                    let v = &mut coverage[offset + (i - lo) as usize];
                    *v = v.wrapping_add(1);
                }
            }
            offset += (hi - lo + 1) as usize;
        }
    }
}

// Return indices of the insertions retained by the actual JVM map or set.
pub(crate) fn iteration<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    kind: Container,
    keys: impl Iterator<Item = Key>,
) -> Result<Vec<usize>, Fault> {
    let steps: Vec<_> = keys.map(Step::Put).collect();
    if steps.len() < 2 {
        return Ok((0..steps.len()).collect());
    }
    let mut container = Order::new(kind);
    let result = container.after(ch, caps, &steps)?;
    container.release(ch)?;
    Ok(result.into_iter().map(|i| i as usize).collect())
}
