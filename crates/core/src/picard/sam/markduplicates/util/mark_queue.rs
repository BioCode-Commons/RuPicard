//! Port of `picard/sam/markduplicates/util/MarkQueue.java` (owner: T17).

use super::library_id_generator::Libraries;
use super::optical_duplicate_finder::Finder;
use super::read_ends_for_mark_duplicates::{End, FR, ReadEnd};
use super::read_ends_for_mate_cigar::{Key, Pending, record_error};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, ScoringStrategy, util::SamRecordTrackingBuffer};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use std::cmp::Reverse;
use std::collections::BTreeMap;

pub(crate) type Buffer = SamRecordTrackingBuffer<fn(Option<&mut SAMRecord>, i64, bool)>;

pub(crate) fn mark(buffer: &mut Buffer, index: i64, duplicate: bool) -> Result<(), Fault> {
    buffer
        .setResultStateByOrdinal(index, duplicate)
        .map_err(Fault::Internal)
}

// PhysicalLocationForMateCigarSet retains one end per physical location.
// With no keeper only the count of flags flows to the library histograms.
type Location = (i16, i16, i16, i32, i32);
fn location(e: End) -> Location {
    (e.library, e.rg, e.tile, e.y, e.x)
}

struct Group {
    best: Pending,
    locations: BTreeMap<Location, End>,
}

#[derive(Default)]
pub(crate) struct Queue {
    groups: BTreeMap<Key, Group>,
    other: BTreeMap<Key, i64>,
    fragment_library: Option<i16>,
    pub duplicates: i32,
}

impl Queue {
    pub fn peek(&self) -> Option<&Pending> {
        self.groups.first_key_value().map(|(_, g)| &g.best)
    }
    pub fn len(&self) -> usize {
        self.groups.len() + self.other.len()
    }

    pub fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        buffer: &mut Buffer,
        mut item: Pending,
        score: ScoringStrategy,
    ) -> Result<(), Fault> {
        let key = item.key();
        let incoming = item.end;
        if let Some(g) = self.groups.get_mut(&key) {
            let same = g.best.same_name(ch, &item)?;
            if g.best
                .loses_to(&item, score)
                .map_err(|e| record_error(ch, e))?
            {
                std::mem::swap(&mut g.best, &mut item);
                if same && incoming.paired() {
                    g.locations.remove(&location(item.end));
                    g.locations.insert(location(incoming), incoming);
                }
                if !same && let Some(index) = self.other.remove(&key) {
                    mark(buffer, index, true)?;
                    self.duplicates = self.duplicates.wrapping_add(1);
                }
            }
            if same {
                self.other.entry(key).or_insert(item.end.index);
                return Ok(());
            }
            if incoming.paired() {
                g.locations.entry(location(incoming)).or_insert(incoming);
            }
            mark(buffer, item.end.index, true)?;
            self.duplicates = self.duplicates.wrapping_add(1);
        } else {
            let mut locations = BTreeMap::new();
            if incoming.paired() {
                locations.insert(location(incoming), incoming);
            }
            self.groups.insert(
                key,
                Group {
                    best: item,
                    locations,
                },
            );
        }
        Ok(())
    }

    pub fn poll<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        buffer: &mut Buffer,
        libraries: &mut Libraries,
        finder: &Finder,
        caps: &Caps,
    ) -> Result<(), Fault> {
        let (key, g) = self
            .groups
            .pop_first()
            .ok_or_else(|| Fault::Internal("empty mark queue".into()))?;
        let current = g.best.end;
        if g.best.record.getReadPairedFlag() {
            if let Some(index) = self.other.remove(&key) {
                mark(buffer, index, false)?;
            }
            // The reusable fragment probe keeps the first pair's library.
            let library = *self.fragment_library.get_or_insert(current.library);
            let strand = u8::from(!matches!(current.orientation, 0 | 2 | FR));
            if let Some(duplicate) =
                self.groups
                    .remove(&(library, current.first, Reverse(strand), (-1, -1)))
            {
                mark(buffer, duplicate.best.end.index, true)?;
                self.duplicates = self.duplicates.wrapping_add(1);
            }
        }
        mark(buffer, current.index, false)?;
        if current.paired()
            && g.best
                .record
                .getFirstOfPairFlag()
                .map_err(|e| record_error(ch, e))?
            && !g.locations.is_empty()
        {
            let ends: Vec<_> = g.locations.into_values().collect();
            // An out-of-range keeper denotes the null keeper used by this
            // iterator. The finder counts optical duplicates by orientation.
            let flags = finder.find(ch, caps, &ends, ends.len())?;
            let optical = flags.iter().filter(|&&d| d).count() as i32;
            libraries.count_set(current.library, ends.len() as i32, optical);
        }
        Ok(())
    }
}
