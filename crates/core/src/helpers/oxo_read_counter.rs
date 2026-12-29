//! The part of CollectOxoGMetrics.Calculator.computeAlleleFraction that looks at single bases,
//! done read by read.
//!
//! Picard lists the reads at every position, and each calculator goes through each list. Here a
//! read adds its bases to the counts of the positions it covers when the locus iterator accepts
//! it, and a calculator picks the counts of its library. EQP-OXO-COUNTS in docs/EQUIVALENCES.md
//! says why the results are equal.
#![allow(non_snake_case)]

use ruhtsjdk::htsjdk::samtools::{
    SAMRecord,
    util::{LocusCounter, RecordAndOffset},
};
use std::{borrow::Cow, sync::Arc};

/// The bases of one library at one position: `[strand != second of pair][A, C, G, T]`.
pub type OxoCounts = [[i32; 4]; 2];

/// What the calculators need to know about one position.
#[derive(Default)]
pub struct OxoPileup {
    /// One entry for each library, or none if no base was counted.
    libraries: Vec<OxoCounts>,
    /// Bases that computeAlleleFraction looks at itself, in the order of the reads. It cannot
    /// get the quality, the base or the library of some of them.
    others: Vec<RecordAndOffset>,
}
impl OxoPileup {
    /// The counts of a library, or None if no base of any library was counted.
    pub fn library(&self, index: usize) -> Option<&OxoCounts> {
        self.libraries.get(index)
    }
    pub fn others(&self) -> &[RecordAndOffset] {
        &self.others
    }
}

/// The values that all bases of a read have in common.
struct Read<'r> {
    library: usize,
    class: usize,
    qualities: Cow<'r, [u8]>,
    bases: &'r [u8],
}

/// Counts for one run of the command.
pub struct OxoReadCounter {
    libraries: Vec<String>,
    minimum_quality: i32,
    use_original_qualities: bool,
}

impl OxoReadCounter {
    pub fn new(libraries: Vec<String>, minimum_quality: i32, use_original_qualities: bool) -> Self {
        Self {
            libraries,
            minimum_quality,
            use_original_qualities,
        }
    }

    // Equivalence: EQP-OXO-COUNTS
    /// None if one of the values is missing or cannot be read.
    #[expect(
        clippy::disallowed_methods,
        reason = "without a value, Picard's own code reads the record and fails"
    )]
    fn read<'r>(&self, record: &'r SAMRecord) -> Option<Read<'r>> {
        // Damaged tags are reported to the first getter only, which must be the calculator's.
        if record.hasPendingTagError() {
            return None;
        }
        let original = if self.use_original_qualities {
            record.getOriginalBaseQualities().ok()?
        } else {
            None
        };
        let qualities = match original {
            Some(qualities) => Cow::Owned(qualities),
            None => Cow::Borrowed(record.getBaseQualities()?),
        };
        let group = record.getReadGroup().ok()??;
        let name = group.getLibrary().unwrap_or("UnknownLibrary");
        let second = record.getReadPairedFlag() && record.getSecondOfPairFlag().ok()?;
        Some(Read {
            library: self.libraries.iter().position(|l| l == name)?,
            class: usize::from(record.getReadNegativeStrandFlag() != second),
            qualities,
            bases: record.getReadBases()?,
        })
    }
}

impl LocusCounter for OxoReadCounter {
    type Counts = OxoPileup;

    fn clear(counts: &mut OxoPileup) {
        counts.libraries.clear();
        counts.others.clear();
    }

    // Equivalence: EQP-OXO-COUNTS
    fn count<'r>(
        &'r mut self,
        record: &'r Arc<SAMRecord>,
        _first: Option<i32>,
    ) -> impl FnMut(i32, i32, &mut OxoPileup) {
        let read = self.read(record);
        let minimum = self.minimum_quality;
        let libraries = self.libraries.len();
        move |offset, _position, counts| {
            let value = read.as_ref().and_then(|read| {
                let quality = *read.qualities.get(offset as usize)?;
                let base = *read.bases.get(offset as usize)?;
                Some((read, quality, base))
            });
            let Some((read, quality, base)) = value else {
                let other = RecordAndOffset::new(Arc::clone(record), offset);
                counts.others.push(other);
                return;
            };
            if i32::from(quality as i8) < minimum {
                return;
            }
            let base = match base {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return,
            };
            if counts.libraries.is_empty() {
                counts.libraries.resize(libraries, OxoCounts::default());
            }
            let count = &mut counts.libraries[read.library][read.class][base];
            *count = count.wrapping_add(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::analysis::collect_oxo_g_metrics::{Calculator, Counts};
    use ruhtsjdk::htsjdk::samtools::{
        SAMFileHeader, SAMReadGroupRecord, SAMSequenceRecord, SAMTagValue, util::SequenceUtil,
    };
    use rupicard_jdk::java::lang::throwable::JavaException;
    use std::collections::BTreeMap;

    /// Picard's loop over the reads of one position. The errors only have the name of a class.
    fn picard(
        reads: &[RecordAndOffset],
        library: &str,
        reference: u8,
        minimum: i32,
        original: bool,
    ) -> Result<Counts, &'static str> {
        const INDEX: &str = "java.lang.ArrayIndexOutOfBoundsException";
        let mut counts = Counts::default();
        let alt = if reference == b'C' { b'A' } else { b'T' };
        for read in reads {
            let record = read.getRecord();
            let offset = read.getOffset() as usize;
            let oq = if original {
                record.getOriginalBaseQualities().unwrap()
            } else {
                None
            };
            let quality = match oq {
                Some(oq) => *oq.get(offset).ok_or(INDEX)? as i8,
                None => read.getBaseQuality().map_err(|_| INDEX)?,
            };
            if i32::from(quality) < minimum {
                continue;
            }
            let group = record.getReadGroup().unwrap();
            let group = group.ok_or("java.lang.NullPointerException")?;
            if group.getLibrary().unwrap_or("UnknownLibrary") != library {
                continue;
            }
            let base = read.getReadBase().map_err(|_| INDEX)? as u8;
            let as_read = if record.getReadNegativeStrandFlag() {
                SequenceUtil::complement(base)
            } else {
                base
            };
            let second = record.getReadPairedFlag() && record.getSecondOfPairFlag().unwrap();
            let count = if base == reference {
                match (as_read, second) {
                    (b'G', false) | (b'C', true) => &mut counts.oxidated_c,
                    (b'G', true) | (b'C', false) => &mut counts.control_c,
                    _ => continue,
                }
            } else if base == alt {
                match (as_read, second) {
                    (b'T', false) | (b'A', true) => &mut counts.oxidated_a,
                    (b'T', true) | (b'A', false) => &mut counts.control_a,
                    _ => continue,
                }
            } else {
                continue;
            };
            *count += 1;
        }
        Ok(counts)
    }

    #[test]
    fn counts_equal_the_loop_of_picard() {
        let mut state = 11_u64;
        let mut random = move |n: usize| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            (state >> 33) as usize % n
        };
        let mut header = SAMFileHeader::new();
        header
            .addSequence(SAMSequenceRecord::new("c", 1000).unwrap())
            .unwrap();
        for (id, library) in [
            ("a", Some("x")),
            ("b", Some("y")),
            ("c", Some("x")),
            ("d", None),
        ] {
            let mut group = SAMReadGroupRecord::new(id);
            group.setLibrary(library);
            header.addReadGroup(group).unwrap();
        }
        let header = Arc::new(header);
        let libraries = ["UnknownLibrary", "x", "y"].map(String::from);
        let (mut failures, mut counted) = (0, 0);
        for round in 0..200 {
            let minimum = [0, 3, 20][random(3)];
            let original = round % 2 == 0;
            let damaged = round % 4 > 1;
            let mut counter = OxoReadCounter::new(libraries.to_vec(), minimum, original);
            let mut lists = BTreeMap::<i32, Vec<RecordAndOffset>>::new();
            let mut loci = BTreeMap::<i32, OxoPileup>::new();
            for _ in 0..40 {
                let mut record = SAMRecord::new(Some(Arc::clone(&header)));
                record.setReferenceIndex(0).unwrap();
                record.setAlignmentStart(100 + random(12) as i32);
                record.setCigarString(Some(["12M", "4M3D8M", "3S9M"][random(3)]));
                record.setFlags([0, 16, 65, 81, 129, 145, 128, 193][random(8)]);
                // Most damage is rare, so that some positions have none.
                let mut damage = || damaged && random(60) == 0;
                let (no_group, short, few_bases) = (damage(), damage(), damage());
                let group = (!no_group).then(|| ["a", "b", "c", "d"][random(4)]);
                record
                    .setAttribute("RG", group.map(SAMTagValue::from))
                    .unwrap();
                let count = if few_bases { 6 } else { 12 };
                let bases = (0..count).map(|_| b"ACGTACGTNacgt.="[random(15)]);
                record.setReadBases(Some(bases.collect::<Vec<_>>()));
                let count = if short { 5 } else { 12 };
                let scores = (0..count).map(|_| [0, 2, 3, 19, 20, 40, 200][random(7)]);
                record.setBaseQualities(Some(scores.collect::<Vec<u8>>()));
                if random(3) > 0 {
                    let count = if short { 7 } else { 12 };
                    let text = (0..count).map(|_| b"!#$5I"[random(5)]);
                    let text = String::from_utf8(text.collect()).unwrap();
                    record
                        .setAttribute("OQ", Some(SAMTagValue::from(text.as_str())))
                        .unwrap();
                }
                let record = Arc::new(record);
                let mut count = counter.count(&record, None);
                for block in record.getAlignmentBlocks().unwrap() {
                    for i in 0..block.getLength() {
                        let offset = block.getReadStart() - 1 + i;
                        let position = block.getReferenceStart() + i;
                        let base = RecordAndOffset::new(Arc::clone(&record), offset);
                        lists.entry(position).or_default().push(base);
                        count(offset, position, loci.entry(position).or_default());
                    }
                }
            }
            for ((position, reads), (_, counts)) in lists.into_iter().zip(loci) {
                for (index, library) in libraries.iter().enumerate() {
                    for reference in *b"CG" {
                        let calculator = Calculator::new(
                            library.clone(),
                            index,
                            String::new(),
                            minimum,
                            original,
                        );
                        let found = calculator.computeAlleleFraction(&counts, reference);
                        let found = found.map_err(|e| {
                            e.downcast_ref::<JavaException>()
                                .expect("a Java error")
                                .class
                        });
                        let expected = picard(&reads, library, reference, minimum, original);
                        assert_eq!(found, expected, "{library} at {position} of round {round}");
                        match expected {
                            Ok(counts) => counted += counts.total(),
                            Err(_) => failures += 1,
                        }
                    }
                }
            }
        }
        assert!(failures > 100 && counted > 10000, "{failures} {counted}");
    }
}
