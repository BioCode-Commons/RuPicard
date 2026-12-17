//! The counting filters and ordinary SamLocusIterator collector.

use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMRecordError,
    filter::{SamRecordFilter, SecondaryAlignmentFilter},
    util::{LocusInfo, SequenceUtil},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::arguments::{self, Target};
use std::{cell::Cell, collections::HashSet, rc::Rc};

use super::wgs_metrics::Counts;
use crate::helpers::hts_records::exception;

// Fetch the defaults from the pinned carrier, without embedding vendor
// sequences. Only membership matters, never hash iteration order.
struct Filters {
    adapters: Vec<[u8; 16]>,
    min_mapq: i32,
    paired: bool,
    bases: Rc<Cell<[i64; 4]>>,
}

pub(super) fn filters<T: Transport>(
    ch: &mut Channel<T>,
    min_mapq: i32,
    paired: bool,
    bases: Rc<Cell<[i64; 4]>>,
) -> Result<Vec<Box<dyn SamRecordFilter>>, Fault> {
    let Value::List(sequences) = arguments::field_get(
        ch,
        Target::Static,
        "picard.analysis.AdapterUtility",
        "DEFAULT_ADAPTER_SEQUENCE",
    )?
    else {
        return Err(Fault::Internal("adapter list missing".into()));
    };
    let mut adapters = Vec::new();
    for sequence in sequences {
        let Value::Str(s) = sequence else {
            return Err(Fault::Internal("invalid adapter".into()));
        };
        for kmer in s
            .to_string_lossy()
            .to_ascii_uppercase()
            .as_bytes()
            .windows(16)
        {
            if kmer.iter().filter(|&&b| b == b'N').count() <= 1 {
                let mut word = [0; 16];
                word.copy_from_slice(kmer);
                adapters.push(word);
                SequenceUtil::reverseComplementInPlace(&mut word);
                adapters.push(word);
            }
        }
    }
    Ok(vec![
        Box::new(SecondaryAlignmentFilter::new()),
        Box::new(Filters {
            adapters,
            min_mapq,
            paired,
            bases,
        }),
    ])
}

impl Filters {
    fn adapter(&self, r: &SAMRecord) -> bool {
        let mapped = !r.getReadUnmappedFlag();
        if mapped && r.getMappingQuality() != 0 {
            return false;
        }
        let read = r.getReadBases().unwrap_or_default();
        if read.len() < 16 {
            return false;
        }
        let reverse = mapped && r.getReadNegativeStrandFlag();
        self.adapters.iter().any(|word| {
            let mut errors = 0;
            for (i, &b) in word.iter().enumerate() {
                let base = if reverse {
                    SequenceUtil::complement(read[read.len() - 1 - i])
                } else {
                    read[i]
                };
                if !SequenceUtil::basesEqual(base, b) {
                    errors += 1;
                    if errors > 1 {
                        return false;
                    }
                }
            }
            true
        })
    }
}

impl SamRecordFilter for Filters {
    fn filterOut(&mut self, r: &SAMRecord) -> Result<bool, SAMRecordError> {
        let i = if self.adapter(r) {
            0
        } else if r.getMappingQuality() < self.min_mapq {
            1
        } else if r.getDuplicateReadFlag() {
            2
        } else if self.paired && (!r.getReadPairedFlag() || r.getMateUnmappedFlag()?) {
            3
        } else {
            return Ok(false);
        };
        let mut counts = self.bases.get();
        for block in r.getAlignmentBlocks()? {
            counts[i] = counts[i].wrapping_add(i64::from(block.getLength()));
        }
        self.bases.set(counts);
        Ok(true)
    }
    fn filterOutPair(&mut self, _: &SAMRecord, _: &SAMRecord) -> Result<bool, SAMRecordError> {
        unreachable!("locus traversal filters one record at a time")
    }
}

impl Counts {
    pub fn new<T: Transport>(ch: &mut Channel<T>, cap: i32) -> Result<Self, Fault> {
        if cap <= 0 {
            return Err(exception(
                ch,
                "java.lang.IllegalArgumentException",
                Some("Coverage cap must be positive.".into()),
            ));
        }
        if cap == i32::MAX {
            return Err(exception(
                ch,
                "java.lang.NegativeArraySizeException",
                Some("-2147483648".into()),
            ));
        }
        Ok(Self {
            high: vec![0; cap as usize + 1],
            depth: vec![0; cap as usize + 1],
            baseq: vec![0; 127],
            excluded: [0; 7],
        })
    }

    pub fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        info: &LocusInfo,
        min_q: i32,
    ) -> Result<(), Fault> {
        let cap = self.high.len() - 1;
        // Overlap exclusion only observes membership and cardinality. Most
        // pileups fit in a small array of borrowed names. Bound the linear
        // search even at high coverage, including when the cap is small.
        let entries = info.getRecordAndOffsets();
        let mut names = [None; 16];
        let mut deep = (entries.len() > names.len()).then(|| HashSet::with_capacity(entries.len()));
        let mut unique = 0;
        let mut depth = 0;
        for entry in entries {
            // L03/L04: the accessor supplies the text only. For an actual
            // array overrun the class is shown by the locus witnesses.
            let mut bounds = |msg: String| {
                if msg.starts_with("Index ") {
                    exception(ch, "java.lang.ArrayIndexOutOfBoundsException", Some(msg))
                } else {
                    Fault::Internal(msg)
                }
            };
            let q = entry.getBaseQuality().map_err(&mut bounds)?;
            if q <= 2 {
                self.excluded[4] += 1;
                continue;
            }
            if depth < cap {
                let bin = self
                    .baseq
                    .get_mut(q as usize)
                    .ok_or_else(|| bounds("Index 127 out of bounds for length 127".into()))?;
                *bin += 1;
                depth += 1;
            }
            if i32::from(q) < min_q
                || SequenceUtil::isNoCall(entry.getReadBase().map_err(bounds)? as u8)
            {
                self.excluded[4] += 1;
                continue;
            }
            let name = entry.getRecord().getReadName();
            let duplicate = match &mut deep {
                Some(set) => !set.insert(name),
                None => names[..unique].contains(&name),
            };
            if duplicate {
                self.excluded[5] += 1;
            } else {
                if deep.is_none() {
                    names[unique] = name;
                }
                unique += 1;
            }
        }
        self.excluded[6] += unique.saturating_sub(cap) as i64;
        self.high[unique.min(cap)] += 1;
        self.depth[depth] += 1;
        Ok(())
    }
}
