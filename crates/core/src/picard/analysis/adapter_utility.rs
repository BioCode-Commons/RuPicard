//! Port of `picard/analysis/AdapterUtility.java` (owner: U-ADAPTER).

use crate::picard::util::graph_utils::map_order;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord,
    util::{SequenceUtil, StringUtil},
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    collections::HashSet,
    sync::{LazyLock, RwLock},
};

const ADAPTER_MATCH_LENGTH: usize = 16;
const MAX_ADAPTER_ERRORS: usize = 1;

// Fixed IlluminaUtil.IlluminaAdapterPair five-prime and three-prime strings.
// Oligonucleotide sequences (c) 2016 Illumina, Inc. All rights reserved.
// Derivative works created by Illumina customers are authorized for use
// with Illumina instruments and products only. All other uses are strictly
// prohibited.
const FIVE_PRIME: &str = "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT";
const SINGLE_END: &str = "AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG";
const PAIRED_END: &str = "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG";
const INDEXED: &str = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG";

/// The original list is mutable, includes duplicates, and can be replaced.
pub type AdapterList = Vec<Option<JStr>>;
pub static DEFAULT_ADAPTER_SEQUENCE: LazyLock<RwLock<Option<AdapterList>>> = LazyLock::new(|| {
    let values = [
        FIVE_PRIME, SINGLE_END, FIVE_PRIME, PAIRED_END, FIVE_PRIME, INDEXED,
    ];
    RwLock::new(Some(
        values.into_iter().map(|s| Some(JStr::from(s))).collect(),
    ))
});

// Keep the HTSJDK ambiguity and high-byte rules for every possible pair.
static EQUAL: LazyLock<[[bool; 256]; 256]> = LazyLock::new(|| {
    std::array::from_fn(|i| std::array::from_fn(|j| SequenceUtil::basesEqual(i as u8, j as u8)))
});

fn null(message: &'static str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

fn bytes(text: &JStr) -> Vec<u8> {
    // StringUtil.stringToBytes narrows each UTF-16 unit independently.
    text.as_units().iter().map(|&u| u as u8).collect()
}

pub type AdapterKmers = Box<[Option<Vec<u8>>]>;

#[allow(non_snake_case)]
#[derive(Debug)]
pub struct AdapterUtility {
    pub adapterKmers: AdapterKmers,
}

#[allow(non_snake_case)]
impl AdapterUtility {
    pub fn new(adapter_sequence: Option<&[Option<JStr>]>) -> JResult<Self> {
        Ok(Self {
            adapterKmers: Self::prepareAdapterSequences(adapter_sequence)?,
        })
    }

    pub fn from_defaults() -> JResult<Self> {
        let list = DEFAULT_ADAPTER_SEQUENCE
            .read()
            .unwrap_or_else(|e| e.into_inner());
        Self::new(list.as_deref())
    }

    pub fn from_strings<'a>(values: impl IntoIterator<Item = &'a str>) -> JResult<Self> {
        let list = values
            .into_iter()
            .map(|s| Some(JStr::from(s)))
            .collect::<AdapterList>();
        Self::new(Some(&list))
    }

    pub fn prepareAdapterSequences(
        adapter_sequence: Option<&[Option<JStr>]>,
    ) -> JResult<AdapterKmers> {
        let sequences = adapter_sequence.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.iterator()" because "adapterSequence" is null"#)
        })?;
        let mut seen = HashSet::new();
        let mut kmers = Vec::new();
        for seq in sequences {
            let seq = seq
                .as_ref()
                .ok_or_else(|| null(r#"Cannot invoke "String.length()" because "seq" is null"#))?;
            for window in seq.as_units().windows(ADAPTER_MATCH_LENGTH) {
                // Substring is applied before case conversion. A window can
                // split a surrogate pair or expand beyond sixteen units.
                let kmer = JStr::from_slice(window).toUpperCase_en_US();
                if kmer
                    .as_units()
                    .iter()
                    .filter(|&&u| u == u16::from(b'N'))
                    .count()
                    > MAX_ADAPTER_ERRORS
                {
                    continue;
                }
                let mut reverse = bytes(&kmer);
                SequenceUtil::reverseComplementInPlace(&mut reverse);
                let reverse = JStr::from(StringUtil::bytesToString(&reverse));
                for entry in [kmer, reverse] {
                    if seen.insert(entry.clone()) {
                        kmers.push(entry);
                    }
                }
            }
        }
        // Deduplicate full Java strings before byte conversion. Preserve
        // HashSet traversal, including its red-black tree bins.
        Ok(map_order(&kmers)
            .into_iter()
            .map(|i| Some(bytes(&kmers[i])))
            .collect())
    }

    pub fn isAdapter(&self, record: Option<&SAMRecord>) -> JResult<bool> {
        let record=record.ok_or_else(|| {
            null(
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadUnmappedFlag()" because "record" is null"#,
            )
        })?;
        let mapped = !record.getReadUnmappedFlag();
        if mapped && record.getMappingQuality() != 0 {
            return Ok(false);
        }
        self.isAdapterSequence(
            record.getReadBases(),
            mapped && record.getReadNegativeStrandFlag(),
        )
    }

    pub fn isAdapterSequence(&self, read: Option<&[u8]>, rev_comp_read: bool) -> JResult<bool> {
        let read =
            read.ok_or_else(|| null(r#"Cannot read the array length because "read" is null"#))?;
        if read.len() < ADAPTER_MATCH_LENGTH {
            return Ok(false);
        }
        let equal = &*EQUAL;
        for adapter in &self.adapterKmers {
            let adapter = adapter
                .as_deref()
                .ok_or_else(|| null(r#"Cannot read the array length because "adapter" is null"#))?;
            let mut errors = 0;
            for (i, &wanted) in adapter.iter().enumerate() {
                // Do not prevalidate the complete length. Two early errors
                // can stop the search before a longer adapter runs off the read.
                let idx = if rev_comp_read {
                    read.len() as i32 - i as i32 - 1
                } else {
                    i as i32
                };
                let &raw = read.get(idx as usize).ok_or_else(|| JavaException {
                    class: "java.lang.ArrayIndexOutOfBoundsException",
                    message: Some(
                        format!("Index {idx} out of bounds for length {}", read.len()).into(),
                    ),
                })?;
                let base = if rev_comp_read {
                    SequenceUtil::complement(raw)
                } else {
                    raw
                };
                if !equal[base as usize][wanted as usize] {
                    errors += 1;
                    if errors > MAX_ADAPTER_ERRORS {
                        break;
                    }
                }
            }
            if errors <= MAX_ADAPTER_ERRORS {
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub fn isAdapterSequenceForward(&self, read: Option<&[u8]>) -> JResult<bool> {
        self.isAdapterSequence(read, false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_duplicates_and_reverse_words() {
        let list = DEFAULT_ADAPTER_SEQUENCE.read().unwrap();
        let source = list.as_ref().unwrap();
        assert_eq!(source.len(), 6);
        assert_eq!(source[0], source[2]);
        assert_eq!(source[2], source[4]);
        let actual = AdapterUtility::new(Some(source)).unwrap();
        assert_eq!(actual.adapterKmers.len(), 244);
        let words: HashSet<_> = actual
            .adapterKmers
            .iter()
            .map(|k| k.as_ref().unwrap().clone())
            .collect();
        assert_eq!(words.len(), 244);
        for k in &words {
            assert_eq!(k.len(), 16);
            assert!(k.iter().filter(|&&b| b == b'N').count() <= 1);
            let mut reverse = k.clone();
            SequenceUtil::reverseComplementInPlace(&mut reverse);
            assert!(words.contains(&reverse));
        }
    }

    #[test]
    fn preparation_filters_n_after_uppercasing_and_before_byte_conversion() {
        let utility = AdapterUtility::from_strings([
            "aa",
            "aaaaaaaaaaaaaann",
            "AAAAAAAAAAAAAAAŃ",
            "aaaaaaaaaaaaaaan",
        ])
        .unwrap();
        assert!(
            utility
                .adapterKmers
                .iter()
                .any(|a| a.as_deref() == Some(&b"AAAAAAAAAAAAAAAN"[..]))
        );
        assert!(
            utility
                .adapterKmers
                .iter()
                .all(|a| a.as_deref() != Some(&b"AAAAAAAAAAAAAANN"[..]))
        );
        let empty = AdapterUtility::from_strings(["nnnnnnnnnnnnnnnn"]).unwrap();
        assert!(empty.adapterKmers.is_empty());
        let collapsed =
            AdapterUtility::from_strings(["AAAAAAAAAAAAAAA\u{014e}", "AAAAAAAAAAAAAAAN"]).unwrap();
        assert_eq!(
            collapsed
                .adapterKmers
                .iter()
                .filter(|v| v.as_deref() == Some(&b"AAAAAAAAAAAAAAAN"[..]))
                .count(),
            2
        );
    }

    #[test]
    fn mapped_and_unmapped_reads_use_different_orientation_rules() {
        let u = AdapterUtility::from_strings(["AAAAAAAAAAAAAAAA"]).unwrap();
        let mut r = SAMRecord::new(None);
        r.setReadBases(b"CCCCCTTTTTTTTTTTTTTTT".to_vec());
        for (flags, q, expected) in [(0, 0, false), (16, 0, true), (16, 1, false), (20, 0, false)] {
            r.setFlags(flags);
            r.setMappingQuality(q);
            assert_eq!(u.isAdapter(Some(&r)).unwrap(), expected);
        }
        r.setReadBases(None);
        r.setFlags(0);
        r.setMappingQuality(1);
        assert!(!u.isAdapter(Some(&r)).unwrap());
        r.setMappingQuality(0);
        assert_eq!(
            u.isAdapter(Some(&r)).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn one_error_is_allowed_but_two_stop_comparison() {
        let u = AdapterUtility::from_strings(["AAAAAAAAAAAAAAAA"]).unwrap();
        assert!(
            !u.isAdapterSequenceForward(Some(b"AAAAAAAAAAAAAAA"))
                .unwrap()
        );
        assert!(
            u.isAdapterSequenceForward(Some(b"aaaaaaaaaaaaaaaN"))
                .unwrap()
        );
        assert!(
            !u.isAdapterSequenceForward(Some(b"aaaaaaaaaaaaaaNN"))
                .unwrap()
        );
        let expanded = AdapterUtility::from_strings(["AAAAAAAAAAAAAAAß"]).unwrap();
        assert_eq!(
            expanded
                .isAdapterSequenceForward(Some(b"AAAAAAAAAAAAAAAA"))
                .unwrap_err()
                .class,
            "java.lang.ArrayIndexOutOfBoundsException"
        );
        assert!(
            !expanded
                .isAdapterSequenceForward(Some(b"CCCCCCCCCCCCCCCC"))
                .unwrap()
        );
    }

    #[test]
    fn null_element_and_short_read_order() {
        assert_eq!(
            AdapterUtility::new(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(
            AdapterUtility::new(Some(&[None])).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        let mut u = AdapterUtility::from_strings(["ACGTACGTACGTACGT"]).unwrap();
        assert_eq!(u.adapterKmers.len(), 1);
        u.adapterKmers[0] = None;
        assert!(!u.isAdapterSequenceForward(Some(b"")).unwrap());
        assert_eq!(
            u.isAdapterSequenceForward(Some(b"ACGTACGTACGTACGT"))
                .unwrap_err()
                .class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn all_byte_pairs_follow_the_locked_equality_predicate() {
        for i in 0..=255_u8 {
            for j in 0..=255_u8 {
                assert_eq!(
                    EQUAL[i as usize][j as usize],
                    SequenceUtil::basesEqual(i, j)
                );
            }
        }
    }
}
