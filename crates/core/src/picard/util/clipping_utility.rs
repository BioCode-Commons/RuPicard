/*
 * The MIT License
 *
 * Copyright (c) 2011 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

//! Port of picard/util/ClippingUtility.java (owner: U-ADAPTER).

use super::{adapter_pair::AdapterPair, illumina_util::IlluminaAdapterId};
use crate::helpers::exceptions::{self, null};
use ruhtsjdk::htsjdk::samtools::{
    ReservedTagConstants, SAMRecord, SAMTagValue,
    util::{SequenceUtil, Tuple},
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{borrow::Cow, cell::RefCell, rc::Rc};

pub const MIN_MATCH_BASES: i32 = 12;
pub const MIN_MATCH_PE_BASES: i32 = 6;
pub const MAX_ERROR_RATE: f64 = 0.10;
pub const MAX_PE_ERROR_RATE: f64 = 0.10;
pub const NO_MATCH: i32 = -1;
pub struct ClippingUtility;

/// Return the adapter itself, preserving identity even in a list containing
/// repeated references or two distinct adapters with identical bases.
#[derive(Clone)]
pub enum AdapterRef {
    Illumina(IlluminaAdapterId),
    Other(Rc<RefCell<dyn AdapterPair>>),
}
impl AdapterRef {
    pub fn ptr_eq(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Illumina(a), Self::Illumina(b)) => a == b,
            (Self::Other(a), Self::Other(b)) => Rc::ptr_eq(a, b),
            _ => false,
        }
    }
    fn with_pair<R>(&self, f: impl FnOnce(&mut dyn AdapterPair) -> R) -> R {
        match self {
            Self::Illumina(id) => f(&mut *id.pair()),
            Self::Other(p) => f(&mut *p.borrow_mut()),
        }
    }
}
pub type ReadRef<'a> = Option<&'a RefCell<SAMRecord>>;
pub type Adapters<'a> = Option<&'a [Option<AdapterRef>]>;

// Equivalence: EQP-ADAPTER-SEARCH
/// The class of each base for `bases_equal`. Class 0 is not equal to anything.
const CLASSES: [u8; 256] = {
    let mut classes = [0; 256];
    let mut base = 0;
    while base < 127 {
        let mut first = 0;
        while !SequenceUtil::basesEqual(base, first) {
            first += 1;
        }
        classes[base as usize] = first + 1;
        base += 1;
    }
    classes
};
/// `SequenceUtil::basesEqual` for inner loops. The compiler does not inline
/// the original, which is in another crate.
#[inline]
pub fn bases_equal(left: u8, right: u8) -> bool {
    let class = CLASSES[usize::from(left)];
    class != 0 && class == CLASSES[usize::from(right)]
}

// Equivalence: EQP-ADAPTER-SEARCH
/// An adapter for `differs`: `(classes[i] ^ CLASSES[b]) & masks[i]` is zero exactly if its base
/// `i` is a no-call or `bases_equal` holds for it and `b`.
struct AdapterClasses {
    classes: Vec<u8>,
    masks: Vec<u8>,
}
impl AdapterClasses {
    fn new(adapter: &[u8]) -> Self {
        let class = |&base: &u8| match CLASSES[usize::from(base)] {
            0 => u8::MAX, // no byte has this class
            class => class,
        };
        let mask = |&base: &u8| {
            if SequenceUtil::isNoCall(base) {
                0
            } else {
                u8::MAX
            }
        };
        Self {
            classes: adapter.iter().map(class).collect(),
            masks: adapter.iter().map(mask).collect(),
        }
    }
    // Equivalence: EQP-ADAPTER-SEARCH
    /// Whether the adapter and the classes of a read, both cut to the shorter one, differ in at
    /// least one base and in more than `allowed`. Java counts one difference after the other and
    /// compares each new count with `allowed`. Counts only grow, so one of them exceeds it exactly
    /// if the last one does, and this may count a block of bases at once.
    #[inline]
    fn differs(&self, read: &[u8], allowed: i32) -> bool {
        const BLOCK: usize = 16;
        let mut differences = 0;
        let mut exceeds = |count: u8| {
            differences += i32::from(count);
            count > 0 && differences > allowed
        };
        let length = read.len().min(self.classes.len());
        let (classes, classes_left) = self.classes[..length].as_chunks::<BLOCK>();
        let (masks, masks_left) = self.masks[..length].as_chunks::<BLOCK>();
        let (blocks, left) = read[..length].as_chunks::<BLOCK>();
        for ((classes, masks), block) in classes.iter().zip(masks).zip(blocks) {
            if exceeds(count_differences(classes, masks, block)) {
                return true;
            }
        }
        exceeds(count_differences(classes_left, masks_left, left))
    }
}
/// The arguments have the same length, at most 255. With a constant length the compiler uses
/// vector instructions.
#[inline(always)]
fn count_differences(classes: &[u8], masks: &[u8], read: &[u8]) -> u8 {
    let bases = classes.iter().zip(masks).zip(read);
    bases
        .map(|((class, mask), base)| u8::from((class ^ base) & mask != 0))
        .sum()
}

const READ_NULL: &str = r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadNegativeStrandFlag()" because "read" is null"#;
const BASES_NULL: &str = r#"Cannot read the array length because the return value of "htsjdk.samtools.SAMRecord.getReadBases()" is null"#;
const ADAPTER_NULL: &str =
    r#"Cannot invoke "picard.util.AdapterPair.get3PrimeAdapterBytes()" because "adapter" is null"#;
const PAIR_NULL: &str = r#"Cannot invoke "picard.util.AdapterPair.get3PrimeAdapterBytes()" because "adapterPair" is null"#;
const REVERSE_NULL: &str = r#"Cannot invoke "picard.util.AdapterPair.get5PrimeAdapterBytesInReadOrder()" because "adapter" is null"#;

fn set_clip(read: &RefCell<SAMRecord>, index: i32) -> JResult<()> {
    read.borrow_mut()
        .setAttribute(
            ReservedTagConstants::XT,
            SAMTagValue::Integer(index.wrapping_add(1)),
        )
        .map_err(|e| JavaException {
            class: e.className(),
            message: e.getMessageOrNull().map(JStr::from),
        })
}
fn find(
    read: Option<&[u8]>,
    adapter: &AdapterRef,
    reverse: bool,
    min: i32,
    rate: f64,
) -> JResult<i32> {
    adapter.with_pair(|pair| {
        let seq = if reverse {
            pair.get5PrimeAdapterBytesInReadOrder()
        } else {
            pair.get3PrimeAdapterBytes()
        };
        ClippingUtility::findIndexOfClipSequence(read, seq.as_deref(), min, rate)
    })
}
fn find_in_record(
    read: ReadRef<'_>,
    adapter: Option<&AdapterRef>,
    reverse: bool,
    min: i32,
    rate: f64,
    missing: &'static str,
) -> JResult<i32> {
    let r = read.ok_or_else(|| null(READ_NULL))?.borrow();
    let bases = ClippingUtility::getReadBases(Some(&r))?;
    find(
        bases.as_deref(),
        adapter.ok_or_else(|| null(missing))?,
        reverse,
        min,
        rate,
    )
}
#[allow(non_snake_case)]
impl ClippingUtility {
    pub fn adapterTrimIlluminaSingleReadLegacy(
        read: ReadRef<'_>,
        adapter: Option<AdapterRef>,
    ) -> JResult<()> {
        Self::adapterTrimIlluminaSingleReadWithThresholds(
            read,
            MIN_MATCH_BASES,
            MAX_ERROR_RATE,
            Some(&[adapter]),
        )?;
        Ok(())
    }
    pub fn adapterTrimIlluminaSingleReadLegacyWithThresholds(
        read: ReadRef<'_>,
        adapter: Option<AdapterRef>,
        min: i32,
        rate: f64,
    ) -> JResult<()> {
        Self::adapterTrimIlluminaSingleReadWithThresholds(read, min, rate, Some(&[adapter]))?;
        Ok(())
    }
    pub fn adapterTrimIlluminaSingleRead(
        read: ReadRef<'_>,
        adapters: Adapters<'_>,
    ) -> JResult<Option<AdapterRef>> {
        Self::adapterTrimIlluminaSingleReadWithThresholds(
            read,
            MIN_MATCH_BASES,
            MAX_ERROR_RATE,
            adapters,
        )
    }
    pub fn adapterTrimIlluminaSingleReadWithThresholds(
        read: ReadRef<'_>,
        min: i32,
        rate: f64,
        adapters: Adapters<'_>,
    ) -> JResult<Option<AdapterRef>> {
        let pairs = adapters
            .ok_or_else(|| null(r#"Cannot read the array length because "<local5>" is null"#))?;
        for adapter in pairs {
            let index = find_in_record(read, adapter.as_ref(), false, min, rate, ADAPTER_NULL)?;
            if index != NO_MATCH {
                set_clip(read.ok_or_else(|| null(READ_NULL))?, index)?;
                return Ok(adapter.clone());
            }
        }
        Ok(None)
    }
    pub fn findAdapterPairAndIndexForSingleRead(
        read: Option<&[u8]>,
        min: i32,
        rate: f64,
        template_index: i32,
        adapters: Adapters<'_>,
    ) -> JResult<Option<Tuple<AdapterRef, i32>>> {
        let pairs = adapters
            .ok_or_else(|| null(r#"Cannot read the array length because "<local6>" is null"#))?;
        for adapter in pairs {
            // Template validation is inside the loop, even for an empty list.
            let (reverse, missing) = match template_index {
                1 => (false, ADAPTER_NULL),
                2 => (true, REVERSE_NULL),
                _ => {
                    return Err(exceptions::error(
                        "picard.PicardException",
                        "Read template index must be 1 or 2",
                    ));
                }
            };
            let p = adapter.as_ref().ok_or_else(|| null(missing))?;
            let index = find(read, p, reverse, min, rate)?;
            if index != NO_MATCH {
                // This API returns the zero-based index despite its Java comment.
                return Ok(Some(Tuple::new(p.clone(), index)));
            }
        }
        Ok(None)
    }
    pub fn adapterTrimIlluminaPairedReadsLegacy(
        first: ReadRef<'_>,
        second: ReadRef<'_>,
        adapter: Option<AdapterRef>,
    ) -> JResult<Option<JStr>> {
        Self::adapterTrimIlluminaPairedReadsWithThresholds(
            first,
            second,
            MIN_MATCH_PE_BASES,
            MAX_PE_ERROR_RATE,
            Some(&[adapter]),
        )?;
        Ok(None)
    }
    pub fn adapterTrimIlluminaPairedReadsLegacyWithThresholds(
        first: ReadRef<'_>,
        second: ReadRef<'_>,
        adapter: Option<AdapterRef>,
        min: i32,
        rate: f64,
    ) -> JResult<Option<JStr>> {
        Self::adapterTrimIlluminaPairedReadsWithThresholds(
            first,
            second,
            min,
            rate,
            Some(&[adapter]),
        )?;
        Ok(None)
    }
    pub fn adapterTrimIlluminaPairedReads(
        first: ReadRef<'_>,
        second: ReadRef<'_>,
        adapters: Adapters<'_>,
    ) -> JResult<Option<AdapterRef>> {
        Self::adapterTrimIlluminaPairedReadsWithThresholds(
            first,
            second,
            MIN_MATCH_PE_BASES,
            MAX_PE_ERROR_RATE,
            adapters,
        )
    }
    pub fn adapterTrimIlluminaPairedReadsWithThresholds(
        first: ReadRef<'_>,
        second: ReadRef<'_>,
        min: i32,
        rate: f64,
        adapters: Adapters<'_>,
    ) -> JResult<Option<AdapterRef>> {
        let pairs = adapters
            .ok_or_else(|| null(r#"Cannot read the array length because "<local7>" is null"#))?;
        let mut matched = None;
        for adapter in pairs {
            let i = find_in_record(first, adapter.as_ref(), false, min, rate, PAIR_NULL)?;
            let j = find_in_record(second, adapter.as_ref(), true, min, rate, PAIR_NULL)?;
            if i == j {
                if i != NO_MATCH {
                    set_clip(first.ok_or_else(|| null(READ_NULL))?, i)?;
                    set_clip(second.ok_or_else(|| null(READ_NULL))?, j)?;
                    return Ok(adapter.clone());
                }
            } else if (i == NO_MATCH || j == NO_MATCH)
                && Self::attemptOneSidedMatch(first, second, i, j, min.wrapping_mul(2))?
            {
                // Each successful fallback writes both tags as it goes. A
                // later match can replace it, and a later failure keeps it.
                matched = adapter.clone();
            }
        }
        Ok(matched)
    }
    pub fn attemptOneSidedMatch(
        first: ReadRef<'_>,
        second: ReadRef<'_>,
        i: i32,
        j: i32,
        strict: i32,
    ) -> JResult<bool> {
        let (index, matched) = if i == NO_MATCH {
            (j, second)
        } else {
            (i, first)
        };
        let length=matched.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadLength()" because "matchedRead" is null"#))?.borrow().getReadLength();
        if length.wrapping_sub(index) < strict {
            return Ok(false);
        }
        for (record, message) in [
            (
                first,
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadBases()" because "read1" is null"#,
            ),
            (
                second,
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadBases()" because "read2" is null"#,
            ),
        ] {
            let r = record.ok_or_else(|| null(message))?;
            let size = r
                .borrow()
                .tryGetReadBases()
                .map_err(exceptions::record_error)?
                .ok_or_else(|| null(BASES_NULL))?
                .len() as i32;
            if size > index {
                set_clip(r, index)?;
            }
        }
        Ok(true)
    }
    pub fn getReadBases(read: Option<&SAMRecord>) -> JResult<Option<Cow<'_, [u8]>>> {
        let read = read.ok_or_else(|| null(READ_NULL))?;
        if !read.getReadNegativeStrandFlag() {
            return Ok(read
                .tryGetReadBases()
                .map_err(exceptions::record_error)?
                .map(Cow::Borrowed));
        }
        let mut bases = read
            .tryGetReadBases()
            .map_err(exceptions::record_error)?
            .ok_or_else(|| null(BASES_NULL))?
            .to_vec();
        SequenceUtil::reverseComplementInPlace(&mut bases);
        Ok(Some(Cow::Owned(bases)))
    }
    // Equivalence: EQP-ADAPTER-SEARCH
    pub fn findIndexOfClipSequence(
        read: Option<&[u8]>,
        adapter_sequence: Option<&[u8]>,
        min_match: i32,
        max_error_rate: f64,
    ) -> JResult<i32> {
        let Some(read) = read else {
            return Ok(NO_MATCH);
        };
        let size = read.len() as i32;
        if size < min_match {
            return Ok(NO_MATCH);
        }
        let mut start = size.wrapping_sub(min_match);
        if start < 0 {
            return Ok(NO_MATCH);
        }
        let adapter = adapter_sequence.ok_or_else(|| {
            null(r#"Cannot read the array length because "adapterSequence" is null"#)
        })?;
        let adapter_length = adapter.len() as i32;
        let adapter = AdapterClasses::new(adapter);
        let read: Vec<_> = read
            .iter()
            .map(|&base| CLASSES[usize::from(base)])
            .collect();
        while start >= 0 {
            // A start behind the read leaves nothing to compare, and it is the result.
            let part = read.get(start as usize..).unwrap_or_default();
            let length = size.wrapping_sub(start).min(adapter_length);
            let allowed = (f64::from(length) * max_error_rate) as i32;
            if !adapter.differs(part, allowed) {
                return Ok(start);
            }
            start -= 1;
        }
        Ok(NO_MATCH)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn read(b: &[u8]) -> RefCell<SAMRecord> {
        let mut r = SAMRecord::new(None);
        r.setReadBases(b.to_vec());
        RefCell::new(r)
    }
    #[test]
    fn the_table_agrees_for_all_pairs_of_bytes() {
        for left in 0..=255 {
            for right in 0..=255 {
                assert_eq!(
                    bases_equal(left, right),
                    SequenceUtil::basesEqual(left, right)
                );
            }
        }
    }
    /// The loop of the Java method.
    fn java_index(read: &[u8], adapter: &[u8], min_match: i32, rate: f64) -> i32 {
        let size = read.len() as i32;
        let mut start = size.wrapping_sub(min_match);
        if size < min_match {
            return NO_MATCH;
        }
        'next: while start >= 0 {
            let length = size.wrapping_sub(start).min(adapter.len() as i32);
            let allowed = (f64::from(length) * rate) as i32;
            let mut differences = 0;
            for i in 0..length {
                let a = adapter[i as usize];
                if !SequenceUtil::isNoCall(a)
                    && !SequenceUtil::basesEqual(a, read[(start + i) as usize])
                {
                    differences += 1;
                    if differences > allowed {
                        start -= 1;
                        continue 'next;
                    }
                }
            }
            return start;
        }
        NO_MATCH
    }
    #[test]
    fn blocks_give_the_index_of_the_java_loop() {
        let alphabet = b"ACGTACGTACGTNn.acgtRYM=\x7f\x80\xff";
        let mut seed = 7_u32;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (seed >> 8) as usize % n
        };
        let mut found = 0;
        for round in 0..20_000 {
            let letters = [2, 4, alphabet.len()][round % 3];
            let adapter: Vec<u8> = (0..random(70)).map(|_| alphabet[random(letters)]).collect();
            let mut read: Vec<u8> = (0..random(90)).map(|_| alphabet[random(letters)]).collect();
            read.extend(&adapter[..random(adapter.len() + 1)]);
            let min_match = random(16) as i32 - 2;
            let rate = [0., 0.1, 0.25, 0.5, 1., -0.1, f64::NAN][random(7)];
            let expected = java_index(&read, &adapter, min_match, rate);
            let actual = ClippingUtility::findIndexOfClipSequence(
                Some(&read),
                Some(&adapter),
                min_match,
                rate,
            );
            assert_eq!(actual.unwrap(), expected);
            found += usize::from(expected != NO_MATCH);
        }
        assert!((5_000..19_000).contains(&found), "{found}");
    }
    #[test]
    fn last_start_and_invalid_minimum() {
        assert_eq!(
            ClippingUtility::findIndexOfClipSequence(Some(b"ACAC"), Some(b"AC"), 2, 0.).unwrap(),
            2
        );
        assert_eq!(
            ClippingUtility::findIndexOfClipSequence(Some(b"A"), Some(b"B"), -1, 0.).unwrap(),
            2
        );
        assert_eq!(
            ClippingUtility::findIndexOfClipSequence(None, None, -1, 0.).unwrap(),
            -1
        );
    }
    #[test]
    fn rejects_bad_template_only_when_an_adapter_is_seen() {
        assert!(
            ClippingUtility::findAdapterPairAndIndexForSingleRead(None, 1, 0., 3, Some(&[]))
                .unwrap()
                .is_none()
        );
        assert!(
            ClippingUtility::findAdapterPairAndIndexForSingleRead(None, 1, 0., 3, Some(&[None]))
                .is_err()
        );
    }
    #[test]
    fn same_record_can_be_clipped_twice() {
        let a = read(b"ACGT");
        assert!(ClippingUtility::attemptOneSidedMatch(Some(&a), Some(&a), 2, -1, 2).unwrap());
        assert_eq!(a.borrow().getIntegerAttribute("XT").unwrap(), Some(3));
    }
    #[test]
    fn tag_survives_failure_on_second_read() {
        let a = read(b"ACGT");
        assert!(ClippingUtility::attemptOneSidedMatch(Some(&a), None, 2, -1, 2).is_err());
        assert_eq!(a.borrow().getIntegerAttribute("XT").unwrap(), Some(3));
    }
    #[test]
    fn reverse_is_a_copy() {
        let a = read(b"ACG");
        let mut r = a.borrow_mut();
        r.setReadNegativeStrandFlag(true);
        assert!(
            matches!(ClippingUtility::getReadBases(Some(&r)).unwrap(),Some(Cow::Owned(b))if b==b"CGT")
        );
        assert_eq!(r.tryGetReadBases().unwrap(), Some(b"ACG".as_slice()));
    }
}
