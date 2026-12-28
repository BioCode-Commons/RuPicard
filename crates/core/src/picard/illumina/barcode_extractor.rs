//! Port of picard/illumina/BarcodeExtractor.java (owner: T33C).
#![allow(non_snake_case)]

use super::{
    barcode_metric::BarcodeMetric,
    distance_metric::DistanceMetric,
    parser::{read_structure::ReadStructure, read_type::ReadType},
};
use crate::picard::util::{
    barcode_edit_distance_query::{BarcodeEditDistanceQuery, SharedRows},
    graph_utils::{GraphKey, map_order_with_capacity},
};
use ruhtsjdk::htsjdk::samtools::util::StringUtil;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{any::Any, cell::RefCell, cmp::Ordering, collections::HashMap, rc::Rc};

use rupicard_jdk::java::lang::j_str::JStr;
use rupicard_jdk::java::util::hash_map::ComparableHashMap;
pub type MetricRef = Rc<RefCell<BarcodeMetric>>;
type MetricEntry = (Option<JStr>, Option<MetricRef>);
type Lookup = HashMap<i32, Vec<(ByteString, Rc<BarcodeMatch>)>>;

fn error(class: &'static str, text: &str) -> JavaException {
    JavaException {
        class,
        message: Some(text.into()),
    }
}
fn null(text: &str) -> JavaException {
    error("java.lang.NullPointerException", text)
}

/// HashMap retains the old bucket count and tree shape after removal.
/// Keep that state in the same table as the caller's metric references.
#[derive(Default)]
pub struct MetricMap {
    entries: ComparableHashMap<Option<JStr>, Option<MetricRef>>,
}

impl std::fmt::Debug for MetricMap {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_map().entries(self.entries.entrySet()).finish()
    }
}

impl MetricMap {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn get(&self, key: Option<&JStr>) -> Option<MetricRef> {
        self.entries.get(&key.cloned()).cloned().flatten()
    }
    pub fn put(&mut self, key: Option<JStr>, value: Option<MetricRef>) -> Option<MetricRef> {
        self.entries.put(key, value).flatten()
    }
    pub fn remove(&mut self, key: Option<&JStr>) -> Option<MetricRef> {
        self.entries.remove(&key.cloned()).flatten()
    }
    pub fn entrySet(&self) -> Vec<MetricEntry> {
        self.entries
            .entrySet()
            .map(|(key, value)| (key.clone(), value.clone()))
            .collect()
    }
}

#[derive(Debug, Default)]
pub struct BarcodeMatch {
    matched: bool,
    barcode: Option<String>,
    mismatches: i32,
    mismatches_to_second_best: i32,
}
impl BarcodeMatch {
    pub fn isMatched(&self) -> bool {
        self.matched
    }
    pub fn getBarcode(&self) -> Option<&str> {
        self.barcode.as_deref()
    }
    pub fn getMismatches(&self) -> i32 {
        self.mismatches
    }
    pub fn getMismatchesToSecondBest(&self) -> i32 {
        self.mismatches_to_second_best
    }
}

/// Decode each row separately. Java consumes a malformed surrogate encoding
/// as one replacement character, even when its third byte is missing.
fn append_utf8(out: &mut String, mut bytes: &[u8]) {
    while !bytes.is_empty() {
        match std::str::from_utf8(bytes) {
            Ok(s) => {
                out.push_str(s);
                return;
            }
            Err(e) => {
                let (valid, tail) = bytes.split_at(e.valid_up_to());
                out.push_str(std::str::from_utf8(valid).unwrap());
                out.push('\u{fffd}');
                let width = match tail {
                    [0xed, 0xa0..=0xbf, 0x80..=0xbf, ..] => 3,
                    [0xed, 0xa0..=0xbf, ..] => 2,
                    _ => e.error_len().unwrap_or(tail.len()),
                };
                bytes = &tail[width..];
            }
        }
    }
}

#[derive(Debug)]
pub struct ByteString {
    bytes: SharedRows,
    hash: i32,
}
impl ByteString {
    pub fn new(bytes: Option<&SharedRows>) -> JResult<Self> {
        let rows = bytes
            .ok_or_else(|| null(r#"Cannot read the array length because "bytes" is null"#))?
            .borrow()
            .clone();
        let mut hash = 0_i32;
        for row in &rows {
            let row = row.as_ref().ok_or_else(|| {
                null(r#"Cannot read the array length because "<local7>" is null"#)
            })?;
            for &b in row.borrow().iter() {
                hash = hash.wrapping_mul(31).wrapping_add(i32::from(b as i8));
            }
        }
        Ok(Self {
            bytes: Rc::new(RefCell::new(rows)),
            hash,
        })
    }
    pub fn hashCode(&self) -> i32 {
        self.hash
    }
    pub fn equals(&self, obj: Option<&dyn Any>) -> bool {
        obj.and_then(|o| o.downcast_ref::<Self>())
            .is_some_and(|other| self.hash == other.hash && self.bytes == other.bytes)
    }
    pub fn toString(&self) -> String {
        let mut s = String::new();
        for row in self.bytes.borrow().iter().flatten() {
            append_utf8(&mut s, row.borrow());
        }
        s
    }
}

// An insertion index gives a stable local tie break only for distinct,
// non-comparable keys with identical hashes inside a tree bin.
#[derive(PartialEq)]
struct SetKey {
    i: usize,
    hash: i32,
}
impl GraphKey for SetKey {
    fn graph_hash(&self) -> i32 {
        self.hash
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        self.i.cmp(&other.i)
    }
}

#[derive(Debug)]
pub struct BarcodeExtractor {
    metrics: Rc<RefCell<MetricMap>>,
    no_match: MetricRef,
    barcodes: Vec<ByteString>,
    max_no_calls: i32,
    max_mismatches: i32,
    min_mismatch_delta: i32,
    minimum_base_quality: i32,
    distance_mode: Option<DistanceMetric>,
    lookup: RefCell<Lookup>,
}

impl BarcodeExtractor {
    const INITIAL_LOOKUP_SIZE: usize = 4096;
    /// The input map is consumed in values() order. Its keys are not consulted.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        values: Option<&[Option<MetricRef>]>,
        no_match: Option<&MetricRef>,
        structure: Option<&ReadStructure>,
        max_no_calls: i32,
        max_mismatches: i32,
        min_mismatch_delta: i32,
        minimum_base_quality: i32,
        distance_mode: Option<DistanceMetric>,
    ) -> JResult<Self> {
        let names = Self::generateNoMatchBarcode(structure)?;
        let mut perfect = vec![None; names.len()];
        let mut index = 0;
        for d in structure
            .expect("validated read structure")
            .descriptors()
            .iter()
            .flatten()
        {
            if d.read_type == Some(ReadType::Barcode) {
                perfect[index] =
                    Some(
                        crate::picard::illumina::parser::read_data::SharedBytes::new(
                            vec![60; d.length as usize],
                        ),
                    );
                index += 1;
            }
        }
        let perfect = Rc::new(RefCell::new(perfect));
        let mut display = String::new();
        for name in &names {
            if !display.is_empty() {
                display.push('-');
            }
            display.push_str(name.as_deref().unwrap_or("null"));
        }
        let seqs = names.iter().map(Option::as_deref).collect::<Vec<_>>();
        let unmatched = BarcodeMetric::new(None, None, Some(&display), Some(&seqs))?;
        let values = values.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Map.size()" because "barcodeToMetrics" is null"#)
        })?;
        let mut metrics = MetricMap::new();
        let mut unique: Vec<Option<ByteString>> = Vec::new();
        let mut seen: HashMap<i32, Vec<usize>> = HashMap::new();
        let mut keys = Vec::new();
        for v in values {
            let item = v.as_ref().ok_or_else(|| {
                null(r#"Cannot read field "barcodeBytes" because "metric" is null"#)
            })?;
            let metric = item.borrow();
            let bytes = ByteString::new(metric.barcodeBytes.as_ref())?;
            let bucket = seen.entry(bytes.hash).or_default();
            if !bucket
                .iter()
                .any(|&i| bytes.equals(Some(unique[i].as_ref().unwrap())))
            {
                let i = unique.len();
                bucket.push(i);
                keys.push(SetKey {
                    i,
                    hash: bytes.hash,
                });
                unique.push(Some(bytes));
            }
            metrics.put(metric.BARCODE_WITHOUT_DELIMITER.clone(), Some(item.clone()));
        }
        let barcodes = map_order_with_capacity(&keys, values.len())
            .into_iter()
            .map(|i| unique[i].take().unwrap())
            .collect();
        let result = Self {
            metrics: Rc::new(RefCell::new(metrics)),
            no_match: Rc::new(RefCell::new(unmatched)),
            barcodes,
            max_no_calls,
            max_mismatches,
            min_mismatch_delta,
            minimum_base_quality,
            distance_mode,
            lookup: RefCell::new(HashMap::with_capacity(Self::INITIAL_LOOKUP_SIZE)),
        };
        for item in values.iter().flatten() {
            result.populate(&item.borrow(), &perfect)?;
        }
        let no_match = no_match.ok_or_else(|| {
            null(r#"Cannot read field "barcodeBytes" because "noMatchMetric" is null"#)
        })?;
        result.populate(&no_match.borrow(), &perfect)?;
        Ok(result)
    }

    fn populate(&self, metric: &BarcodeMetric, perfect: &SharedRows) -> JResult<()> {
        let rows = metric.barcodeBytes.as_ref();
        let hit = self.calculateBarcodeMatch(rows, Some(perfect), true)?;
        self.cache(ByteString::new(rows)?, hit);
        Ok(())
    }
    fn cache(&self, key: ByteString, hit: Rc<BarcodeMatch>) {
        let mut table = self.lookup.borrow_mut();
        let bucket = table.entry(key.hash).or_default();
        if let Some((_, value)) = bucket.iter_mut().find(|(k, _)| k.equals(Some(&key))) {
            *value = hit;
        } else {
            bucket.push((key, hit));
        }
    }
    pub fn getMetrics(&self) -> Rc<RefCell<MetricMap>> {
        self.metrics.clone()
    }
    pub fn getNoMatchMetric(&self) -> MetricRef {
        self.no_match.clone()
    }
    pub fn findBestBarcode(
        &self,
        reads: Option<&SharedRows>,
        scores: Option<&SharedRows>,
        inline: bool,
    ) -> JResult<Rc<BarcodeMatch>> {
        if !Self::areAllQualitiesAboveMinimum(scores, self.minimum_base_quality)? {
            return self.calculateBarcodeMatch(reads, scores, inline);
        }
        let key = ByteString::new(reads)?;
        if let Some(hit) = self
            .lookup
            .borrow()
            .get(&key.hash)
            .and_then(|bucket| bucket.iter().find(|(k, _)| k.equals(Some(&key))))
        {
            return Ok(hit.1.clone());
        }
        let hit = self.calculateBarcodeMatch(reads, scores, inline)?;
        if hit.isMatched() {
            self.cache(key, hit.clone());
        }
        Ok(hit)
    }

    pub fn calculateBarcodeMatch(
        &self,
        reads: Option<&SharedRows>,
        scores: Option<&SharedRows>,
        inline: bool,
    ) -> JResult<Rc<BarcodeMatch>> {
        let reads = reads
            .ok_or_else(|| null(r#"Cannot read the array length because "<local8>" is null"#))?;
        let mut total = 0_i32;
        let mut no_calls = 0_i32;
        for read in reads.borrow().iter() {
            let row = read
                .as_ref()
                .ok_or_else(|| null(r#"Cannot read the array length because "bc" is null"#))?
                .borrow();
            total = total.wrapping_add(row.len() as i32);
            for &base in row.iter() {
                if SequenceUtil::isNoCall(base) {
                    no_calls = no_calls.wrapping_add(1);
                }
                if inline && no_calls > self.max_no_calls {
                    return Ok(Rc::new(BarcodeMatch {
                        mismatches: total,
                        barcode: Some(String::new()),
                        ..Default::default()
                    }));
                }
            }
        }
        let mut best = None;
        let mut distance = total.wrapping_add(1);
        let mut second = distance;
        for barcode in &self.barcodes {
            let cutoff = self
                .max_mismatches
                .min(distance)
                .wrapping_add(self.min_mismatch_delta);
            let query = BarcodeEditDistanceQuery::new(
                Some(barcode.bytes.clone()),
                Some(reads.clone()),
                scores.cloned(),
                self.minimum_base_quality,
                cutoff,
            );
            let mode=self.distance_mode.ok_or_else(||null(r#"Cannot invoke "picard.illumina.DistanceMetric.distance(picard.util.BarcodeEditDistanceQuery)" because "this.distanceMode" is null"#))?;
            let d = mode.distance(Some(&query))?;
            if d < distance {
                if best.is_some() {
                    second = distance;
                }
                distance = d;
                best = Some(barcode.toString());
            } else if d < second {
                second = d;
            }
        }
        let matched = best.is_some()
            && no_calls <= self.max_no_calls
            && distance <= self.max_mismatches
            && second.wrapping_sub(distance) >= self.min_mismatch_delta;
        let barcode = if matched {
            best
        } else if !inline && no_calls.wrapping_add(distance) < total && best.is_some() {
            best.map(|s| s.to_lowercase())
        } else {
            distance = total;
            Some(String::new())
        };
        Ok(Rc::new(BarcodeMatch {
            matched,
            barcode,
            mismatches: distance,
            mismatches_to_second_best: second,
        }))
    }

    pub fn updateMetrics(
        hit: Option<&BarcodeMatch>,
        pf: bool,
        metrics: Option<&MetricMap>,
        no_match: Option<&MetricRef>,
    ) -> JResult<()> {
        let hit =
            hit.ok_or_else(|| null(r#"Cannot read field "matched" because "match" is null"#))?;
        let entry = if hit.matched {
            let metrics = metrics.ok_or_else(|| {
                null(r#"Cannot invoke "java.util.Map.get(Object)" because "metrics" is null"#)
            })?;
            metrics
                .get(hit.getBarcode().map(JStr::from).as_ref())
                .ok_or_else(|| null(r#"Cannot read field "READS" because "matchMetric" is null"#))?
        } else {
            no_match
                .ok_or_else(|| {
                    null(r#"Cannot read field "READS" because "noMatchBarcodeMetric" is null"#)
                })?
                .clone()
        };
        let mut m = entry.borrow_mut();
        m.READS = m.READS.wrapping_add(1);
        if pf {
            m.PF_READS = m.PF_READS.wrapping_add(1);
        }
        if hit.matched && hit.mismatches == 0 {
            m.PERFECT_MATCHES = m.PERFECT_MATCHES.wrapping_add(1);
            if pf {
                m.PF_PERFECT_MATCHES = m.PF_PERFECT_MATCHES.wrapping_add(1);
            }
        } else if hit.matched && hit.mismatches == 1 {
            m.ONE_MISMATCH_MATCHES = m.ONE_MISMATCH_MATCHES.wrapping_add(1);
            if pf {
                m.PF_ONE_MISMATCH_MATCHES = m.PF_ONE_MISMATCH_MATCHES.wrapping_add(1);
            }
        }
        Ok(())
    }
    pub fn areAllQualitiesAboveMinimum(scores: Option<&SharedRows>, min: i32) -> JResult<bool> {
        if let Some(scores) = scores {
            for row in scores.borrow().iter() {
                let row = row.as_ref().ok_or_else(|| {
                    null(r#"Cannot read the array length because "<local6>" is null"#)
                })?;
                if row.borrow().iter().any(|&q| i32::from(q as i8) < min) {
                    return Ok(false);
                }
            }
        }
        Ok(true)
    }
    pub fn getMinimumBaseQuality(&self) -> i32 {
        self.minimum_base_quality
    }
    pub fn generateNoMatchBarcode(
        structure: Option<&ReadStructure>,
    ) -> JResult<Vec<Option<String>>> {
        let structure = structure.ok_or_else(|| {
            null(r#"Cannot read field "sampleBarcodes" because "inputReadStructure" is null"#)
        })?;
        let mut names = vec![None; structure.sample_barcodes.length() as usize];
        let mut index = 0;
        for item in structure.descriptors().iter() {
            let d = item
                .as_ref()
                .ok_or_else(|| null(r#"Cannot read field "type" because "d" is null"#))?;
            if d.read_type == Some(ReadType::Barcode) {
                let len = usize::try_from(d.length).map_err(|_| {
                    error(
                        "java.lang.NegativeArraySizeException",
                        &d.length.to_string(),
                    )
                })?;
                let name = StringUtil::repeatCharNTimes('N', len);
                let n = names.len();
                let slot = names.get_mut(index).ok_or_else(|| {
                    error(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        &format!("Index {index} out of bounds for length {n}"),
                    )
                })?;
                *slot = Some(name);
                index += 1;
            }
        }
        Ok(names)
    }
}

// Existing command adapter retained until the command is ported.
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_spi::functions::{Container, Key, Order, Step};

use super::barcode_metric::Metric;
use crate::helpers::{
    hts_illumina::{EXTRACT, integer},
    hts_records,
};
use crate::picard::cmdline::command_line_program::Clp;

pub(super) struct Extractor {
    order: Vec<i32>,
    max_no_calls: usize,
    max_distance: usize,
    delta: usize,
    min_q: usize,
}

pub(super) struct Hit {
    pub index: Option<usize>,
    pub label: String,
    pub distance: usize,
    pub second: usize,
}

impl Extractor {
    pub fn new<T: Transport>(clp: &mut Clp<'_, T>, metrics: &[Metric]) -> Result<Self, Fault> {
        // Picard BarcodeExtractor.ByteString computes this hash over the
        // concatenated bytes. The JVM supplies HashSet iteration order.
        let steps: Vec<_> = metrics
            .iter()
            .enumerate()
            .map(|(i, m)| {
                let hash = m
                    .sequence
                    .bytes()
                    .fold(0_i32, |h, b| h.wrapping_mul(31).wrapping_add(i32::from(b)));
                Step::Put(Key::Ticket { id: i as i32, hash })
            })
            .collect();
        let caps = hts_records::order_caps(clp.ch)?;
        let mut set = Order::new(Container::HashSet(Some(metrics.len() as i32)));
        let order = set.after(clp.ch, &caps, &steps);
        set.release(clp.ch)?;
        Ok(Self {
            order: order?,
            max_no_calls: integer(clp, EXTRACT, "MAX_NO_CALLS")?,
            max_distance: integer(clp, EXTRACT, "MAX_MISMATCHES")?,
            delta: integer(clp, EXTRACT, "MIN_MISMATCH_DELTA")?,
            min_q: integer(clp, EXTRACT, "MINIMUM_BASE_QUALITY")?,
        })
    }

    pub fn find(&self, metrics: &[Metric], bases: &[u8], qualities: &[u8]) -> Hit {
        let n = bases.len();
        let no_calls = bases.iter().filter(|&&b| SequenceUtil::isNoCall(b)).count();
        let lookup = qualities.iter().all(|&q| q as usize >= self.min_q);
        // Perfect barcodes and the no-call key are precomputed inline.
        if lookup && no_calls == n {
            return Hit {
                index: None,
                label: String::new(),
                distance: n,
                second: 0,
            };
        }
        let mut best = None;
        let mut distance = n + 1;
        let mut second = n + 1;
        for &index in &self.order {
            let limit = distance.min(self.max_distance) + self.delta;
            let mut d = 0;
            for ((&b, &q), expected) in bases
                .iter()
                .zip(qualities)
                .zip(metrics[index as usize].sequence.bytes())
            {
                if !SequenceUtil::isNoCall(b)
                    && (!SequenceUtil::basesEqual(b, expected) || (q as usize) < self.min_q)
                {
                    d += 1;
                    if d > limit {
                        break;
                    }
                }
            }
            if d < distance {
                second = distance;
                distance = d;
                best = Some(index as usize);
            } else {
                second = second.min(d);
            }
        }
        let mut label = String::new();
        if let Some(i) = best {
            let seq = &metrics[i].sequence;
            if no_calls <= self.max_no_calls
                && distance <= self.max_distance
                && second - distance >= self.delta
            {
                return Hit {
                    index: best,
                    label: seq.clone(),
                    distance,
                    second,
                };
            }
            if no_calls + distance < n && !(lookup && bases == seq.as_bytes()) {
                label = seq.to_ascii_lowercase();
            } else {
                distance = n;
            }
        } else {
            distance = n;
        }
        Hit {
            index: None,
            label,
            distance,
            second,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn rows(parts: &[&[u8]]) -> SharedRows {
        Rc::new(RefCell::new(
            parts
                .iter()
                .map(|b| {
                    Some(crate::picard::illumina::parser::read_data::SharedBytes::new(b.to_vec()))
                })
                .collect(),
        ))
    }
    fn metric(seq: &str) -> MetricRef {
        Rc::new(RefCell::new(
            BarcodeMetric::new(None, None, Some(seq), Some(&[Some(seq)])).unwrap(),
        ))
    }
    fn extractor(mode: DistanceMetric) -> (BarcodeExtractor, MetricRef) {
        let item = metric("AA");
        let structure = ReadStructure::parse(Some("1T2B")).unwrap();
        let value = BarcodeExtractor::new(
            Some(&[Some(item.clone())]),
            Some(&metric("NN")),
            Some(&structure),
            0,
            1,
            1,
            12,
            Some(mode),
        )
        .unwrap();
        (value, item)
    }

    #[test]
    fn metric_map_keeps_table_growth_across_removal_and_reinsertion() {
        // Distinct hashes in one bucket. The ninth and tenth puts grow the table,
        // so the next insert into this bin promotes its tree root.
        let keys = [
            "0000001e", "000000b6", "000000d8", "0000011d", "0000013f",
            "000001b5", "000001d7", "000001f9", "0000021c", "0000023e",
        ]
        .map(JStr::from);
        let mut map = MetricMap::new();
        let item = metric("AA");
        for key in &keys {
            map.put(Some(key.clone()), Some(item.clone()));
        }
        let removed = map.remove(Some(&keys[0])).unwrap();
        assert!(Rc::ptr_eq(&item, &removed));
        map.put(Some(keys[0].clone()), Some(removed));
        let observed: Vec<_> = map.entrySet().into_iter().map(|(k, _)| k.unwrap()).collect();
        assert_eq!(observed, [2, 1, 3, 4, 5, 6, 7, 8, 9, 0].map(|i| keys[i].clone()));
        map.put(None, None);
        assert!(map.remove(None).is_none());
        assert_eq!(map.entrySet().len(), keys.len());
    }

    #[test]
    fn byte_string_copies_only_outer_references_and_freezes_its_hash() {
        let table = rows(&[b"Aa"]);
        let key = ByteString::new(Some(&table)).unwrap();
        let other = ByteString::new(Some(&rows(&[b"BB"]))).unwrap();
        assert_eq!(key.hashCode(), other.hashCode());
        assert!(!key.equals(Some(&other)));
        assert!(!key.equals(Some(&1)));
        assert!(!key.equals(None));
        assert!(!key.equals(Some(&ByteString::new(Some(&rows(&[b"A", b"a"]))).unwrap())));
        let mut row = table.borrow()[0].clone().unwrap();
        table.borrow_mut()[0] = None;
        row.borrow_mut()[0] = b'C';
        assert_eq!(key.toString(), "Ca");
        assert_eq!(key.hashCode(), 2112);
        assert!(!key.equals(Some(&ByteString::new(Some(&rows(&[b"Ca"]))).unwrap())));
        assert_eq!(
            ByteString::new(Some(&rows(&[&[0xff]]))).unwrap().hashCode(),
            -1
        );
        assert_eq!(
            ByteString::new(Some(&rows(&[&[0xed, 0xa0, 0x80, b'A', 0xf1, 0x80]])))
                .unwrap()
                .toString(),
            "�A�"
        );
    }

    #[test]
    fn cache_retains_references_to_positive_and_prepopulated_negative_matches() {
        for mode in DistanceMetric::VALUES {
            let (extractor, _) = extractor(mode);
            for read in [b"AA", b"NN"] {
                let seq = rows(&[read]);
                let a = extractor.findBestBarcode(Some(&seq), None, false).unwrap();
                let b = extractor
                    .findBestBarcode(Some(&seq), Some(&rows(&[&[12, 12]])), true)
                    .unwrap();
                assert!(Rc::ptr_eq(&a, &b));
                let low = extractor
                    .findBestBarcode(Some(&seq), Some(&rows(&[&[12, 255]])), true)
                    .unwrap();
                assert!(!Rc::ptr_eq(&a, &low));
            }
        }
    }

    #[test]
    fn an_early_no_call_uses_the_length_of_rows_visited_so_far() {
        let (e, _) = extractor(DistanceMetric::HAMMING);
        let b = rows(&[b"NA", b"TT"]);
        let m = e.calculateBarcodeMatch(Some(&b), None, true).unwrap();
        assert_eq!(m.getMismatches(), 2);
        assert_eq!(m.getMismatchesToSecondBest(), 0);
        assert_eq!(m.getBarcode(), Some(""));
        assert!(!m.isMatched());
    }

    #[test]
    fn matching_does_not_count_until_the_separate_update_call() {
        let (e, item) = extractor(DistanceMetric::HAMMING);
        let map = e.getMetrics();
        assert!(Rc::ptr_eq(&map, &e.getMetrics()));
        assert!(Rc::ptr_eq(
            &map.borrow().get(Some(&JStr::from("AA"))).unwrap(),
            &item
        ));
        let hit = e
            .findBestBarcode(Some(&rows(&[b"AT"])), None, true)
            .unwrap();
        assert!(hit.isMatched());
        assert_eq!(item.borrow().READS, 0);
        BarcodeExtractor::updateMetrics(Some(&hit), true, Some(&map.borrow()), None).unwrap();
        assert_eq!(item.borrow().PF_ONE_MISMATCH_MATCHES, 1);
        assert_eq!(item.borrow().PERFECT_MATCHES, 0);
        assert_eq!(item.borrow().READS, 1);
        map.borrow_mut().remove(Some(&JStr::from("AA")));
        assert!(
            BarcodeExtractor::updateMetrics(Some(&hit), true, Some(&map.borrow()), None).is_err()
        );
        let fallback = e.getNoMatchMetric();
        assert_eq!(fallback.borrow().BARCODE, Some(JStr::from("NN")));
        BarcodeExtractor::updateMetrics(
            Some(&BarcodeMatch::default()),
            false,
            None,
            Some(&fallback),
        )
        .unwrap();
        assert_eq!(e.getNoMatchMetric().borrow().READS, 1);
        assert_eq!(fallback.borrow().PF_READS, 0);
    }
}
