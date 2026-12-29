//! Port of picard/illumina/BarcodeExtractor.java (owner: T33C).
#![allow(non_snake_case)]

use super::{
    barcode_metric::BarcodeMetric,
    distance_metric::DistanceMetric,
    parser::{read_structure::ReadStructure, read_type::ReadType},
};
use crate::helpers::{
    exceptions::{error, null},
    strings::decode_utf8,
};
use crate::picard::util::{
    barcode_edit_distance_query::BarcodeEditDistanceQuery,
    graph_utils::{GraphKey, map_order_with_capacity},
};
use ruhtsjdk::htsjdk::samtools::util::{SequenceUtil, StringUtil};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::{
    cmp::Ordering,
    collections::HashMap,
    hash::{Hash, Hasher},
    sync::{Arc, Mutex, MutexGuard},
};

/// Picard's command and its extractor hold the same metric objects.
pub type MetricRef = Arc<Mutex<BarcodeMetric>>;
type Lookup = HashMap<ByteString, Arc<BarcodeMatch>>;

pub(super) fn locked(metric: &MetricRef) -> MutexGuard<'_, BarcodeMetric> {
    metric.lock().unwrap_or_else(|e| e.into_inner())
}

/// The metrics by barcode, in the order of their first insertion.
#[derive(Default, Debug)]
pub struct MetricMap {
    index: HashMap<JStr, usize>,
    metrics: Vec<MetricRef>,
}
impl MetricMap {
    pub fn position(&self, key: &JStr) -> Option<usize> {
        self.index.get(key).copied()
    }
    pub fn values(&self) -> &[MetricRef] {
        &self.metrics
    }
    fn put(&mut self, key: JStr, value: MetricRef) {
        if let Some(&i) = self.index.get(&key) {
            self.metrics[i] = value;
        } else {
            self.index.insert(key, self.metrics.len());
            self.metrics.push(value);
        }
    }
}

// Equivalence: EQP-WORKER-COUNTS
/// The counts of one worker, in the order of the extractor's `MetricMap`.
#[derive(Debug)]
pub struct WorkerMetrics {
    pub barcodes: Vec<BarcodeMetric>,
    pub no_match: BarcodeMetric,
}

// Equivalence: EQP-BARCODE-LOOKUP
/// The matches that one worker found so far. Picard shares one map between its
/// threads. A match depends only on the bases, so both give the same results.
#[derive(Debug, Default)]
pub struct WorkerLookup {
    matches: HashMap<Vec<u8>, Arc<BarcodeMatch>>,
    key: Vec<u8>,
}

#[derive(Debug, Default)]
pub struct BarcodeMatch {
    matched: bool,
    barcode: String,
    mismatches: i32,
    mismatches_to_second_best: i32,
    /// The place of a matched barcode's metric in the extractor's map.
    metric: Option<usize>,
}
impl BarcodeMatch {
    pub fn isMatched(&self) -> bool {
        self.matched
    }
    pub fn getBarcode(&self) -> &str {
        &self.barcode
    }
    pub fn getMismatches(&self) -> i32 {
        self.mismatches
    }
    pub fn getMismatchesToSecondBest(&self) -> i32 {
        self.mismatches_to_second_best
    }
}

/// The bases of the barcode reads of one cluster, with Java's hash code.
#[derive(Debug)]
pub struct ByteString {
    bytes: Arc<[Vec<u8>]>,
    hash: i32,
}
impl ByteString {
    pub fn new(bytes: Arc<[Vec<u8>]>) -> Self {
        let hash = bytes.iter().flatten().fold(0_i32, |hash, &b| {
            hash.wrapping_mul(31).wrapping_add(i32::from(b as i8))
        });
        Self { bytes, hash }
    }
    pub fn hashCode(&self) -> i32 {
        self.hash
    }
    pub fn equals(&self, that: &Self) -> bool {
        self.hash == that.hash && self.bytes == that.bytes
    }
    pub fn toString(&self) -> String {
        // Java decodes each row separately.
        self.bytes.iter().map(|row| decode_utf8(row)).collect()
    }
}
impl PartialEq for ByteString {
    fn eq(&self, that: &Self) -> bool {
        self.equals(that)
    }
}
impl Eq for ByteString {}
impl Hash for ByteString {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.hash.hash(state);
    }
}

// The index stands for equals.
#[derive(PartialEq)]
struct SetKey {
    i: usize,
    hash: i32,
}
impl GraphKey for SetKey {
    fn graph_hash(&self) -> i32 {
        self.hash
    }
    fn graph_compare(&self, _: &Self) -> Ordering {
        // ByteString is not Comparable.
        Ordering::Equal
    }
}

/// Does not change after its construction, so all workers can use it.
#[derive(Debug)]
pub struct BarcodeExtractor {
    metrics: MetricMap,
    no_match: MetricRef,
    /// The distinct barcodes in the order of Java's HashSet.
    barcodes: Vec<ByteString>,
    max_no_calls: i32,
    max_mismatches: i32,
    min_mismatch_delta: i32,
    minimum_base_quality: i32,
    distance_mode: DistanceMetric,
    /// The matches of the barcodes themselves and of a read of no-calls. Those
    /// can be negative, while later matches are only kept if they are positive.
    lookup: Lookup,
}

// Equivalence: EQP-BARCODE-LOOKUP
fn append_rows<T: AsRef<[u8]>>(key: &mut Vec<u8>, rows: &[T]) {
    key.clear();
    for row in rows {
        let row = row.as_ref();
        key.extend_from_slice(&(row.len() as u32).to_le_bytes());
        key.extend_from_slice(row);
    }
}

impl BarcodeExtractor {
    /// The metrics come in the order of Picard's map. Its keys are not used.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        values: &[MetricRef],
        no_match: &MetricRef,
        structure: &ReadStructure,
        max_no_calls: i32,
        max_mismatches: i32,
        min_mismatch_delta: i32,
        minimum_base_quality: i32,
        distance_mode: DistanceMetric,
    ) -> JResult<Self> {
        let names = Self::generateNoMatchBarcode(structure)?;
        let perfect: Vec<_> = names.iter().map(|name| vec![60; name.len()]).collect();
        let display = JStr::from(names.join("-"));
        let names: Vec<_> = names.iter().map(|name| JStr::from(name.as_str())).collect();
        let unmatched = BarcodeMetric::new(None, None, &display, &names);

        let mut metrics = MetricMap::default();
        let mut unique: HashMap<ByteString, usize> = HashMap::new();
        let mut keys = Vec::new();
        let mut rows = Vec::new();
        for item in values {
            let metric = locked(item);
            let bytes = ByteString::new(metric.barcodeBytes.clone());
            let (i, hash) = (keys.len(), bytes.hash);
            unique.entry(bytes).or_insert_with(|| {
                keys.push(SetKey { i, hash });
                rows.push(metric.barcodeBytes.clone());
                i
            });
            let key = metric.BARCODE_WITHOUT_DELIMITER.clone().unwrap_or_default();
            metrics.put(key, item.clone());
        }
        let barcodes = map_order_with_capacity(&keys, values.len())
            .into_iter()
            .map(|i| ByteString::new(rows[i].clone()))
            .collect();
        let mut result = Self {
            metrics,
            no_match: Arc::new(Mutex::new(unmatched)),
            barcodes,
            max_no_calls,
            max_mismatches,
            min_mismatch_delta,
            minimum_base_quality,
            distance_mode,
            lookup: HashMap::new(),
        };
        let perfect: Vec<_> = perfect.iter().map(Vec::as_slice).collect();
        for item in values.iter().chain([no_match]) {
            let rows = locked(item).barcodeBytes.clone();
            let reads: Vec<_> = rows.iter().map(Vec::as_slice).collect();
            let hit = result.calculateBarcodeMatch(&reads, Some(&perfect), true)?;
            result.lookup.insert(ByteString::new(rows), Arc::new(hit));
        }
        Ok(result)
    }

    pub fn getMetrics(&self) -> &MetricMap {
        &self.metrics
    }
    pub fn getNoMatchMetric(&self) -> &MetricRef {
        &self.no_match
    }

    // Equivalence: EQP-WORKER-COUNTS
    /// Copies of all metrics without their counts, for one worker.
    pub fn worker_metrics(&self) -> WorkerMetrics {
        let copy = |metric: &MetricRef| locked(metric).copy();
        WorkerMetrics {
            barcodes: self.metrics.values().iter().map(copy).collect(),
            no_match: copy(&self.no_match),
        }
    }

    // Equivalence: EQP-BARCODE-LOOKUP
    pub fn worker_lookup(&self) -> WorkerLookup {
        let mut matches = HashMap::with_capacity(self.lookup.len());
        for (bytes, hit) in &self.lookup {
            let mut key = Vec::new();
            append_rows(&mut key, &bytes.bytes);
            matches.insert(key, hit.clone());
        }
        WorkerLookup {
            matches,
            key: Vec::new(),
        }
    }

    // Equivalence: EQP-BARCODE-LOOKUP
    pub fn findBestBarcode(
        &self,
        lookup: &mut WorkerLookup,
        reads: &[&[u8]],
        scores: Option<&[&[u8]]>,
        inline: bool,
    ) -> JResult<Arc<BarcodeMatch>> {
        if !Self::areAllQualitiesAboveMinimum(scores, self.minimum_base_quality) {
            return Ok(Arc::new(self.calculateBarcodeMatch(reads, scores, inline)?));
        }
        append_rows(&mut lookup.key, reads);
        if let Some(hit) = lookup.matches.get(&lookup.key) {
            return Ok(hit.clone());
        }
        let hit = Arc::new(self.calculateBarcodeMatch(reads, scores, inline)?);
        if hit.isMatched() {
            lookup.matches.insert(lookup.key.clone(), hit.clone());
        }
        Ok(hit)
    }

    pub fn calculateBarcodeMatch(
        &self,
        reads: &[&[u8]],
        scores: Option<&[&[u8]]>,
        inline: bool,
    ) -> JResult<BarcodeMatch> {
        let mut total = 0_i32;
        let mut no_calls = 0_i32;
        for read in reads {
            total = total.wrapping_add(read.len() as i32);
            no_calls += read.iter().filter(|&&b| SequenceUtil::isNoCall(b)).count() as i32;
            if inline && no_calls > self.max_no_calls && !read.is_empty() {
                return Ok(BarcodeMatch {
                    mismatches: total,
                    ..Default::default()
                });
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
                &barcode.bytes,
                reads,
                scores,
                self.minimum_base_quality,
                cutoff,
            );
            let d = self.distance_mode.distance(&query)?;
            if d < distance {
                if best.is_some() {
                    second = distance;
                }
                distance = d;
                best = Some(barcode);
            } else if d < second {
                second = d;
            }
        }
        let matched = best.is_some()
            && no_calls <= self.max_no_calls
            && distance <= self.max_mismatches
            && second.wrapping_sub(distance) >= self.min_mismatch_delta;
        let mut hit = BarcodeMatch {
            matched,
            mismatches: distance,
            mismatches_to_second_best: second,
            ..Default::default()
        };
        match best {
            Some(best) if matched => {
                hit.barcode = best.toString();
                hit.metric = self.metrics.position(&JStr::from(hit.barcode.as_str()));
            }
            Some(best) if !inline && no_calls.wrapping_add(distance) < total => {
                hit.barcode = best.toString().to_lowercase();
            }
            _ => hit.mismatches = total,
        }
        Ok(hit)
    }

    pub fn updateMetrics(hit: &BarcodeMatch, pf: bool, metrics: &mut WorkerMetrics) -> JResult<()> {
        let pf = i64::from(pf);
        if !hit.matched {
            let m = &mut metrics.no_match;
            m.READS = m.READS.wrapping_add(1);
            m.PF_READS = m.PF_READS.wrapping_add(pf);
            return Ok(());
        }
        // The key has no '-', so a barcode with this character is not found.
        let m = hit
            .metric
            .and_then(|i| metrics.barcodes.get_mut(i))
            .ok_or_else(|| null(r#"Cannot read field "READS" because "matchMetric" is null"#))?;
        m.READS = m.READS.wrapping_add(1);
        m.PF_READS = m.PF_READS.wrapping_add(pf);
        match hit.mismatches {
            0 => {
                m.PERFECT_MATCHES = m.PERFECT_MATCHES.wrapping_add(1);
                m.PF_PERFECT_MATCHES = m.PF_PERFECT_MATCHES.wrapping_add(pf);
            }
            1 => {
                m.ONE_MISMATCH_MATCHES = m.ONE_MISMATCH_MATCHES.wrapping_add(1);
                m.PF_ONE_MISMATCH_MATCHES = m.PF_ONE_MISMATCH_MATCHES.wrapping_add(pf);
            }
            _ => {}
        }
        Ok(())
    }

    pub fn areAllQualitiesAboveMinimum(scores: Option<&[&[u8]]>, min: i32) -> bool {
        let mut qualities = scores.unwrap_or_default().iter().copied().flatten();
        qualities.all(|&q| i32::from(q as i8) >= min)
    }
    pub fn getMinimumBaseQuality(&self) -> i32 {
        self.minimum_base_quality
    }
    pub fn generateNoMatchBarcode(structure: &ReadStructure) -> JResult<Vec<String>> {
        let barcodes = structure.descriptors().iter().flatten();
        barcodes
            .filter(|d| d.read_type == Some(ReadType::Barcode))
            .map(|d| {
                let length = usize::try_from(d.length).map_err(|_| {
                    error("java.lang.NegativeArraySizeException", d.length.to_string())
                })?;
                Ok(StringUtil::repeatCharNTimes('N', length))
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn key(rows: &[&[u8]]) -> ByteString {
        ByteString::new(rows.iter().map(|row| row.to_vec()).collect())
    }
    fn metric(seq: &str) -> MetricRef {
        let seq = JStr::from(seq);
        let rows = std::slice::from_ref(&seq);
        Arc::new(Mutex::new(BarcodeMetric::new(None, None, &seq, rows)))
    }
    fn extractor(mode: DistanceMetric) -> (BarcodeExtractor, MetricRef) {
        let item = metric("AA");
        let structure = ReadStructure::parse(Some("1T2B")).unwrap();
        let values = std::slice::from_ref(&item);
        let value =
            BarcodeExtractor::new(values, &metric("NN"), &structure, 0, 1, 1, 12, mode).unwrap();
        (value, item)
    }

    #[test]
    fn metric_map_keeps_table_growth_across_removal_and_reinsertion() {
        // Only the Java map used for ordering supports removal. Worker slots are permanent.
        use rupicard_jdk::java::util::hash_map::JavaHashMap;
        let keys = [
            "0000001e", "000000b6", "000000d8", "0000011d", "0000013f", "000001b5", "000001d7",
            "000001f9", "0000021c", "0000023e",
        ]
        .map(|key| Some(key.to_owned()));
        let mut map = JavaHashMap::new();
        let item = metric("AA");
        for key in &keys {
            map.put(key.clone(), Some(item.clone()));
        }
        let removed = map.remove(&keys[0]).flatten().unwrap();
        assert!(Arc::ptr_eq(&item, &removed));
        map.put(keys[0].clone(), Some(removed));
        let observed: Vec<_> = map.iter().map(|(k, _)| k).collect();
        assert_eq!(observed, [2, 1, 3, 4, 5, 6, 7, 8, 9, 0].map(|i| &keys[i]));
        map.put(None, None);
        assert!(map.remove(&None).unwrap().is_none());
        assert_eq!(map.len(), keys.len());
    }

    #[test]
    fn byte_string_compares_rows_and_decodes_each_of_them() {
        assert_eq!(key(&[b"Aa"]).hashCode(), key(&[b"BB"]).hashCode());
        assert!(!key(&[b"Aa"]).equals(&key(&[b"BB"])));
        assert!(!key(&[b"Aa"]).equals(&key(&[b"A", b"a"])));
        assert!(key(&[b"A", b"a"]).equals(&key(&[b"A", b"a"])));
        assert_eq!(key(&[b"Aa"]).hashCode(), 2112);
        assert_eq!(key(&[&[0xff]]).hashCode(), -1);
        assert_eq!(
            key(&[&[0xed, 0xa0, 0x80, b'A', 0xf1, 0x80]]).toString(),
            "\u{fffd}A\u{fffd}"
        );
    }

    #[test]
    fn lookup_retains_positive_and_prepopulated_negative_matches() {
        for mode in DistanceMetric::VALUES {
            let (extractor, _) = extractor(mode);
            let mut lookup = extractor.worker_lookup();
            for read in [b"AA", b"NN"] {
                let seq: [&[u8]; 1] = [read];
                let mut find = |scores: Option<&[&[u8]]>, inline| {
                    let hit = extractor.findBestBarcode(&mut lookup, &seq, scores, inline);
                    hit.unwrap()
                };
                let a = find(None, false);
                assert!(Arc::ptr_eq(&a, &find(Some(&[&[12, 12]]), true)));
                assert!(!Arc::ptr_eq(&a, &find(Some(&[&[12, 255]]), true)));
            }
        }
    }

    #[test]
    fn an_early_no_call_uses_the_length_of_rows_visited_so_far() {
        let (e, _) = extractor(DistanceMetric::HAMMING);
        let m = e.calculateBarcodeMatch(&[b"NA", b"TT"], None, true);
        let m = m.unwrap();
        assert_eq!(m.getMismatches(), 2);
        assert_eq!(m.getMismatchesToSecondBest(), 0);
        assert_eq!(m.getBarcode(), "");
        assert!(!m.isMatched());
    }

    #[test]
    fn matching_does_not_count_until_the_separate_update_call() {
        let (e, item) = extractor(DistanceMetric::HAMMING);
        assert!(Arc::ptr_eq(&e.getMetrics().values()[0], &item));
        let mut lookup = e.worker_lookup();
        let hit = e
            .findBestBarcode(&mut lookup, &[b"AT"], None, true)
            .unwrap();
        assert!(hit.isMatched());
        let mut metrics = e.worker_metrics();
        assert_eq!(metrics.barcodes[0].READS, 0);
        BarcodeExtractor::updateMetrics(&hit, true, &mut metrics).unwrap();
        assert_eq!(metrics.barcodes[0].PF_ONE_MISMATCH_MATCHES, 1);
        assert_eq!(metrics.barcodes[0].PERFECT_MATCHES, 0);
        assert_eq!(metrics.barcodes[0].READS, 1);
        assert_eq!(locked(&item).READS, 0);
        assert_eq!(metrics.no_match.BARCODE, Some(JStr::from("NN")));
        BarcodeExtractor::updateMetrics(&BarcodeMatch::default(), false, &mut metrics).unwrap();
        assert_eq!(metrics.no_match.READS, 1);
        assert_eq!(metrics.no_match.PF_READS, 0);
    }

    #[test]
    fn a_barcode_with_a_delimiter_has_no_metric() {
        let structure = ReadStructure::parse(Some("3B")).unwrap();
        let values = [metric("A-A")];
        let e = BarcodeExtractor::new(
            &values,
            &metric("NNN"),
            &structure,
            0,
            1,
            1,
            0,
            DistanceMetric::HAMMING,
        )
        .unwrap();
        let hit = e.calculateBarcodeMatch(&[b"A-A"], None, false).unwrap();
        assert!(hit.isMatched());
        let mut metrics = e.worker_metrics();
        let e = BarcodeExtractor::updateMetrics(&hit, true, &mut metrics).unwrap_err();
        assert_eq!(e.class, "java.lang.NullPointerException");
    }
}
