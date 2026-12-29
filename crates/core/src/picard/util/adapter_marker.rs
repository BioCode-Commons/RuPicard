/*
 * The MIT License
 *
 * Copyright (c) 2014 The Broad Institute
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
//! Port of picard/util/AdapterMarker.java (owner: U-ADAPTER).

use super::{
    adapter_pair::AdapterPair,
    clipping_utility::{self as clip, AdapterRef, ClippingUtility},
    graph_utils::{GraphKey, map_order},
};
use crate::helpers::exceptions::{self, null};
use ruhtsjdk::htsjdk::samtools::{
    ReservedTagConstants, SAMAttributeError, SAMRecord,
    util::{SequenceUtil, StringUtil, Tuple},
};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    cell::RefCell,
    cmp::Ordering,
    rc::Rc,
    sync::{Arc, Mutex, MutexGuard},
};

pub const DEFAULT_ADAPTER_LENGTH: i32 = 30;
pub const DEFAULT_PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN: i32 = 100;
pub const DEFAULT_NUM_ADAPTERS_TO_KEEP: i32 = 1;

pub type MarkerRead = Arc<Mutex<RefCell<SAMRecord>>>;
pub type MarkerAdapter = Arc<Mutex<TruncatedAdapterPair>>;
pub type MarkerArray = Arc<Mutex<Vec<Option<MarkerAdapter>>>>;

fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}
fn narrow(text: &JStr) -> Vec<u8> {
    text.as_units().iter().map(|&c| c as u8).collect()
}

#[derive(Clone, Debug)]
pub struct TruncatedAdapterPair {
    name: Option<JStr>,
    display_name: String,
    five: JStr,
    three: Option<JStr>,
    read_order: JStr,
    five_bytes: Vec<u8>,
    three_bytes: Option<Vec<u8>>,
    order_bytes: Vec<u8>,
}
#[allow(non_snake_case)]
impl TruncatedAdapterPair {
    pub fn new(name: Option<JStr>, three: Option<JStr>, read_order: Option<JStr>) -> JResult<Self> {
        let read_order = read_order
            .ok_or_else(|| null(r#"Cannot read the array length because "bases" is null"#))?;
        let three_bytes = three.as_ref().map(narrow);
        let order_bytes = narrow(&read_order);
        let mut five_bytes = order_bytes.clone();
        SequenceUtil::reverseComplementInPlace(&mut five_bytes);
        let five = JStr::from(StringUtil::bytesToString(&five_bytes));
        let display_name = name
            .as_ref()
            .map_or_else(|| "null".into(), JStr::to_string_lossy);
        Ok(Self {
            name,
            display_name,
            five,
            three,
            read_order,
            five_bytes,
            three_bytes,
            order_bytes,
        })
    }
    pub fn setName(&mut self, name: Option<JStr>) {
        self.display_name = name
            .as_ref()
            .map_or_else(|| "null".into(), JStr::to_string_lossy);
        self.name = name;
    }
    pub fn equals(&self, other: Option<&Self>) -> JResult<bool> {
        let Some(other) = other else { return Ok(false) };
        if std::ptr::eq(self, other) {
            return Ok(true);
        }
        if self.five != other.five {
            return Ok(false);
        }
        let three = self.three.as_ref().ok_or_else(|| {
            null(r#"Cannot invoke "String.equals(Object)" because "this.threePrime" is null"#)
        })?;
        Ok(Some(three) == other.three.as_ref())
    }
    pub fn hashCode(&self) -> JResult<i32> {
        let three = self.three.as_ref().ok_or_else(|| {
            null(r#"Cannot invoke "String.hashCode()" because "this.threePrime" is null"#)
        })?;
        Ok(self
            .five
            .hashCode()
            .wrapping_mul(31)
            .wrapping_add(three.hashCode()))
    }
    pub fn toString(&self) -> JStr {
        let empty = JStr::from("null");
        let mut text = JStr::from("TruncatedAdapterPair{fivePrimeReadOrder='");
        text.push_jstr(&self.read_order);
        text.push_str("', threePrime='");
        text.push_jstr(self.three.as_ref().unwrap_or(&empty));
        text.push_str("', name='");
        text.push_jstr(self.name.as_ref().unwrap_or(&empty));
        text.push_str("'}");
        text
    }
}
#[allow(non_snake_case)]
impl AdapterPair for TruncatedAdapterPair {
    fn get3PrimeAdapter(&self) -> Option<&JStr> {
        self.three.as_ref()
    }
    fn get5PrimeAdapter(&self) -> Option<&JStr> {
        Some(&self.five)
    }
    fn get3PrimeAdapterInReadOrder(&self) -> Option<&JStr> {
        self.three.as_ref()
    }
    fn get5PrimeAdapterInReadOrder(&self) -> Option<&JStr> {
        Some(&self.read_order)
    }
    fn get3PrimeAdapterBytes(&mut self) -> Option<&mut [u8]> {
        self.three_bytes.as_deref_mut()
    }
    fn get5PrimeAdapterBytes(&mut self) -> Option<&mut [u8]> {
        Some(&mut self.five_bytes)
    }
    fn get3PrimeAdapterBytesInReadOrder(&mut self) -> Option<&mut [u8]> {
        self.three_bytes.as_deref_mut()
    }
    fn get5PrimeAdapterBytesInReadOrder(&mut self) -> Option<&mut [u8]> {
        Some(&mut self.order_bytes)
    }
    fn getName(&self) -> &str {
        &self.display_name
    }
}

#[derive(Clone, PartialEq, Eq)]
struct Key {
    hash: i32,
    five: JStr,
    three: JStr,
}
impl GraphKey for Key {
    fn graph_hash(&self) -> i32 {
        self.hash
    }
    fn graph_compare(&self, _: &Self) -> Ordering {
        // Adapter pairs are not Comparable.
        Ordering::Equal
    }
}
fn key(adapter: Option<&MarkerAdapter>) -> JResult<Option<Key>> {
    adapter
        .map(|a| {
            let a = lock(a);
            Ok(Key {
                hash: a.hashCode()?,
                five: a.five.clone(),
                three: a.three.clone().unwrap_or_default(),
            })
        })
        .transpose()
}
pub type MarkerProgress = (bool, i32, usize, usize, Vec<(Option<MarkerAdapter>, i32)>);
type Votes = Vec<(Option<Key>, Option<MarkerAdapter>, i32)>;
type SavedReads = Vec<(Option<Key>, Vec<Option<MarkerRead>>)>;
struct State {
    keep: i32,
    threshold: i32,
    single: i32,
    pair: i32,
    single_rate: f64,
    pair_rate: f64,
    reached: bool,
    seen: i32,
    votes: Votes,
    previous: SavedReads,
    adapters: MarkerArray,
}
pub struct AdapterMarker {
    state: Mutex<State>,
}
/// Equivalent to the anonymous reverse comparator in tallyFoundAdapter.
pub struct AdapterCountComparator;
impl AdapterCountComparator {
    pub fn compare(first: Option<i32>, second: Option<i32>) -> JResult<i32> {
        let b=second.ok_or_else(||null(r#"Cannot invoke "java.lang.Integer.compareTo(java.lang.Integer)" because "integer2" is null"#))?;
        let a = first
            .ok_or_else(|| null(r#"Cannot read field "value" because "<parameter1>" is null"#))?;
        Ok(b.cmp(&a) as i32)
    }
}

// ClippingUtility operates on call-local views. Resolve the returned identity
// against the same array snapshot, including after another thread prunes.
struct Snapshot {
    originals: Vec<Option<MarkerAdapter>>,
    views: Vec<Option<AdapterRef>>,
}
impl Snapshot {
    fn new(array: MarkerArray) -> Self {
        let originals = lock(&array).clone();
        let views = originals
            .iter()
            .map(|a| {
                a.as_ref()
                    .map(|p| AdapterRef::Other(Rc::new(RefCell::new(lock(p).clone()))))
            })
            .collect();
        Self { originals, views }
    }
    fn resolve(&self, found: &AdapterRef) -> MarkerAdapter {
        self.views
            .iter()
            .zip(&self.originals)
            .find_map(|(view, original)| {
                view.as_ref()
                    .filter(|v| v.ptr_eq(found))
                    .and(original.clone())
            })
            .expect("ClippingUtility returns an element of the same adapter array")
    }
}

#[allow(non_snake_case)]
impl AdapterMarker {
    pub fn new(original: clip::Adapters<'_>) -> JResult<Self> {
        Self::with_length(DEFAULT_ADAPTER_LENGTH, original)
    }
    pub fn with_length(length: i32, original: clip::Adapters<'_>) -> JResult<Self> {
        let inputs = original
            .ok_or_else(|| null(r#"Cannot read the array length because "<local4>" is null"#))?;
        let mut unique: Vec<TruncatedAdapterPair> = Vec::new();
        for item in inputs {
            let p = Self::makeTruncatedAdapterPair(item.as_ref(), length)?;
            let mut duplicate = None;
            for (i, a) in unique.iter().enumerate() {
                if p.equals(Some(a))? {
                    duplicate = Some(i);
                    break;
                }
            }
            if let Some(i) = duplicate {
                let old = &mut unique[i];
                let mut label = JStr::from(old.getName());
                label.push_str("|");
                match item.as_ref().expect("null input rejected above") {
                    AdapterRef::Illumina(id) => label.push_str(id.name()),
                    AdapterRef::Other(pair) => label.push_str(pair.borrow().getName()),
                }
                old.setName(Some(label));
            } else {
                unique.push(p)
            }
        }
        let adapters = unique
            .into_iter()
            .map(|p| Some(Arc::new(Mutex::new(p))))
            .collect();
        Ok(Self {
            state: Mutex::new(State {
                keep: DEFAULT_NUM_ADAPTERS_TO_KEEP,
                threshold: DEFAULT_PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN,
                single: clip::MIN_MATCH_BASES,
                pair: clip::MIN_MATCH_PE_BASES,
                single_rate: clip::MAX_ERROR_RATE,
                pair_rate: clip::MAX_PE_ERROR_RATE,
                reached: false,
                seen: 0,
                votes: Vec::new(),
                previous: Vec::new(),
                adapters: Arc::new(Mutex::new(adapters)),
            }),
        })
    }
    pub fn getNumAdaptersToKeep(&self) -> i32 {
        lock(&self.state).keep
    }
    pub fn setNumAdaptersToKeep(&self, n: i32) -> JResult<&Self> {
        if n <= 0 {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                format!("numAdaptersToKeep should be positive: {n}"),
            ));
        }
        lock(&self.state).keep = n;
        Ok(self)
    }
    pub fn getThresholdForSelectingAdaptersToKeep(&self) -> i32 {
        lock(&self.state).threshold
    }
    pub fn setThresholdForSelectingAdaptersToKeep(&self, n: i32) -> &Self {
        lock(&self.state).threshold = n;
        self
    }
    pub fn getMinSingleEndMatchBases(&self) -> i32 {
        lock(&self.state).single
    }
    pub fn setMinSingleEndMatchBases(&self, n: i32) -> &Self {
        lock(&self.state).single = n;
        self
    }
    pub fn getMinPairMatchBases(&self) -> i32 {
        lock(&self.state).pair
    }
    pub fn setMinPairMatchBases(&self, n: i32) -> &Self {
        lock(&self.state).pair = n;
        self
    }
    pub fn getMaxSingleEndErrorRate(&self) -> f64 {
        lock(&self.state).single_rate
    }
    pub fn setMaxSingleEndErrorRate(&self, n: f64) -> &Self {
        lock(&self.state).single_rate = n;
        self
    }
    pub fn getMaxPairErrorRate(&self) -> f64 {
        lock(&self.state).pair_rate
    }
    pub fn setMaxPairErrorRate(&self, n: f64) -> &Self {
        lock(&self.state).pair_rate = n;
        self
    }

    pub fn adapterTrimIlluminaSingleRead(
        &self,
        read: Option<&MarkerRead>,
    ) -> JResult<Option<MarkerAdapter>> {
        self.adapterTrimIlluminaSingleReadWithThresholds(
            read,
            self.getMinSingleEndMatchBases(),
            self.getMaxSingleEndErrorRate(),
        )
    }
    pub fn findAdapterPairAndIndexForSingleRead(
        &self,
        read: Option<&[u8]>,
        template: i32,
    ) -> JResult<Option<Tuple<MarkerAdapter, i32>>> {
        self.findAdapterPairAndIndexForSingleReadWithThresholds(
            read,
            self.getMinSingleEndMatchBases(),
            self.getMaxSingleEndErrorRate(),
            template,
        )
    }
    pub fn adapterTrimIlluminaPairedReads(
        &self,
        first: Option<&MarkerRead>,
        second: Option<&MarkerRead>,
    ) -> JResult<Option<MarkerAdapter>> {
        self.adapterTrimIlluminaPairedReadsWithThresholds(
            first,
            second,
            self.getMinPairMatchBases(),
            self.getMaxPairErrorRate(),
        )
    }
    pub fn adapterTrimIlluminaSingleReadWithThresholds(
        &self,
        read: Option<&MarkerRead>,
        min: i32,
        rate: f64,
    ) -> JResult<Option<MarkerAdapter>> {
        let found = self.mark_single(read, min, rate)?;
        self.tallyAndFixAdapters(found.as_ref(), Some(&[read.cloned()]))?;
        Ok(found)
    }
    fn mark_single(
        &self,
        read: Option<&MarkerRead>,
        min: i32,
        rate: f64,
    ) -> JResult<Option<MarkerAdapter>> {
        let snapshot = Snapshot::new(self.getAdapters());
        let r = read.map(|record| lock(record));
        let candidate = ClippingUtility::adapterTrimIlluminaSingleReadWithThresholds(
            r.as_deref(),
            min,
            rate,
            Some(&snapshot.views),
        )?;
        Ok(candidate.as_ref().map(|v| snapshot.resolve(v)))
    }
    pub fn findAdapterPairAndIndexForSingleReadWithThresholds(
        &self,
        read: Option<&[u8]>,
        min: i32,
        rate: f64,
        template: i32,
    ) -> JResult<Option<Tuple<MarkerAdapter, i32>>> {
        let snapshot = Snapshot::new(self.getAdapters());
        let result = ClippingUtility::findAdapterPairAndIndexForSingleRead(
            read,
            min,
            rate,
            template,
            Some(&snapshot.views),
        )?;
        let Some(pair) = result else { return Ok(None) };
        let adapter = snapshot.resolve(&pair.a);
        let mut state = lock(&self.state);
        if !state.reached {
            Self::tallyFoundAdapter(&mut state, Some(&adapter), false)?
        }
        Ok(Some(Tuple::new(adapter, pair.b)))
    }
    pub fn tallyAndFixAdapters(
        &self,
        adapter: Option<&MarkerAdapter>,
        reads: Option<&[Option<MarkerRead>]>,
    ) -> JResult<()> {
        let Some(found) = adapter else { return Ok(()) };
        let mut state = lock(&self.state);
        if state.reached {
            return Ok(());
        }
        let k = key(Some(found))?;
        let i = if let Some(i) = state.previous.iter().position(|entry| entry.0 == k) {
            i
        } else {
            let i = state.previous.len();
            state.previous.push((k, Vec::new()));
            i
        };
        // Even a disabled threshold still stores these read references.
        let list = reads.ok_or_else(|| {
            null(r#"Cannot read the array length because "<parameter1>" is null"#)
        })?;
        state.previous[i].1.extend_from_slice(list);
        Self::tallyFoundAdapter(&mut state, Some(found), true)
    }
    pub fn adapterTrimIlluminaPairedReadsWithThresholds(
        &self,
        first: Option<&MarkerRead>,
        second: Option<&MarkerRead>,
        min: i32,
        rate: f64,
    ) -> JResult<Option<MarkerAdapter>> {
        let found = self.mark_pair(first, second, min, rate)?;
        self.tallyAndFixAdapters(found.as_ref(), Some(&[first.cloned(), second.cloned()]))?;
        Ok(found)
    }
    fn mark_pair(
        &self,
        first: Option<&MarkerRead>,
        second: Option<&MarkerRead>,
        min: i32,
        rate: f64,
    ) -> JResult<Option<MarkerAdapter>> {
        let snapshot = Snapshot::new(self.getAdapters());
        let apply = |x, y| {
            ClippingUtility::adapterTrimIlluminaPairedReadsWithThresholds(
                x,
                y,
                min,
                rate,
                Some(&snapshot.views),
            )
        };
        // Lock distinct records in a consistent order. Release them before
        // the repair phase, which may revisit either record.
        let ret = match (first, second) {
            (Some(a), Some(b)) if Arc::ptr_eq(a, b) => {
                let r = lock(a);
                apply(Some(&r), Some(&r))?
            }
            (Some(a), Some(b)) if Arc::as_ptr(a) > Arc::as_ptr(b) => {
                let y = lock(b);
                let x = lock(a);
                apply(Some(&x), Some(&y))?
            }
            _ => {
                let x = first.map(|r| lock(r));
                let y = second.map(|r| lock(r));
                apply(x.as_deref(), y.as_deref())?
            }
        };
        Ok(ret.as_ref().map(|v| snapshot.resolve(v)))
    }
    // Equivalence: EQP-ADAPTER-ORDER
    /// The first part of `adapterTrimIllumina...` with one read or a pair. The second one is
    /// `tallyAndFixAdapters`, before which the caller can still fail without a trace.
    pub fn mark(&self, reads: &[Option<MarkerRead>]) -> JResult<Option<MarkerAdapter>> {
        match reads {
            [read] => self.mark_single(
                read.as_ref(),
                self.getMinSingleEndMatchBases(),
                self.getMaxSingleEndErrorRate(),
            ),
            [first, second] => self.mark_pair(
                first.as_ref(),
                second.as_ref(),
                self.getMinPairMatchBases(),
                self.getMaxPairErrorRate(),
            ),
            _ => unreachable!("one read or a pair"),
        }
    }
    /// Whether the marker has made its choice. Its results no longer depend on
    /// the order of the reads then.
    pub fn isThresholdReached(&self) -> bool {
        lock(&self.state).reached
    }
    // Equivalence: EQP-ADAPTER-ORDER
    /// Whether one of the current adapters matches one read or a pair. This neither marks the
    /// reads nor counts them. If it is false, then the adapters that remain later do not
    /// match either.
    pub fn matches(&self, reads: &[Option<MarkerRead>]) -> JResult<bool> {
        let java = |e: SAMAttributeError| JavaException {
            class: e.className(),
            message: e.getMessageOrNull().map(JStr::from),
        };
        // The tag can hold a molecular index, which the search overwrites.
        let mut kept = Vec::new();
        for read in reads.iter().flatten() {
            let record = lock(read);
            let record = record.borrow();
            let value = record.getAttribute(ReservedTagConstants::XT);
            kept.push((read, value.map_err(java)?.cloned()));
        }
        let found = self.mark(reads)?.is_some();
        if found {
            for (read, value) in kept {
                let restored = lock(read)
                    .borrow_mut()
                    .setAttribute(ReservedTagConstants::XT, value);
                restored.map_err(java)?;
            }
        }
        Ok(found)
    }
    pub fn getAdapters(&self) -> MarkerArray {
        lock(&self.state).adapters.clone()
    }
    pub fn makeTruncatedAdapterPair(
        original: Option<&AdapterRef>,
        length: i32,
    ) -> JResult<TruncatedAdapterPair> {
        let adapter=original.ok_or_else(||null(r#"Cannot invoke "picard.util.AdapterPair.getName()" because "adapterPair" is null"#))?;
        let create = |pair: &dyn AdapterPair| {
            let name = JStr::from(format!("truncated {}", pair.getName()));
            let three =
                Self::substringAndRemoveTrailingNs(pair.get3PrimeAdapterInReadOrder(), length)?;
            let five =
                Self::substringAndRemoveTrailingNs(pair.get5PrimeAdapterInReadOrder(), length)?;
            TruncatedAdapterPair::new(Some(name), Some(three), Some(five))
        };
        match adapter {
            AdapterRef::Illumina(id) => create(&*id.pair()),
            AdapterRef::Other(v) => create(&*v.borrow()),
        }
    }
    pub fn substringAndRemoveTrailingNs(value: Option<&JStr>, length: i32) -> JResult<JStr> {
        let s =
            value.ok_or_else(|| null(r#"Cannot invoke "String.length()" because "s" is null"#))?;
        let mut end = length.min(s.length());
        while end > 0 && SequenceUtil::isNoCall(s.as_units()[end as usize - 1] as u8) {
            end -= 1
        }
        s.substring_range(0, end)
    }
    fn tallyFoundAdapter(
        state: &mut State,
        adapter: Option<&MarkerAdapter>,
        fix: bool,
    ) -> JResult<()> {
        if state.threshold < 1 {
            return Ok(());
        }
        let k = key(adapter)?;
        if let Some(entry) = state.votes.iter_mut().find(|entry| entry.0 == k) {
            entry.2 = entry.2.wrapping_add(1)
        } else {
            state.votes.push((k, adapter.cloned(), 1))
        }
        state.seen = state.seen.wrapping_add(1);
        if state.seen >= state.threshold {
            // TreeMap.put overwrites the previous adapter for a repeated
            // count. The last one in the Java hash traversal wins the tie.
            let keys = state.votes.iter().map(|v| v.0.clone()).collect::<Vec<_>>();
            let mut sorted = std::collections::BTreeMap::new();
            for i in map_order(&keys) {
                let (_, adapter, count) = &state.votes[i];
                sorted.insert(*count, adapter.clone());
            }
            let best = sorted
                .into_values()
                .rev()
                .take(state.keep as usize)
                .collect();
            state.reached = true;
            state.adapters = Arc::new(Mutex::new(best));
            if fix {
                Self::fixAlreadySeenReads(state)?;
            }
        }
        Ok(())
    }
    fn fixAlreadySeenReads(state: &mut State) -> JResult<()> {
        for adapter in lock(&state.adapters).iter() {
            let k = key(adapter.as_ref())?;
            state.previous.retain(|row| row.0 != k);
        }
        let keys = state
            .previous
            .iter()
            .map(|v| v.0.clone())
            .collect::<Vec<_>>();
        for i in map_order(&keys) {
            for read in &state.previous[i].1 {
                let guard=lock(read.as_ref().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getAttributes()" because "read" is null"#))?);
                let mut r = guard.borrow_mut();
                let tags = r.getAttributes().map_err(|e| JavaException {
                    class: e.className(),
                    message: e.getMessageOrNull().map(JStr::from),
                })?;
                r.tryClearAttributes().map_err(|e| JavaException {
                    class: e.className(),
                    message: e.getMessageOrNull().map(JStr::from),
                })?;
                for tag in tags {
                    if tag.tag != ReservedTagConstants::XT {
                        r.setAttribute(tag.tag.as_str(), tag.value)
                            .map_err(|e| JavaException {
                                class: e.className(),
                                message: e.getMessageOrNull().map(JStr::from),
                            })?;
                    }
                }
            }
        }
        state.previous.clear();
        Ok(())
    }
    /// Read-only snapshot of counters and pending record references.
    pub fn progress(&self) -> MarkerProgress {
        let s = lock(&self.state);
        (
            s.reached,
            s.seen,
            s.previous.len(),
            s.previous.iter().map(|v| v.1.len()).sum(),
            s.votes
                .iter()
                .map(|entry| (entry.1.clone(), entry.2))
                .collect(),
        )
    }
    pub fn tally(&self, adapter: Option<&MarkerAdapter>, fix: bool) -> JResult<()> {
        Self::tallyFoundAdapter(&mut lock(&self.state), adapter, fix)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::util::illumina_util::IlluminaAdapterPair as Pair;
    use ruhtsjdk::htsjdk::samtools::SAMTagValue as Value;
    fn stock() -> Vec<Option<AdapterRef>> {
        [Pair::PAIRED_END, Pair::INDEXED, Pair::DUAL_INDEXED]
            .into_iter()
            .map(|v| Some(AdapterRef::Illumina(v)))
            .collect()
    }
    #[test]
    fn collapsed_name_keeps_first_prefix_only() {
        let m = AdapterMarker::new(Some(&stock())).unwrap();
        let a = m.getAdapters();
        let v = lock(&a);
        assert_eq!(v.len(), 2);
        assert_eq!(
            lock(v[1].as_ref().unwrap()).getName(),
            "truncated INDEXED|DUAL_INDEXED"
        );
    }
    #[test]
    fn no_calls_are_trimmed_after_narrowing() {
        let s = JStr::from("AC.Nn\u{014e}");
        assert_eq!(
            AdapterMarker::substringAndRemoveTrailingNs(Some(&s), 12).unwrap(),
            JStr::from("AC")
        );
    }
    #[test]
    fn equal_counts_replace_instead_of_keeping_both() {
        let m = AdapterMarker::new(Some(&stock())).unwrap();
        m.setNumAdaptersToKeep(2)
            .unwrap()
            .setThresholdForSelectingAdaptersToKeep(2);
        let initial = m.getAdapters();
        let old = lock(&initial).clone();
        m.tally(old[0].as_ref(), false).unwrap();
        m.tally(old[1].as_ref(), false).unwrap();
        assert_eq!(lock(&m.getAdapters()).len(), 1);
        assert_eq!(lock(&initial).len(), 2);
    }
    #[test]
    fn disabled_pruning_still_retains_record_handles() {
        let m = AdapterMarker::new(Some(&stock())).unwrap();
        m.setThresholdForSelectingAdaptersToKeep(0);
        let record = Arc::new(Mutex::new(RefCell::new(SAMRecord::new(None))));
        let first = lock(&m.getAdapters())[0].clone();
        m.tallyAndFixAdapters(first.as_ref(), Some(&[Some(record.clone())]))
            .unwrap();
        assert_eq!(Arc::strong_count(&record), 2);
        assert_eq!(m.progress().1, 0);
    }
    #[test]
    fn concurrent_trims_see_one_threshold() {
        let m = Arc::new(AdapterMarker::new(Some(&stock())).unwrap());
        m.setThresholdForSelectingAdaptersToKeep(50);
        let first = lock(&m.getAdapters())[0].clone().unwrap();
        let seq = lock(&first).three_bytes.clone().unwrap();
        std::thread::scope(|scope| {
            for _ in 0..4 {
                scope.spawn(|| {
                    for _ in 0..64 {
                        let result = m
                            .findAdapterPairAndIndexForSingleRead(Some(&seq), 1)
                            .unwrap()
                            .unwrap();
                        assert!(Arc::ptr_eq(&first, &result.a));
                    }
                });
            }
        });
        assert_eq!(m.progress().1, 50);
    }
    #[test]
    fn a_search_for_adapters_keeps_the_tag() {
        let m = AdapterMarker::new(Some(&stock())).unwrap();
        let adapter = lock(&m.getAdapters())[0].clone().unwrap();
        let mut bases = b"ACGTTGCAAC".to_vec();
        bases.extend(lock(&adapter).three_bytes.clone().unwrap());
        for value in [None, Some(Value::from("AGTGCCAT"))] {
            let mut record = SAMRecord::new(None);
            record.setReadBases(Some(bases.clone()));
            record.setAttribute("XT", value.clone()).unwrap();
            let read = Arc::new(Mutex::new(RefCell::new(record)));
            assert!(m.matches(&[Some(read.clone())]).unwrap());
            let read = lock(&read);
            assert_eq!(read.borrow().getAttribute("XT").unwrap(), value.as_ref());
        }
    }
}
