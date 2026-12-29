//! Port of `picard/analysis/artifacts/ContextAccumulator.java` (owner: T13).

use super::{
    sequencing_artifact_metrics::{BaitBiasDetailMetrics, DetailPair, PreAdapterDetailMetrics},
    transition::{Base, Transition},
};
use crate::helpers::exceptions;
use crate::helpers::exceptions::{bounds, null, picard_error};
use crate::picard::util::graph_utils::map_order;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, util::SequenceUtil};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    collections::{BTreeMap, HashMap},
    rc::Rc,
};

pub type DetailMap = BTreeMap<Transition, Vec<DetailPair>>;

pub(super) fn padding(size: i32) -> JResult<String> {
    if size < 0 {
        return Err(exceptions::error(
            "java.lang.NegativeArraySizeException",
            size.to_string(),
        ));
    }
    if size >= i32::MAX - 1 {
        return Err(exceptions::error(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        ));
    }
    Ok("N".repeat(size as usize))
}

fn missing_array(variable: &str) -> JavaException {
    null(format!(
        r#"Cannot load from object array because "{variable}" is null"#
    ))
}

// Equivalence: EQP-ARTIFACT-CONTEXTS
/// `baseIndexMap` in one byte for each base, with `NO_BASE` for its -1.
static BASE_BITS: [u8; 256] = {
    let mut bits = [NO_BASE; 256];
    let mut base = 0;
    while base < bits.len() {
        let index = Transition::baseIndexMap()[base];
        if index >= 0 {
            bits[base] = index as u8;
        }
        base += 1;
    }
    bits
};
const NO_BASE: u8 = 4;

// Equivalence: EQP-ARTIFACT-CONTEXTS
/// The index of a context in `ContextTable`: two bits for each base, or `None` for anything but
/// `width` upper-case bases.
#[inline]
fn code(context: &[u8], width: usize) -> Option<usize> {
    if context.len() != width {
        return None;
    }
    context.iter().try_fold(0, |code, &base| {
        let bits = BASE_BITS[usize::from(base)];
        (bits != NO_BASE).then_some(code << 2 | usize::from(bits))
    })
}

/// Bases of a read that are aligned to consecutive positions, for `count_block`.
pub(super) struct AlignedBases<'a> {
    pub bases: &'a [u8],
    /// As many as `bases`.
    pub qualities: &'a [u8],
    pub min_quality: i32,
    /// The upper-case contig, and the index in it of the first base.
    pub reference: &'a [u8],
    pub position: usize,
}

// Equivalence: EQP-ARTIFACT-CONTEXTS
/// `artifactMap` as an array, for the look-up of each aligned base. It exists if all keys have
/// the same length of at most `MAX_WIDTH` and consist of A, C, G and T. Then it is built from the
/// map, which never changes afterwards, and `rows[code(key)]` is the map's value or `ABSENT`. A
/// context without a code cannot be a key. So `find` gives what the map gives for every context.
#[derive(Clone, Debug)]
pub(super) struct ContextTable {
    width: usize,
    rows: Vec<u16>,
}
impl ContextTable {
    const MAX_WIDTH: usize = 7;
    const ABSENT: u16 = u16::MAX;

    fn new(rows: &[Context]) -> Option<Self> {
        let width = rows.first()?.key.len();
        if width > Self::MAX_WIDTH {
            return None;
        }
        let mut table = vec![Self::ABSENT; 1 << (2 * width)];
        for (i, row) in rows.iter().enumerate() {
            table[code(row.key.as_bytes(), width)?] = u16::try_from(i).ok()?;
        }
        Some(Self { width, rows: table })
    }
    #[inline]
    fn find(&self, context: &str) -> Option<usize> {
        let row = self.rows[code(context.as_bytes(), self.width)?];
        (row != Self::ABSENT).then_some(usize::from(row))
    }
}

#[inline]
fn base_index(base: usize) -> JResult<usize> {
    let map = Transition::baseIndexMap();
    let i = *map
        .get(base)
        .ok_or_else(|| bounds(base as i32, map.len()))?;
    if !(0..4).contains(&i) {
        return Err(bounds(i, 4));
    }
    Ok(i as usize)
}

#[allow(non_snake_case)]
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct AlignmentAccumulator {
    pub R1_POS: i64,
    pub R1_NEG: i64,
    pub R2_POS: i64,
    pub R2_NEG: i64,
}

#[allow(non_snake_case)]
impl AlignmentAccumulator {
    #[inline]
    pub fn countRecord(&mut self, rec: Option<&SAMRecord>) -> JResult<()> {
        let rec = rec.ok_or_else(|| {
            null(
                r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadNegativeStrandFlag()" because "rec" is null"#,
            )
        })?;
        let negative = rec.getReadNegativeStrandFlag();
        let second = rec.getReadPairedFlag()
            && rec.getSecondOfPairFlag().map_err(|e| JavaException {
                class: e.className(),
                message: e.getMessageOrNull().map(Into::into),
            })?;
        self.increment(second, negative);
        Ok(())
    }

    #[inline]
    fn increment(&mut self, second: bool, negative: bool) {
        let slot = match (second, negative) {
            (false, false) => &mut self.R1_POS,
            (false, true) => &mut self.R1_NEG,
            (true, false) => &mut self.R2_POS,
            (true, true) => &mut self.R2_NEG,
        };
        *slot = slot.wrapping_add(1);
    }

    pub fn merge(&mut self, other: Option<&Self>) -> JResult<()> {
        let other =
            other.ok_or_else(|| null(r#"Cannot read field "R1_POS" because "other" is null"#))?;
        self.R1_POS = self.R1_POS.wrapping_add(other.R1_POS);
        self.R2_POS = self.R2_POS.wrapping_add(other.R2_POS);
        self.R1_NEG = self.R1_NEG.wrapping_add(other.R1_NEG);
        self.R2_NEG = self.R2_NEG.wrapping_add(other.R2_NEG);
        Ok(())
    }

    fn strand_counts(self, tandem: bool) -> (i64, i64) {
        let (pro, con) = if tandem {
            (self.R2_POS, self.R2_NEG)
        } else {
            (self.R2_NEG, self.R2_POS)
        };
        (self.R1_POS.wrapping_add(pro), self.R1_NEG.wrapping_add(con))
    }

    fn total(self) -> i64 {
        self.R1_POS
            .wrapping_add(self.R1_NEG)
            .wrapping_add(self.R2_POS)
            .wrapping_add(self.R2_NEG)
    }
}

#[derive(Debug)]
struct Context {
    key: Rc<str>,
    counts: [AlignmentAccumulator; 4],
}

#[derive(Debug)]
pub struct ContextAccumulator {
    expected_tandem_reads: bool,
    artifact_map: HashMap<Rc<str>, usize>,
    table: Option<ContextTable>,
    contexts: Vec<Context>,
    fill_order: Vec<usize>,
    metric_order: Vec<usize>,
}

#[allow(non_snake_case)]
impl ContextAccumulator {
    /// The slice is in the caller's Java Set iteration order.
    pub fn new(contexts: Option<&[Option<&str>]>, expected_tandem_reads: bool) -> JResult<Self> {
        let contexts = contexts.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Set.iterator()" because "contexts" is null"#)
        })?;
        let mut rows = Vec::new();
        let mut artifact_map = HashMap::new();
        for &context in contexts {
            let key = context.ok_or_else(|| {
                null(r#"Cannot invoke "String.length()" because "context" is null"#)
            })?;
            if key.encode_utf16().count() & 1 == 0 {
                return Err(picard_error(format!(
                    "Contexts cannot have an even number of bases: {key}"
                )));
            }
            if !artifact_map.contains_key(key) {
                let key = Rc::<str>::from(key);
                artifact_map.insert(key.clone(), rows.len());
                rows.push(Context {
                    key,
                    counts: Default::default(),
                });
            }
        }
        // fill* uses HashMap.entrySet. This order determines which counts
        // survive an exception. calculateMetrics visits a separate TreeSet.
        let fill_order = map_order(&rows.iter().map(|c| c.key.as_ref()).collect::<Vec<_>>());
        let mut metric_order: Vec<_> = (0..rows.len()).collect();
        metric_order
            .sort_unstable_by(|&a, &b| rows[a].key.encode_utf16().cmp(rows[b].key.encode_utf16()));
        Ok(Self {
            expected_tandem_reads,
            artifact_map,
            table: ContextTable::new(&rows),
            contexts: rows,
            fill_order,
            metric_order,
        })
    }

    pub fn counts(&self, context: &str) -> Option<&[AlignmentAccumulator; 4]> {
        self.find(context).map(|i| &self.contexts[i].counts)
    }

    // Equivalence: EQP-ARTIFACT-CONTEXTS
    #[inline]
    fn find(&self, context: &str) -> Option<usize> {
        match &self.table {
            Some(table) => table.find(context),
            None => self.artifact_map.get(context).copied(),
        }
    }

    #[inline]
    pub fn countRecord(
        &mut self,
        ref_context: Option<&str>,
        called_base: char,
        rec: Option<&SAMRecord>,
    ) -> JResult<()> {
        let Some(i) = ref_context.and_then(|c| self.find(c)) else {
            return Ok(());
        };
        self.contexts[i].counts[base_index(called_base as usize)?].countRecord(rec)
    }

    // Equivalence: EQP-ARTIFACT-CONTEXTS
    /// `countRecord` for each of these bases that has the least quality, is A, C, G or T in
    /// either case, and lies in the middle of a complete context without N. It returns false and
    /// does nothing if there is no table; then the caller must do this one by one.
    ///
    /// The code of a context follows from that of the previous one: the first base leaves it and
    /// the next base of the reference enters. `others` has a bit for each base of the context
    /// that is not A, C, G or T. Such a context contains N or is not a key of the map, so
    /// nothing is counted in both cases. A called base out of these four has a valid index, and
    /// the flags of a paired read can be asked for, so no call of `countRecord` can fail.
    pub(super) fn count_block(&mut self, block: AlignedBases<'_>, rec: &SAMRecord) -> bool {
        let Some(table) = &self.table else {
            return false;
        };
        table.visit(block, rec, |row, base, second, negative| {
            self.contexts[row].counts[base].increment(second, negative)
        });
        true
    }

    pub(super) fn table(&self) -> Option<&ContextTable> {
        self.table.as_ref()
    }
    // Equivalence: EQP-METRIC-BATCHES
    pub(super) fn merge_counts(&mut self, rows: Vec<[AlignmentAccumulator; 4]>) -> JResult<()> {
        debug_assert_eq!(self.contexts.len(), rows.len());
        for (to, from) in self.contexts.iter_mut().zip(rows) {
            for (target, values) in to.counts.iter_mut().zip(from) {
                target.merge(Some(&values))?;
            }
        }
        Ok(())
    }
}

impl ContextTable {
    // Equivalence: EQP-ARTIFACT-CONTEXTS
    fn visit(
        &self,
        block: AlignedBases<'_>,
        rec: &SAMRecord,
        mut increment: impl FnMut(usize, usize, bool, bool),
    ) {
        let table = self;
        let AlignedBases {
            reference,
            position,
            ..
        } = block;
        let flank = table.width / 2;
        // The bases before `first` have no complete context on the left.
        let first = flank.saturating_sub(position);
        let start = position + first - flank;
        let Some(entering) = reference.get(start + 2 * flank..) else {
            return;
        };
        if first > block.bases.len() {
            return;
        }
        let (codes, contexts) = ((1 << (2 * table.width)) - 1, (1 << table.width) - 1);
        let (mut code, mut others) = (0, 0);
        let mut enter = |base: u8| {
            let bits = BASE_BITS[usize::from(base)];
            code = (code << 2 | usize::from(bits & 3)) & codes;
            others = (others << 1 | u32::from(bits == NO_BASE)) & contexts;
            (code, others)
        };
        for &base in &reference[start..start + 2 * flank] {
            enter(base);
        }
        let negative = rec.getReadNegativeStrandFlag();
        let second = rec.getReadPairedFlag() && rec.getSecondOfPairFlag().unwrap_or_default();
        let called = block.bases[first..].iter().zip(&block.qualities[first..]);
        for ((&base, &quality), &next) in called.zip(entering) {
            let (code, others) = enter(next);
            let base = BASE_BITS[usize::from(base.to_ascii_uppercase())];
            if i32::from(quality as i8) < block.min_quality || base == NO_BASE || others != 0 {
                continue;
            }
            let row = table.rows[code];
            if row != ContextTable::ABSENT {
                increment(usize::from(row), usize::from(base), second, negative);
            }
        }
    }
}

pub(super) struct ContextCounts {
    pub(super) rows: Vec<[AlignmentAccumulator; 4]>,
    table: std::sync::Arc<ContextTable>,
}
impl ContextCounts {
    pub(super) fn new(table: std::sync::Arc<ContextTable>) -> Self {
        Self {
            rows: vec![Default::default(); table.rows.len()],
            table,
        }
    }
    pub(super) fn block(&mut self, block: AlignedBases<'_>, rec: &SAMRecord) {
        self.table.visit(block, rec, |row, base, second, negative| {
            self.rows[row][base].increment(second, negative)
        });
    }
    pub(super) fn base(&mut self, context: &str, base: u8, rec: &SAMRecord) -> JResult<()> {
        if let Some(row) = self.table.find(context) {
            self.rows[row][base_index(usize::from(base))?].countRecord(Some(rec))?;
        }
        Ok(())
    }
}
#[allow(non_snake_case)]
impl ContextAccumulator {
    /// Java also accepts the receiver itself as `full`. ArtifactCounter, the only caller of this
    /// method and of `fillZeroRecords`, passes another accumulator.
    pub fn fillHalfRecords(&mut self, full: Option<&Self>, size: i32) -> JResult<()> {
        self.fill(full, size, true)
    }

    pub fn fillZeroRecords(&mut self, full: Option<&Self>, size: i32) -> JResult<()> {
        self.fill(full, size, false)
    }

    fn fill(&mut self, full: Option<&Self>, size: i32, half: bool) -> JResult<()> {
        let pad = padding(size)?;
        let full = full.ok_or_else(|| {
            null(r#"Cannot read field "artifactMap" because "fullContextAccumulator" is null"#)
        })?;
        let size = size as usize;
        for &id in &full.fill_order {
            let Context { key, counts } = &full.contexts[id];
            let chars: Vec<_> = key.encode_utf16().collect();
            let Some(&center) = chars.get(size) else {
                let message = if chars.iter().all(|&u| u <= 255) {
                    format!("String index out of range: {size}")
                } else {
                    format!("index {size}, length {}", chars.len())
                };
                return Err(exceptions::error(
                    "java.lang.StringIndexOutOfBoundsException",
                    message,
                ));
            };
            // Splitting a surrogate pair can yield a key that cannot equal
            // any well-formed string. Do not replace that unit with U+FFFD.
            let index = |units: &[u16], leading: bool| {
                let text = String::from_utf16(units).ok()?;
                let key = if leading {
                    format!("{text}{pad}")
                } else {
                    format!("{pad}{text}")
                };
                self.artifact_map.get(key.as_str()).copied()
            };
            let (first, second) = if half {
                (index(&chars[size..], false), index(&chars[..=size], true))
            } else {
                let zero = char::from_u32(u32::from(center)).and_then(|c| {
                    self.artifact_map
                        .get(format!("{pad}{c}{pad}").as_str())
                        .copied()
                });
                (zero, None)
            };
            let first = first.ok_or_else(|| {
                if half {
                    missing_array("trailingAlignmentAccumulators")
                } else {
                    missing_array("zeroAlignmentAccumulators")
                }
            })?;
            for (i, counts) in counts.iter().enumerate() {
                self.contexts[first].counts[i].merge(Some(counts))?;
                if half {
                    // Java merges trailing first for each base. If leading
                    // is absent the trailing A count has already changed.
                    let second =
                        second.ok_or_else(|| missing_array("leadingAlignmentAccumulators"))?;
                    self.contexts[second].counts[i].merge(Some(counts))?;
                }
            }
        }
        Ok(())
    }

    pub fn calculateMetrics(
        &self,
        sample_alias: Option<&str>,
        library: Option<&str>,
    ) -> JResult<DetailMap> {
        let mut metrics = DetailMap::new();
        for &id in &self.metric_order {
            let row = &self.contexts[id];
            let context = row.key.as_ref();
            let length = context.encode_utf16().count();
            let Some(reference) = context
                .encode_utf16()
                .nth(length / 2)
                .filter(|_| length & 1 == 1)
            else {
                return Err(picard_error(format!(
                    "Contexts cannot have an even number of bases: {context}.  This should never happen here!"
                )));
            };
            let reverse = self.counts(&SequenceUtil::reverseComplement(context));
            for alt in Base::values() {
                let t = Transition::transition_of_units(reference, alt.base() as u16)?;
                let fr = row.counts[base_index(t.r#ref() as usize)?];
                let fa = row.counts[base_index(t.call() as usize)?];
                let comp = t.complement()?;
                let reverse = reverse.ok_or_else(|| missing_array("reverseCompAccumulators"))?;
                let rr = reverse[base_index(comp.r#ref() as usize)?];
                let ra = reverse[base_index(comp.call() as usize)?];

                let oriented = |f: AlignmentAccumulator, r: AlignmentAccumulator| {
                    let (fp, fn_) = f.strand_counts(self.expected_tandem_reads);
                    let (rp, rn) = r.strand_counts(self.expected_tandem_reads);
                    (fp.wrapping_add(rn), fn_.wrapping_add(rp))
                };
                let (pro_ref, con_ref) = oriented(fr, rr);
                let (pro_alt, con_alt) = oriented(fa, ra);
                let mut pre = PreAdapterDetailMetrics {
                    SAMPLE_ALIAS: sample_alias.map(str::to_owned),
                    LIBRARY: library.map(str::to_owned),
                    REF_BASE: t.r#ref(),
                    ALT_BASE: t.call(),
                    CONTEXT: Some(context.into()),
                    PRO_REF_BASES: pro_ref,
                    PRO_ALT_BASES: pro_alt,
                    CON_REF_BASES: con_ref,
                    CON_ALT_BASES: con_alt,
                    ..Default::default()
                };
                let mut bait = BaitBiasDetailMetrics {
                    SAMPLE_ALIAS: pre.SAMPLE_ALIAS.clone(),
                    LIBRARY: pre.LIBRARY.clone(),
                    REF_BASE: t.r#ref(),
                    ALT_BASE: t.call(),
                    CONTEXT: pre.CONTEXT.clone(),
                    FWD_CXT_REF_BASES: fr.total(),
                    FWD_CXT_ALT_BASES: fa.total(),
                    REV_CXT_REF_BASES: rr.total(),
                    REV_CXT_ALT_BASES: ra.total(),
                    ..Default::default()
                };
                pre.calculateDerivedStatistics();
                bait.calculateDerivedStatistics();
                metrics.entry(t).or_default().push(DetailPair::new(
                    Some(Rc::new(RefCell::new(pre))),
                    Some(Rc::new(RefCell::new(bait))),
                ));
            }
        }
        Ok(metrics)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn acc(keys: &[&str], tandem: bool) -> ContextAccumulator {
        let keys = keys.iter().copied().map(Some).collect::<Vec<_>>();
        ContextAccumulator::new(Some(&keys), tandem).unwrap()
    }

    fn record(flags: i32) -> SAMRecord {
        let mut record = SAMRecord::new(None);
        record.setFlags(flags);
        record
    }

    #[test]
    fn counter_slots_use_pair_flag_and_wrap_as_longs() {
        let mut a = AlignmentAccumulator {
            R1_POS: i64::MAX,
            ..Default::default()
        };
        for f in [128, 144, 129, 145] {
            a.countRecord(Some(&record(f))).unwrap();
        }
        assert_eq!(
            [a.R1_POS, a.R1_NEG, a.R2_POS, a.R2_NEG],
            [i64::MIN, 1, 1, 1]
        );
        let old = a;
        a.merge(Some(&old)).unwrap();
        assert_eq!([a.R1_POS, a.R1_NEG, a.R2_POS, a.R2_NEG], [0, 2, 2, 2]);
        assert_eq!(
            a.merge(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn missing_context_precedes_array_and_record_errors() {
        let mut a = acc(&["A"], false);
        a.countRecord(None, 'N', None).unwrap();
        a.countRecord(Some("T"), 'N', None).unwrap();
        assert_eq!(
            a.countRecord(Some("A"), 'N', None).unwrap_err().to_string(),
            "java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 4"
        );
        assert_eq!(
            a.countRecord(Some("A"), 'T', None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn a_missing_leading_key_preserves_only_the_first_trailing_slot() {
        let mut full = acc(&["ACG"], false);
        for b in ['A', 'C', 'G', 'T'] {
            full.countRecord(Some("ACG"), b, Some(&record(0))).unwrap();
        }
        let mut half = acc(&["NCG"], false);
        let error = half.fillHalfRecords(Some(&full), 1).unwrap_err();
        assert!(error.to_string().contains("leadingAlignmentAccumulators"));
        assert_eq!(half.counts("NCG").unwrap().map(|m| m.R1_POS), [1, 0, 0, 0]);
        assert_eq!(
            half.fillZeroRecords(None, -1).unwrap_err().class,
            "java.lang.NegativeArraySizeException"
        );
    }

    #[test]
    fn tandem_changes_the_pre_adapter_signs_but_not_the_bait_counts() {
        for tandem in [false, true] {
            let mut a = acc(&["A", "T"], tandem);
            a.countRecord(Some("A"), 'C', Some(&record(145))).unwrap();
            a.countRecord(Some("T"), 'G', Some(&record(129))).unwrap();
            let metrics = a.calculateMetrics(Some("s"), None).unwrap();
            let pair = &metrics[&Transition::AtoC][0];
            let pre = pair.preAdapterMetrics.as_ref().unwrap().borrow();
            let bait = pair.baitBiasMetrics.as_ref().unwrap().borrow();
            assert_eq!(
                (pre.PRO_ALT_BASES, pre.CON_ALT_BASES),
                if tandem { (0, 2) } else { (2, 0) }
            );
            assert_eq!((bait.FWD_CXT_ALT_BASES, bait.REV_CXT_ALT_BASES), (1, 1));
            assert_eq!(pre.SAMPLE_ALIAS.as_deref(), Some("s"));
            assert_eq!(bait.LIBRARY, None);
        }
    }

    #[test]
    fn the_table_finds_what_the_map_finds() {
        let words = |width| {
            let words = SequenceUtil::generateAllKmers(width).unwrap();
            words.into_iter().map(|w| String::from_utf8(w).unwrap())
        };
        let mut queries: Vec<String> = (0..4).flat_map(words).collect();
        queries.extend(["ACN", "acg", "NNN", "A\u{e9}", "\u{e9}A", "AC GT"].map(String::from));
        let three: Vec<_> = words(3).collect();
        let sets = [
            (true, three.iter().map(String::as_str).collect::<Vec<_>>()),
            (true, vec!["TTT", "ACG", "GGA"]),
            (true, vec!["A", "T"]),
            (false, vec!["NCG", "ACN"]),
            (false, vec!["ACG", "A"]),
            (false, vec![]),
        ];
        for (dense, keys) in sets {
            let a = acc(&keys, false);
            assert_eq!(a.table.is_some(), dense);
            for query in &queries {
                assert_eq!(a.find(query), a.artifact_map.get(query.as_str()).copied());
            }
        }
    }

    #[test]
    fn a_block_counts_what_single_bases_count() {
        let mut seed = 3_u32;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (seed >> 8) as usize % n
        };
        let mut counted = 0;
        for round in 0..600 {
            let size = round % 3;
            let words = SequenceUtil::generateAllKmers(2 * size as i32 + 1).unwrap();
            let words: Vec<_> = words
                .iter()
                .map(|w| std::str::from_utf8(w).unwrap())
                .filter(|_| round % 5 != 0 || random(4) != 0)
                .collect();
            let (mut one, mut all) = (acc(&words, false), acc(&words, false));
            let mut text = |alphabet: &[u8], n: usize| -> Vec<u8> {
                (0..n).map(|_| alphabet[random(alphabet.len())]).collect()
            };
            let reference = text(b"ACGTACGTACGTACGTACGTNR=", 1 + round % 37);
            let bases = text(b"ACGTACGTacgtNn.R", round % 23);
            let qualities = text(&[0, 10, 20, 30, 93, 200], bases.len());
            let position = random(reference.len() + 3);
            let rec = record([0, 16, 65, 81, 129, 145][random(6)]);
            for (i, (&base, &quality)) in bases.iter().zip(&qualities).enumerate() {
                let middle = position + i;
                let base = base.to_ascii_uppercase();
                if i32::from(quality as i8) < 20
                    || base == b'N'
                    || middle < size
                    || middle + size >= reference.len()
                {
                    continue;
                }
                let context = std::str::from_utf8(&reference[middle - size..=middle + size]);
                let context = context.unwrap();
                if !context.contains('N') && SequenceUtil::isUpperACGTN(base) {
                    one.countRecord(Some(context), char::from(base), Some(&rec))
                        .unwrap();
                }
            }
            let block = AlignedBases {
                bases: &bases,
                qualities: &qualities,
                min_quality: 20,
                reference: &reference,
                position,
            };
            assert!(all.count_block(block, &rec) || words.is_empty());
            for word in words {
                assert_eq!(one.counts(word), all.counts(word));
                counted += one
                    .counts(word)
                    .unwrap()
                    .map(|c| c.total())
                    .iter()
                    .sum::<i64>();
            }
        }
        assert!(counted > 600, "{counted}");
    }

    #[test]
    fn metric_order_and_unpaired_reverse_contexts() {
        let a = acc(&["GAT", "TAC", "ATC", "GTA"], false);
        let rows = a.calculateMetrics(None, None).unwrap();
        let keys = rows[&Transition::AtoG]
            .iter()
            .map(|p| {
                p.preAdapterMetrics
                    .as_ref()
                    .unwrap()
                    .borrow()
                    .CONTEXT
                    .clone()
                    .unwrap()
            })
            .collect::<Vec<_>>();
        assert_eq!(keys, ["GAT", "TAC"]);
        let e = acc(&["A"], false).calculateMetrics(None, None).unwrap_err();
        assert!(e.to_string().contains("reverseCompAccumulators"));
        let e = acc(&["N"], false).calculateMetrics(None, None).unwrap_err();
        assert_eq!(e.class, "java.lang.IllegalArgumentException");
    }
}
