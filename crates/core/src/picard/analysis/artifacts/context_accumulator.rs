//! Port of `picard/analysis/artifacts/ContextAccumulator.java` (owner: T13).

use super::{
    sequencing_artifact_metrics::{BaitBiasDetailMetrics, DetailPair, PreAdapterDetailMetrics},
    transition::{Base, Transition},
};
use crate::picard::util::graph_utils::map_order;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, util::SequenceUtil};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    collections::{BTreeMap, HashMap},
    rc::Rc,
};

pub type DetailMap = BTreeMap<Transition, Vec<DetailPair>>;

pub(super) fn null(message: impl Into<String>) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into().into()),
    }
}

pub(super) fn picard_error(message: impl Into<String>) -> JavaException {
    JavaException {
        class: "picard.PicardException",
        message: Some(message.into().into()),
    }
}

pub(super) fn padding(size: i32) -> JResult<String> {
    if size < 0 {
        return Err(JavaException {
            class: "java.lang.NegativeArraySizeException",
            message: Some(size.to_string().into()),
        });
    }
    if size >= i32::MAX - 1 {
        return Err(JavaException {
            class: "java.lang.OutOfMemoryError",
            message: Some("Requested array size exceeds VM limit".into()),
        });
    }
    Ok("N".repeat(size as usize))
}

fn missing_array(variable: &str) -> JavaException {
    null(format!(
        r#"Cannot load from object array because "{variable}" is null"#
    ))
}

fn bounds(index: i32, length: usize) -> JavaException {
    JavaException {
        class: "java.lang.ArrayIndexOutOfBoundsException",
        message: Some(format!("Index {index} out of bounds for length {length}").into()),
    }
}

fn base_index(base: usize) -> JResult<usize> {
    let map = Transition::baseIndexMap()?
        .read()
        .unwrap_or_else(|e| e.into_inner());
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
        let slot = match (second, negative) {
            (false, false) => &mut self.R1_POS,
            (false, true) => &mut self.R1_NEG,
            (true, false) => &mut self.R2_POS,
            (true, true) => &mut self.R2_NEG,
        };
        *slot = slot.wrapping_add(1);
        Ok(())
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
    contexts: Vec<Context>,
    fill_order: Vec<usize>,
    metric_order: Vec<usize>,
}

#[derive(Clone, Copy)]
enum Source<'a> {
    Other(Option<&'a ContextAccumulator>),
    Same,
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
            contexts: rows,
            fill_order,
            metric_order,
        })
    }

    pub fn counts(&self, context: &str) -> Option<&[AlignmentAccumulator; 4]> {
        self.artifact_map
            .get(context)
            .map(|&i| &self.contexts[i].counts)
    }

    pub fn countRecord(
        &mut self,
        ref_context: Option<&str>,
        called_base: char,
        rec: Option<&SAMRecord>,
    ) -> JResult<()> {
        self.record_index(ref_context, called_base as usize, rec)
    }

    /// Keep the full range of Java character indices in bounds errors.
    pub fn count_record_unit(
        &mut self,
        ref_context: Option<&str>,
        called_base: u16,
        rec: Option<&SAMRecord>,
    ) -> JResult<()> {
        self.record_index(ref_context, usize::from(called_base), rec)
    }

    fn record_index(
        &mut self,
        ref_context: Option<&str>,
        called_base: usize,
        rec: Option<&SAMRecord>,
    ) -> JResult<()> {
        let Some(&i) = ref_context.and_then(|c| self.artifact_map.get(c)) else {
            return Ok(());
        };
        self.contexts[i].counts[base_index(called_base)?].countRecord(rec)
    }

    pub fn fillHalfRecords(&mut self, full: Option<&Self>, size: i32) -> JResult<()> {
        self.fill(Source::Other(full), size, true)
    }

    pub fn fillZeroRecords(&mut self, full: Option<&Self>, size: i32) -> JResult<()> {
        self.fill(Source::Other(full), size, false)
    }

    pub fn fill_self_half_records(&mut self, size: i32) -> JResult<()> {
        self.fill(Source::Same, size, true)
    }

    pub fn fill_self_zero_records(&mut self, size: i32) -> JResult<()> {
        self.fill(Source::Same, size, false)
    }

    fn fill(&mut self, source: Source<'_>, size: i32, half: bool) -> JResult<()> {
        let pad = padding(size)?;
        let full = match source {
            Source::Other(Some(f)) => Some(f),
            Source::Other(None) => {
                return Err(null(
                    r#"Cannot read field "artifactMap" because "fullContextAccumulator" is null"#,
                ));
            }
            Source::Same => None,
        };
        let size = size as usize;
        for pos in 0..full.unwrap_or(self).fill_order.len() {
            let source = full.unwrap_or(self);
            let id = source.fill_order[pos];
            let key = &source.contexts[id].key;
            let chars: Vec<_> = key.encode_utf16().collect();
            let Some(&center) = chars.get(size) else {
                let message = if chars.iter().all(|&u| u <= 255) {
                    format!("String index out of range: {size}")
                } else {
                    format!("index {size}, length {}", chars.len())
                };
                return Err(JavaException {
                    class: "java.lang.StringIndexOutOfBoundsException",
                    message: Some(message.into()),
                });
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
            for i in 0..4 {
                let counts = full.unwrap_or(self).contexts[id].counts[i];
                self.contexts[first].counts[i].merge(Some(&counts))?;
                if half {
                    // Java merges trailing first for each base. If leading
                    // is absent the trailing A count has already changed.
                    let second =
                        second.ok_or_else(|| missing_array("leadingAlignmentAccumulators"))?;
                    let counts = full.unwrap_or(self).contexts[id].counts[i];
                    self.contexts[second].counts[i].merge(Some(&counts))?;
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
            a.count_record_unit(Some("A"), 0xd800, None)
                .unwrap_err()
                .to_string(),
            "java.lang.ArrayIndexOutOfBoundsException: Index 55296 out of bounds for length 256"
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
    fn zero_size_self_fill_reads_the_current_count_at_each_merge() {
        let mut a = acc(&["A"], false);
        a.countRecord(Some("A"), 'G', Some(&record(145))).unwrap();
        a.fill_self_half_records(0).unwrap();
        assert_eq!(a.counts("A").unwrap()[2].R2_NEG, 4);
        a.fill_self_zero_records(0).unwrap();
        assert_eq!(a.counts("A").unwrap()[2].R2_NEG, 8);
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
