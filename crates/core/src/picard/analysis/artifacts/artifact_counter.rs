//! Port of `picard/analysis/artifacts/ArtifactCounter.java` (owner: T13).

use crate::helpers::hts_metrics2::Report;
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::functions;
use std::collections::BTreeMap;

const BASES: &[u8; 4] = b"ACGT";
type Counts = [[i64; 2]; 4];

/// Each called base has a pro and a con bin on the reference strand.
/// Complementing a context swaps those bins. Tandem orientation is
/// accounted for when the record is accepted.
#[derive(Default)]
pub(super) struct Counter(BTreeMap<Vec<u8>, Counts>);

#[derive(Default)]
struct Detail {
    pre: [i64; 4],
    bait: [i64; 4],
    error: [f64; 4],
    score: [i32; 2],
}

fn plus(a: i64, b: i64) -> i64 {
    a.wrapping_add(b)
}

impl Detail {
    fn merge(&mut self, x: &Detail) {
        for i in 0..4 {
            self.pre[i] = plus(self.pre[i], x.pre[i]);
            self.bait[i] = plus(self.bait[i], x.bait[i]);
        }
    }
    fn rates(&mut self) -> [f64; 2] {
        let rate = |n: i64, total: i64| {
            if total <= 0 {
                1e-10
            } else {
                (n as f64 / total as f64).max(1e-10)
            }
        };
        let [fr, fa, rr, ra] = self.bait;
        let f = rate(fa, plus(fr, fa));
        let r = rate(ra, plus(rr, ra));
        let p = rate(
            self.pre[1].wrapping_sub(self.pre[3]),
            self.pre.into_iter().fold(0, plus),
        );
        let b = (f - r).max(1e-10);
        self.error = [p, f, r, b];
        [p, b]
    }
}

/// All five outputs, in Picard's check order.
#[derive(Default)]
pub(super) struct Output {
    pub files: [Report; 5],
    errors: Vec<(String, i64, i64)>,
}
impl Output {
    pub fn error_summary<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
    ) -> Result<(), Fault> {
        if self.errors.is_empty() {
            return Ok(());
        }
        let mut h = functions::History::new();
        let places: Vec<_> = self
            .errors
            .iter()
            .map(|(s, _, _)| h.key(functions::Key::Value(Value::str(s))))
            .collect();
        let groups = h.grouping_by(&places);
        h.ask(groups);
        // Stock takes a TreeSet of the groupingBy result, then sums each list.
        let mut keys: Vec<_> = functions::orders(ch, caps, &[h])?[0][0]
            .iter()
            .map(|&i| &self.errors[i as usize].0)
            .collect();
        keys.sort();
        for key in keys {
            let (r, a) = self
                .errors
                .iter()
                .filter(|(s, _, _)| s == key)
                .fold((0, 0), |(r, a), (_, x, y)| (plus(r, *x), plus(a, *y)));
            let total = plus(r, a);
            self.files[4].rows.push(vec![
                Value::str(&key[..1]),
                Value::str(&key[2..]),
                Value::str(key),
                Value::Long(r),
                Value::Long(a),
                Value::double(if total == 0 {
                    0.
                } else {
                    a as f64 / total as f64
                }),
            ]);
        }
        Ok(())
    }
}

impl Counter {
    pub fn count(&mut self, context: &[u8], base: u8, con: bool) {
        let Some(i) = BASES.iter().position(|b| *b == base) else {
            return;
        };
        let n = &mut self.0.entry(context.to_ascii_uppercase()).or_default()[i][usize::from(con)];
        *n = n.wrapping_add(1);
    }

    fn detail(&self, context: &str, r: usize, a: usize) -> Detail {
        let reverse = SequenceUtil::reverseComplement(context);
        let f = self.0.get(context.as_bytes()).copied().unwrap_or_default();
        let b = self.0.get(reverse.as_bytes()).copied().unwrap_or_default();
        let mut d = Detail::default();
        for (i, base) in [r, a].into_iter().enumerate() {
            let [p, c] = f[base];
            let [rp, rc] = b[3 - base];
            d.pre[i] = plus(p, rc);
            d.pre[i + 2] = plus(c, rp);
            d.bait[i] = plus(p, c);
            d.bait[i + 2] = plus(rp, rc);
        }
        d
    }

    pub fn finish<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        out: &mut Output,
        sample: &str,
        library: &str,
        size: usize,
    ) -> Result<(), Fault> {
        let contexts = SequenceUtil::generateAllKmers((size * 2 + 1) as i32)
            .map_err(|e| Fault::Internal(e.to_string()))?;
        let pad = "N".repeat(size);
        for (r, &reference) in BASES.iter().enumerate() {
            for (a, &alt) in BASES.iter().enumerate() {
                if r == a {
                    continue;
                }
                let mut total = Detail::default();
                let mut groups: [BTreeMap<String, Detail>; 3] = Default::default();
                for key in contexts.iter().filter(|k| k[size] == reference) {
                    let ctx = String::from_utf8_lossy(key);
                    let detail = self.detail(&ctx, r, a);
                    // Integer addition commutes with the strand combination.
                    total.merge(&detail);
                    groups[1]
                        .entry(format!("{}{pad}", &ctx[..=size]))
                        .or_default()
                        .merge(&detail);
                    groups[2]
                        .entry(format!("{pad}{}", &ctx[size..]))
                        .or_default()
                        .merge(&detail);
                    groups[0].insert(ctx.into_owned(), detail);
                }
                let mut rates = total.rates().to_vec();
                for set in &mut groups {
                    for d in set.values_mut() {
                        rates.extend(d.rates());
                    }
                }
                let scores = functions::phred_scores(ch, caps, &rates)?;
                for (d, q) in std::iter::once(&mut total)
                    .chain(groups.iter_mut().flat_map(|s| s.values_mut()))
                    .zip(scores.as_chunks::<2>().0)
                {
                    d.score = *q;
                }
                let label = vec![
                    Value::str(sample),
                    Value::str(library),
                    Value::str(&char::from(reference).to_string()),
                    Value::str(&char::from(alt).to_string()),
                ];
                for k in 0..2 {
                    let mut row = label.clone();
                    row.push(Value::double(total.score[k].into()));
                    for s in &groups {
                        // For this transition ties go to the first context in TreeSet order.
                        let (key, d) = s
                            .iter()
                            .min_by_key(|(_, d)| d.score[k])
                            .ok_or_else(|| Fault::Internal("empty contexts".into()))?;
                        row.extend([Value::str(key), Value::double(d.score[k].into())]);
                    }
                    row.push(Value::str(match (k, reference, alt) {
                        (0, b'G', b'T') => "OxoG",
                        (0, b'C', b'T') => "Deamination",
                        (1, b'G', b'T') => "Gref",
                        (1, b'C', b'A') => "Cref",
                        _ => "NA",
                    }));
                    out.files[2 * k].rows.push(row);
                }
                let [x, y] = [reference, alt].map(|b| {
                    char::from(if r >= 2 {
                        SequenceUtil::complement(b)
                    } else {
                        b
                    })
                });
                let change = format!("{x}>{y}");
                for (ctx, d) in &groups[0] {
                    let mut row = label.clone();
                    row.push(Value::str(ctx));
                    let mut bait = row.clone();
                    row.extend(d.pre.map(Value::Long));
                    row.extend([Value::double(d.error[0]), Value::double(d.score[0].into())]);
                    bait.extend(d.bait.map(Value::Long));
                    bait.extend(d.error[1..].iter().copied().map(Value::double));
                    bait.push(Value::double(d.score[1].into()));
                    out.files[1].rows.push(row);
                    out.files[3].rows.push(bait);
                    out.errors.push((
                        change.clone(),
                        plus(d.pre[0], d.pre[2]),
                        plus(d.pre[1], d.pre[3]),
                    ));
                }
            }
        }
        Ok(())
    }
}

// Native ArtifactCounter and its Java metric objects.
use super::{
    context_accumulator::{ContextAccumulator, DetailMap, null, padding, picard_error},
    sequencing_artifact_metrics::{
        BaitBiasDetailMetrics, BaitBiasSummaryMetrics, DetailPair, PreAdapterDetailMetrics,
        PreAdapterSummaryMetrics, SummaryPair,
    },
    transition::Transition,
};
use crate::picard::util::graph_utils::map_order;
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    collections::{HashMap, HashSet},
    rc::Rc,
};

pub type MetricList<T> = Rc<RefCell<Vec<Option<Rc<RefCell<T>>>>>>;
pub type SummaryMap = BTreeMap<Transition, SummaryPair>;

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RefContext {
    pub r#ref: Option<String>,
    pub leading: Option<String>,
    pub trailing: Option<String>,
    pub zero: Option<String>,
}

impl RefContext {
    pub fn new(
        reference: Option<&str>,
        leading: Option<&str>,
        trailing: Option<&str>,
        zero: Option<&str>,
    ) -> Self {
        Self {
            r#ref: reference.map(str::to_owned),
            leading: leading.map(str::to_owned),
            trailing: trailing.map(str::to_owned),
            zero: zero.map(str::to_owned),
        }
    }
}

#[derive(Debug)]
pub struct ArtifactCounter {
    sample_alias: Option<String>,
    library: Option<String>,
    context_size: i32,
    context_map: HashMap<String, RefContext>,
    leading_contexts: HashSet<String>,
    trailing_contexts: HashSet<String>,
    full: ContextAccumulator,
    half: ContextAccumulator,
    zero: ContextAccumulator,
    pre_adapter_summary: MetricList<PreAdapterSummaryMetrics>,
    pre_adapter_details: MetricList<PreAdapterDetailMetrics>,
    bait_bias_summary: MetricList<BaitBiasSummaryMetrics>,
    bait_bias_details: MetricList<BaitBiasDetailMetrics>,
}

#[allow(non_snake_case)]
impl ArtifactCounter {
    pub fn new(
        sample_alias: Option<&str>,
        library: Option<&str>,
        size: i32,
        tandem: bool,
    ) -> JResult<Self> {
        let width = size.wrapping_mul(2).wrapping_add(1);
        // Java must materialize a list with a signed-int size.
        if width >= 16 {
            return Err(JavaException {
                class: "java.lang.OutOfMemoryError",
                message: Some(
                    if width == i32::MAX {
                        "Requested array size exceeds VM limit"
                    } else {
                        "Java heap space"
                    }
                    .into(),
                ),
            });
        }
        let words = SequenceUtil::generateAllKmers(width)
            .map_err(|e| JavaException {
                class: e.className(),
                message: Some(e.getMessage().into()),
            })?
            .into_iter()
            .map(|k| String::from_utf8_lossy(&k).into_owned())
            .collect::<Vec<_>>();
        let pad = padding(size)?;
        let i = size as usize;
        let mut context_map = HashMap::new();
        let mut leading_contexts = HashSet::new();
        let mut trailing_contexts = HashSet::new();
        let mut zero_contexts = HashSet::new();
        let mut leading_order = Vec::new();
        let mut trailing_order = Vec::new();
        let mut zero_order = Vec::new();
        // The first HashSet is populated in the order from generateAllKmers.
        let mut full_keys = Vec::with_capacity(words.len());
        for index in map_order(&words) {
            let context = &words[index];
            full_keys.push(Some(context.as_str()));
            let leading = format!("{}{pad}", &context[..=i]);
            let trailing = format!("{pad}{}", &context[i..]);
            let zero = format!("{pad}{}{pad}", &context[i..=i]);
            context_map.insert(
                context.clone(),
                RefContext::new(Some(context), Some(&leading), Some(&trailing), Some(&zero)),
            );
            if leading_contexts.insert(leading.clone()) {
                leading_order.push(leading);
            }
            if trailing_contexts.insert(trailing.clone()) {
                trailing_order.push(trailing);
            }
            if zero_contexts.insert(zero.clone()) {
                zero_order.push(zero);
            }
        }

        // The half set receives every leading key, then each new trailing
        // key. A zero-sized context occurs in both and is inserted once.
        let mut halves: Vec<_> = map_order(&leading_order)
            .into_iter()
            .map(|i| leading_order[i].as_str())
            .collect();
        for i in map_order(&trailing_order) {
            if !leading_contexts.contains(&trailing_order[i]) {
                halves.push(trailing_order[i].as_str());
            }
        }
        let half_keys: Vec<_> = map_order(&halves)
            .into_iter()
            .map(|i| Some(halves[i]))
            .collect();
        let zero_keys: Vec<_> = map_order(&zero_order)
            .into_iter()
            .map(|i| Some(zero_order[i].as_str()))
            .collect();
        let full = ContextAccumulator::new(Some(&full_keys), tandem)?;
        let half = ContextAccumulator::new(Some(&half_keys), tandem)?;
        let zero = ContextAccumulator::new(Some(&zero_keys), tandem)?;
        Ok(Self {
            sample_alias: sample_alias.map(str::to_owned),
            library: library.map(str::to_owned),
            context_size: size,
            context_map,
            leading_contexts,
            trailing_contexts,
            full,
            half,
            zero,
            pre_adapter_summary: Default::default(),
            pre_adapter_details: Default::default(),
            bait_bias_summary: Default::default(),
            bait_bias_details: Default::default(),
        })
    }

    pub fn context_map(&self) -> &HashMap<String, RefContext> {
        &self.context_map
    }
    pub fn full_context_accumulator(&self) -> &ContextAccumulator {
        &self.full
    }
    pub fn half_context_accumulator(&self) -> &ContextAccumulator {
        &self.half
    }
    pub fn zero_context_accumulator(&self) -> &ContextAccumulator {
        &self.zero
    }

    pub fn countRecord(
        &mut self,
        ref_context: Option<&str>,
        called_base: char,
        rec: Option<&SAMRecord>,
    ) -> JResult<()> {
        self.full.countRecord(ref_context, called_base, rec)
    }

    pub fn finish(&mut self) -> JResult<()> {
        let details = self.getDetailMetrics()?;
        let summaries = self.getSummaryMetrics()?;
        let alternates = *Transition::altValues()?
            .read()
            .unwrap_or_else(|e| e.into_inner());
        for t in alternates {
            let summary = t.and_then(|t| summaries.get(&t)).ok_or_else(|| {
                null(r#"Cannot read field "preAdapterMetrics" because "summary" is null"#)
            })?;
            self.pre_adapter_summary
                .borrow_mut()
                .push(summary.preAdapterMetrics.clone());
            self.bait_bias_summary
                .borrow_mut()
                .push(summary.baitBiasMetrics.clone());
            let rows = t.and_then(|t| details.get(&t)).ok_or_else(|| {
                null(r#"Cannot invoke "java.util.List.iterator()" because "details" is null"#)
            })?;
            for row in rows {
                self.pre_adapter_details
                    .borrow_mut()
                    .push(row.preAdapterMetrics.clone());
                self.bait_bias_details
                    .borrow_mut()
                    .push(row.baitBiasMetrics.clone());
            }
        }
        Ok(())
    }

    pub fn getPreAdapterSummaryMetrics(&self) -> MetricList<PreAdapterSummaryMetrics> {
        self.pre_adapter_summary.clone()
    }
    pub fn getPreAdapterDetailMetrics(&self) -> MetricList<PreAdapterDetailMetrics> {
        self.pre_adapter_details.clone()
    }
    pub fn getBaitBiasSummaryMetrics(&self) -> MetricList<BaitBiasSummaryMetrics> {
        self.bait_bias_summary.clone()
    }
    pub fn getBaitBiasDetailMetrics(&self) -> MetricList<BaitBiasDetailMetrics> {
        self.bait_bias_details.clone()
    }

    pub fn getSummaryMetrics(&mut self) -> JResult<SummaryMap> {
        let mut summaries = SummaryMap::new();
        let sample = self.sample_alias.as_deref();
        let library = self.library.as_deref();
        // Every invocation adds the complete input to both persistent
        // secondary accumulators. An error does not roll back earlier fills.
        let full = self.full.calculateMetrics(sample, library)?;
        self.half
            .fillHalfRecords(Some(&self.full), self.context_size)?;
        let half = self.half.calculateMetrics(sample, library)?;
        self.zero
            .fillZeroRecords(Some(&self.full), self.context_size)?;
        let zero = self.zero.calculateMetrics(sample, library)?;
        let alternates = *Transition::altValues()?
            .read()
            .unwrap_or_else(|e| e.into_inner());
        for t in alternates {
            let (t, zero_rows) = t.and_then(|t| zero.get(&t).map(|rows| (t, rows))).ok_or_else(|| {
                null(
                    r#"Cannot invoke "java.util.List.size()" because "zeroMetricsForTransition" is null"#,
                )
            })?;
            let [total] = zero_rows.as_slice() else {
                return Err(picard_error(format!(
                    "Should have exactly one context-free metric pair for transition: {t}"
                )));
            };
            let mut leading = Vec::new();
            let mut trailing = Vec::new();
            let half_rows = half.get(&t).ok_or_else(|| {
                null(
                    r#"Cannot invoke "java.util.List.iterator()" because the return value of "htsjdk.samtools.util.ListMap.get(Object)" is null"#,
                )
            })?;
            for row in half_rows {
                let (pre, bait) = detail_refs(row)?;
                let context = pre.CONTEXT.as_deref().ok_or_else(|| {
                    null(
                        r#"Cannot invoke "String.equals(Object)" because "metrics.preAdapterMetrics.CONTEXT" is null"#,
                    )
                })?;
                if bait.CONTEXT.as_deref() != Some(context) {
                    return Err(picard_error(
                        "Input detail metrics are not matched up properly - contexts differ.",
                    ));
                }
                // At size zero the same context belongs to both subsets.
                if self.leading_contexts.contains(context) {
                    leading.push(Some(row));
                }
                if self.trailing_contexts.contains(context) {
                    trailing.push(Some(row));
                }
            }
            let all = full
                .get(&t)
                .map(|rows| rows.iter().map(Some).collect::<Vec<_>>());
            let worst = self.getWorstMetrics(all.as_deref())?;
            let worst_leading = self.getWorstMetrics(Some(&leading))?;
            let worst_trailing = self.getWorstMetrics(Some(&trailing))?;
            let (total_pre, total_bait) = detail_refs(total)?;
            let (full_pre, full_bait) = detail_refs(&worst)?;
            let (leading_pre, leading_bait) = detail_refs(&worst_leading)?;
            let (trailing_pre, trailing_bait) = detail_refs(&worst_trailing)?;

            let mut pre = PreAdapterSummaryMetrics {
                SAMPLE_ALIAS: self.sample_alias.clone(),
                LIBRARY: self.library.clone(),
                REF_BASE: t.r#ref(),
                ALT_BASE: t.call(),
                TOTAL_QSCORE: total_pre.QSCORE,
                WORST_CXT: full_pre.CONTEXT.clone(),
                WORST_CXT_QSCORE: full_pre.QSCORE,
                WORST_PRE_CXT: leading_pre.CONTEXT.clone(),
                WORST_PRE_CXT_QSCORE: leading_pre.QSCORE,
                WORST_POST_CXT: trailing_pre.CONTEXT.clone(),
                WORST_POST_CXT_QSCORE: trailing_pre.QSCORE,
                ARTIFACT_NAME: None,
            };
            pre.inferArtifactName();
            let mut bait = BaitBiasSummaryMetrics {
                SAMPLE_ALIAS: self.sample_alias.clone(),
                LIBRARY: self.library.clone(),
                REF_BASE: t.r#ref(),
                ALT_BASE: t.call(),
                TOTAL_QSCORE: total_bait.QSCORE,
                WORST_CXT: full_bait.CONTEXT.clone(),
                WORST_CXT_QSCORE: full_bait.QSCORE,
                WORST_PRE_CXT: leading_bait.CONTEXT.clone(),
                WORST_PRE_CXT_QSCORE: leading_bait.QSCORE,
                WORST_POST_CXT: trailing_bait.CONTEXT.clone(),
                WORST_POST_CXT_QSCORE: trailing_bait.QSCORE,
                ARTIFACT_NAME: None,
            };
            bait.inferArtifactName();
            summaries.insert(
                t,
                SummaryPair::new(
                    Some(Rc::new(RefCell::new(pre))),
                    Some(Rc::new(RefCell::new(bait))),
                ),
            );
        }
        Ok(summaries)
    }

    pub fn getDetailMetrics(&self) -> JResult<DetailMap> {
        self.full
            .calculateMetrics(self.sample_alias.as_deref(), self.library.as_deref())
    }

    pub fn getWorstMetrics(&self, metrics: Option<&[Option<&DetailPair>]>) -> JResult<DetailPair> {
        let rows = metrics.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.iterator()" because "metrics" is null"#)
        })?;
        let mut worst = DetailPair::new(None, None);
        for &m in rows {
            let m = m.ok_or_else(|| {
                null(r#"Cannot read field "preAdapterMetrics" because "m" is null"#)
            })?;
            let update = if let Some(old) = &worst.preAdapterMetrics {
                let next = m.preAdapterMetrics.as_ref().ok_or_else(|| {
                    missing_comparator("PreAdapterDetailMetrics", "preAdapterMetrics")
                })?;
                next.borrow().compareTo(Some(&old.borrow()))? < 0
            } else {
                true
            };
            if update {
                worst.preAdapterMetrics = m.preAdapterMetrics.clone();
            }
            let update = if let Some(old) = &worst.baitBiasMetrics {
                let next = m.baitBiasMetrics.as_ref().ok_or_else(|| {
                    missing_comparator("BaitBiasDetailMetrics", "baitBiasMetrics")
                })?;
                next.borrow().compareTo(Some(&old.borrow()))? < 0
            } else {
                true
            };
            if update {
                worst.baitBiasMetrics = m.baitBiasMetrics.clone();
            }
        }
        Ok(worst)
    }
}

fn missing_comparator(class: &str, field: &str) -> JavaException {
    let name = format!("picard.analysis.artifacts.SequencingArtifactMetrics${class}");
    null(format!(
        r#"Cannot invoke "{name}.compareTo({name})" because "m.{field}" is null"#
    ))
}

fn detail_refs(
    row: &DetailPair,
) -> JResult<(
    std::cell::Ref<'_, PreAdapterDetailMetrics>,
    std::cell::Ref<'_, BaitBiasDetailMetrics>,
)> {
    let pre = row.preAdapterMetrics.as_ref().ok_or_else(|| {
        null(r#"Cannot read field "CONTEXT" because "metrics.preAdapterMetrics" is null"#)
    })?;
    let bait = row.baitBiasMetrics.as_ref().ok_or_else(|| {
        null(r#"Cannot read field "CONTEXT" because "metrics.baitBiasMetrics" is null"#)
    })?;
    Ok((pre.borrow(), bait.borrow()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn negative_and_wrapped_widths_fail_in_java_order() {
        for (size, message) in [
            (-1, "-1"),
            (-2, "-3"),
            (i32::MAX, "-1"),
            (i32::MIN, "-2147483648"),
        ] {
            let e = ArtifactCounter::new(None, None, size, false).unwrap_err();
            assert_eq!(
                e.to_string(),
                format!("java.lang.NegativeArraySizeException: {message}")
            );
        }
        let e = ArtifactCounter::new(None, None, i32::MAX / 2, false).unwrap_err();
        assert_eq!(
            e.to_string(),
            "java.lang.OutOfMemoryError: Requested array size exceeds VM limit"
        );
    }

    #[test]
    fn finish_reuses_lists_and_accumulates_again() {
        let mut a = ArtifactCounter::new(None, Some("lib"), 0, false).unwrap();
        let summary = a.getPreAdapterSummaryMetrics();
        let details = a.getBaitBiasDetailMetrics();
        a.countRecord(Some("G"), 'T', Some(&SAMRecord::new(None)))
            .unwrap();
        a.finish().unwrap();
        assert_eq!(summary.borrow().len(), 12);
        assert_eq!(details.borrow().len(), 12);
        assert_eq!(a.half.counts("G").unwrap()[3].R1_POS, 2);
        assert_eq!(a.zero.counts("G").unwrap()[3].R1_POS, 1);
        let first = summary.borrow()[0].clone().unwrap();
        first.borrow_mut().ARTIFACT_NAME = Some("edited".into());
        summary.borrow_mut().push(None);
        a.finish().unwrap();
        assert!(Rc::ptr_eq(&summary, &a.getPreAdapterSummaryMetrics()));
        assert_eq!(summary.borrow().len(), 25);
        assert_eq!(details.borrow().len(), 24);
        assert_eq!(a.full.counts("G").unwrap()[3].R1_POS, 1);
        assert_eq!(a.half.counts("G").unwrap()[3].R1_POS, 4);
        assert_eq!(a.zero.counts("G").unwrap()[3].R1_POS, 2);
        assert_eq!(first.borrow().ARTIFACT_NAME.as_deref(), Some("edited"));
        assert!(!Rc::ptr_eq(&first, summary.borrow()[13].as_ref().unwrap()));
    }

    #[test]
    fn empty_input_uses_lexical_context_ties_in_transition_order() {
        let mut a = ArtifactCounter::new(None, None, 1, false).unwrap();
        assert_eq!(a.context_map().len(), 64);
        let keys = &a.context_map()["ACG"];
        assert_eq!(keys.leading.as_deref(), Some("ACN"));
        assert_eq!(keys.trailing.as_deref(), Some("NCG"));
        assert_eq!(keys.zero.as_deref(), Some("NCN"));
        a.finish().unwrap();
        assert_eq!(a.getPreAdapterDetailMetrics().borrow().len(), 192);
        let rows = a.getBaitBiasSummaryMetrics();
        let rows = rows.borrow();
        let first = rows[0].as_ref().unwrap().borrow();
        assert_eq!((first.REF_BASE, first.ALT_BASE), ('A', 'C'));
        assert_eq!(first.WORST_CXT.as_deref(), Some("AAA"));
        assert_eq!(first.WORST_PRE_CXT.as_deref(), Some("AAN"));
        assert_eq!(first.WORST_POST_CXT.as_deref(), Some("NAA"));
        assert_eq!(first.TOTAL_QSCORE, 100.0);
    }

    fn pair(q1: f64, q2: f64) -> DetailPair {
        DetailPair::new(
            Some(Rc::new(RefCell::new(PreAdapterDetailMetrics {
                QSCORE: q1,
                CONTEXT: Some("A".into()),
                ..Default::default()
            }))),
            Some(Rc::new(RefCell::new(BaitBiasDetailMetrics {
                QSCORE: q2,
                CONTEXT: Some("A".into()),
                ..Default::default()
            }))),
        )
    }

    #[test]
    fn worst_pair_members_are_chosen_independently_and_ties_keep_identity() {
        let c = ArtifactCounter::new(None, None, 0, false).unwrap();
        let first = pair(1., 4.);
        let second = pair(3., 2.);
        let tied = pair(1., 2.);
        let w = c
            .getWorstMetrics(Some(&[Some(&first), Some(&second), Some(&tied)]))
            .unwrap();
        assert!(Rc::ptr_eq(
            w.preAdapterMetrics.as_ref().unwrap(),
            first.preAdapterMetrics.as_ref().unwrap()
        ));
        assert!(Rc::ptr_eq(
            w.baitBiasMetrics.as_ref().unwrap(),
            second.baitBiasMetrics.as_ref().unwrap()
        ));
        let empty = c.getWorstMetrics(Some(&[])).unwrap();
        assert!(empty.preAdapterMetrics.is_none() && empty.baitBiasMetrics.is_none());
        let err = c
            .getWorstMetrics(Some(&[Some(&first), Some(&empty)]))
            .unwrap_err();
        assert!(err.to_string().contains("m.preAdapterMetrics"));
    }
}
