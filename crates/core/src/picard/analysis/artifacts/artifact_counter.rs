//! Port of `picard/analysis/artifacts/ArtifactCounter.java` (owner: T13).

use crate::helpers::exceptions;
use crate::helpers::{
    exceptions::{null, picard_error},
    jvm_heap::reserve_words,
};
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use std::collections::BTreeMap;
// Native ArtifactCounter and its Java metric objects.
use super::{
    context_accumulator::{AlignedBases, ContextAccumulator, DetailMap, padding},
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
    pub(super) full: ContextAccumulator,
    half: ContextAccumulator,
    zero: ContextAccumulator,
    pre_adapter_summary: MetricList<PreAdapterSummaryMetrics>,
    pre_adapter_details: MetricList<PreAdapterDetailMetrics>,
    bait_bias_summary: MetricList<BaitBiasSummaryMetrics>,
    bait_bias_details: MetricList<BaitBiasDetailMetrics>,
}

/// The heap that Picard needs for one context of one library. As much again is needed once, when
/// the metrics are made. With 4^9 words Picard fails at 571 MiB for one library and at 1148 MiB for
/// three, and this gives 550 and 1100 MiB.
pub(super) const WORD_BYTES: f64 = 1100.0;

#[allow(non_snake_case)]
impl ArtifactCounter {
    pub fn new(
        sample_alias: Option<&str>,
        library: Option<&str>,
        size: i32,
        tandem: bool,
    ) -> JResult<Self> {
        let width = size.wrapping_mul(2).wrapping_add(1);
        reserve_words(width, WORD_BYTES)?;
        let words = SequenceUtil::generateAllKmers(width)
            .map_err(|e| exceptions::error(e.className(), e.getMessage()))?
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
    pub fn countRecord(
        &mut self,
        ref_context: Option<&str>,
        called_base: char,
        rec: Option<&SAMRecord>,
    ) -> JResult<()> {
        self.full.countRecord(ref_context, called_base, rec)
    }

    pub(super) fn count_block(&mut self, block: AlignedBases<'_>, rec: &SAMRecord) -> bool {
        self.full.count_block(block, rec)
    }

    pub fn finish(&mut self) -> JResult<()> {
        // Picard makes the details first. The summaries begin with a second set of the same rows,
        // which is gone when they are done, so this order never holds both sets. The results do not
        // depend on each other, and what makes the details fail makes the summaries fail first with
        // the same exception.
        let summaries = self.getSummaryMetrics()?;
        let details = self.getDetailMetrics()?;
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
