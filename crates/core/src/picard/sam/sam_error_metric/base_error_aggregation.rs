//! Port of `picard/sam/SamErrorMetric/BaseErrorAggregation.java` (owner: T31).

use super::overlapping_reads_error_calculator::Mates;
use super::read_base_stratification::{self, Key, OVERLAP, SUFFIXES};
use crate::helpers::{hts_dupmisc::record_error, hts_metrics2::Report, hts_records::exception};
use crate::picard::cmdline::command_line_program::Clp;
use ruhtsjdk::htsjdk::samtools::{
    reference::SAMLocusAndReference,
    util::{AlignmentType, RecordAndOffset, SequenceUtil},
};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::functions;
use std::collections::BTreeMap;

#[derive(Clone, Default)]
struct Counts {
    total: i64,
    mismatches: i64,
    overlap: [i64; 4],
}

#[derive(Default)]
pub(super) struct Tables {
    // The simple and overlapping base calculators share the same strata
    // and denominator. Compute their per-observation increments once.
    strata: [BTreeMap<Key, Counts>; 18],
    mates: Mates,
    indels: [i64; 4],
    deletions: Vec<(RecordAndOffset, i32, i32)>,
}

pub(super) fn reports() -> impl Iterator<Item = (usize, String)> {
    SUFFIXES
        .iter()
        .enumerate()
        .map(|(i, name)| (i, format!("error_by_{name}")))
        .chain(
            OVERLAP
                .into_iter()
                .map(|i| (i, format!("overlapping_error_by_{}", SUFFIXES[i]))),
        )
        .chain(std::iter::once((0, "indel_error_by_all".to_owned())))
}

impl Tables {
    fn repeated_deletion<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        item: &RecordAndOffset,
        index: i32,
        pos: i32,
    ) -> Result<bool, Fault> {
        self.deletions
            .retain(|&(_, chrom, p)| chrom == index && pos.abs_diff(p) <= 1);
        for (previous, _, at) in &mut self.deletions {
            if previous
                .getRecord()
                .equals(item.getRecord())
                .map_err(|e| record_error(ch, &e))?
            {
                *at = pos;
                return Ok(true);
            }
        }
        self.deletions.push((item.clone(), index, pos));
        Ok(false)
    }

    pub fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        info: &SAMLocusAndReference,
        mq: i32,
        bq: i32,
    ) -> Result<(), Fault> {
        let locus = info.getLocus();
        let reference = info.getReferenceBase();
        for rao in info
            .getRecordAndOffsets()
            .iter()
            .chain(locus.getDeletedInRecord())
            .chain(locus.getInsertedInRecord())
        {
            let kind = rao.getAlignmentType();
            if kind == AlignmentType::Deletion
                && self.repeated_deletion(ch, rao, locus.getSequenceIndex(), locus.getPosition())?
            {
                continue;
            }
            let r = rao.getRecord();
            if r.getMappingQuality() < mq {
                continue;
            }
            let bounds = |ch: &mut Channel<T>, msg| {
                exception(ch, "java.lang.ArrayIndexOutOfBoundsException", Some(msg))
            };
            let quality = rao.getBaseQuality().map_err(|m| bounds(ch, m))?;
            if kind != AlignmentType::Deletion && i32::from(quality) < bq {
                continue;
            }
            let base = rao.getReadBase().map_err(|m| bounds(ch, m))? as u8;
            let (total, error) = match kind {
                AlignmentType::Match if SequenceUtil::isNoCall(base) => (0, 0),
                AlignmentType::Match => (1, i64::from(!SequenceUtil::basesEqual(base, reference))),
                AlignmentType::Insertion => {
                    let n = read_base_stratification::indel_length(ch, rao)?;
                    self.indels[0] += 1;
                    self.indels[1] += n;
                    (n, 0)
                }
                AlignmentType::Deletion => {
                    let n = read_base_stratification::indel_length(ch, rao)?;
                    self.indels[2] += 1;
                    self.indels[3] += n;
                    (0, 0)
                }
            };
            let keys = read_base_stratification::keys(ch, rao, reference, quality, base)?;
            let overlap = self.mates.observe(ch, locus, r, base, reference)?;
            for (index, key) in keys {
                let row = self.strata[index].entry(key).or_default();
                row.total += total;
                row.mismatches += error;
                for (count, n) in row.overlap.iter_mut().zip(overlap) {
                    *count += n;
                }
            }
        }
        Ok(())
    }

    pub fn write<T: Transport>(
        &self,
        clp: &mut Clp<'_, T>,
        caps: &Caps,
        output: &str,
        prior_q: i32,
    ) -> Result<(), Fault> {
        let prior = functions::error_probabilities(clp.ch, caps, &[prior_q])?.all()?[0];
        let probability = |errors: i64, total: i64| (errors as f64 + prior) / (total as f64 + 1.);
        for (index, suffix) in reports() {
            let indel = suffix.starts_with("indel_");
            let overlap = suffix.starts_with("overlapping_");
            let mut probs = Vec::new();
            for row in self.strata[index].values() {
                if indel {
                    probs.push(probability(self.indels[0], row.total));
                    probs.push(probability(self.indels[2], row.total));
                } else if overlap {
                    for &n in &row.overlap[1..] {
                        probs.push(probability(n, row.overlap[0]));
                    }
                } else {
                    probs.push(probability(row.mismatches, row.total));
                }
            }
            let scores = functions::phred_scores(clp.ch, caps, &probs)?;
            let mut rows = Vec::new();
            for (i, (key, row)) in self.strata[index].iter().enumerate() {
                let mut fields = if indel {
                    let [ins, bases, del, removed] = self.indels;
                    vec![
                        Value::Long(ins),
                        Value::Long(bases),
                        Value::Int(scores[0]),
                        Value::Long(del),
                        Value::Long(removed),
                        Value::Int(scores[1]),
                        Value::Long(bases + removed),
                        Value::Int(0),
                    ]
                } else if overlap {
                    let [n, both, one, three] = row.overlap;
                    vec![
                        Value::Long(n),
                        Value::Long(both),
                        Value::Int(scores[3 * i]),
                        Value::Long(one),
                        Value::Int(scores[3 * i + 1]),
                        Value::Long(three),
                        Value::Int(scores[3 * i + 2]),
                    ]
                } else {
                    if row.total == 0 {
                        continue;
                    }
                    vec![Value::Long(row.mismatches), Value::Int(scores[i])]
                };
                fields.push(Value::Str(key.label(clp.ch)?));
                fields.push(Value::Long(row.total));
                rows.push(fields);
            }
            let (class, columns) = if indel {
                (
                    "IndelErrorMetric",
                    concat!(
                        "NUM_INSERTIONS\tNUM_INSERTED_BASES\tINSERTIONS_Q\tNUM_DELETIONS\tNUM_DELETED_BASES\t",
                        "DELETIONS_Q\tERROR_BASES\tQ_SCORE\tCOVARIATE\tTOTAL_BASES"
                    ),
                )
            } else if overlap {
                (
                    "OverlappingErrorMetric",
                    concat!(
                        "NUM_BASES_WITH_OVERLAPPING_READS\tNUM_DISAGREES_WITH_REFERENCE_ONLY\t",
                        "DISAGREES_WITH_REFERENCE_ONLY_Q\tNUM_DISAGREES_WITH_REF_AND_MATE\tDISAGREES_WITH_REF_AND_MATE_ONLY_Q\t",
                        "NUM_THREE_WAYS_DISAGREEMENT\tTHREE_WAYS_DISAGREEMENT_ONLY_Q\tCOVARIATE\tTOTAL_BASES"
                    ),
                )
            } else {
                (
                    "BaseErrorMetric",
                    "ERROR_BASES\tQ_SCORE\tCOVARIATE\tTOTAL_BASES",
                )
            };
            Report {
                rows,
                histograms: Vec::new(),
            }
            .write(
                clp,
                &JavaString::of(&format!("{output}.{suffix}")),
                &format!("picard.sam.SamErrorMetric.{class}"),
                columns,
                "",
            )?;
        }
        Ok(())
    }
}

// Copyright (c) 2018 The Broad Institute. See licenses/picard-LICENSE.txt.
// The native aggregation API is independent of the existing command tables above.
use super::{
    base_calculator::BaseCalculator, base_error_metric::BaseErrorMetric, error_metric::ErrorMetric,
    indel_error_metric::IndelErrorMetric, overlapping_error_metric::OverlappingErrorMetric,
    read_base_stratification::RecordAndOffsetStratifier,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    collections::{HashMap, hash_map::Entry},
    hash::Hash,
};

/// A supplier can return null, throw, or supply a handle to an existing
/// calculator. Only a successful return can establish a map entry.
pub type CalculatorSupplier<'a, C> = Box<dyn FnMut() -> JResult<Option<C>> + 'a>;

/// Native stratifiers receive references. A custom stratifier may also
/// forward nullable arguments. Keys use the stratifier's natural ordering
/// (consistent with equality), never the text printed on the report.
pub trait Grouping {
    type Key: Eq + Hash + Ord;
    type Record<'a>: Copy;
    type Locus<'a>: Copy;

    fn group(&mut self, at: Self::Record<'_>, locus: Self::Locus<'_>)
    -> JResult<Option<Self::Key>>;
    fn group_suffix(&self) -> JResult<Option<String>>;
    fn label(key: &Self::Key) -> JResult<Option<String>>;
}
impl<S: RecordAndOffsetStratifier> Grouping for S {
    type Key = S::Stratum;
    type Record<'a> = &'a RecordAndOffset;
    type Locus<'a> = &'a SAMLocusAndReference;
    fn group(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Key>> {
        self.stratify(at, locus)
    }
    fn group_suffix(&self) -> JResult<Option<String>> {
        self.getSuffix().map(Some)
    }
    fn label(key: &Self::Key) -> JResult<Option<String>> {
        Ok(Some(key.to_string()))
    }
}

/// A callback returning a shared handle can assign the original metric
/// directly. The built-in calculators return a fresh value at each call.
pub trait Covariate {
    fn set_covariate(&mut self, value: Option<String>);
}
macro_rules! covariate {
    ($($metric:ty),+) => {
        $(impl Covariate for $metric{
            fn set_covariate(&mut self,value:Option<String>){self.COVARIATE=value;}
        })+
    }
}
covariate!(
    ErrorMetric,
    BaseErrorMetric,
    IndelErrorMetric,
    OverlappingErrorMetric
);
impl<M: Covariate> Covariate for std::rc::Rc<std::cell::RefCell<M>> {
    fn set_covariate(&mut self, value: Option<String>) {
        self.borrow_mut().set_covariate(value);
    }
}

pub trait Calculator<S: Grouping> {
    type Row: Covariate;
    fn observe(&mut self, at: S::Record<'_>, locus: S::Locus<'_>) -> JResult<()>;
    fn calculator_suffix(&mut self) -> JResult<Option<String>>;
    fn metric(&mut self) -> JResult<Option<Self::Row>>;
}
impl<S, C> Calculator<S> for C
where
    S: RecordAndOffsetStratifier,
    C: BaseCalculator,
    C::Metric: Covariate,
{
    type Row = C::Metric;
    fn observe(&mut self, at: &RecordAndOffset, locus: &SAMLocusAndReference) -> JResult<()> {
        self.addBase(at, locus)
    }
    fn calculator_suffix(&mut self) -> JResult<Option<String>> {
        Ok(Some(self.getSuffix().into()))
    }
    fn metric(&mut self) -> JResult<Option<Self::Row>> {
        Ok(Some(self.getMetric()))
    }
}

fn missing(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

pub struct BaseErrorAggregation<'a, C, S: Grouping> {
    generator: Option<CalculatorSupplier<'a, C>>,
    stratifier: Option<S>,
    strata: HashMap<S::Key, Option<C>>,
}

#[allow(non_snake_case)]
impl<'a, C: Calculator<S>, S: Grouping> BaseErrorAggregation<'a, C, S> {
    pub fn new(generator: Option<CalculatorSupplier<'a, C>>, stratifier: Option<S>) -> Self {
        Self {
            generator,
            stratifier,
            strata: HashMap::new(),
        }
    }

    pub fn addBase(
        &mut self,
        recordAndOffset: S::Record<'_>,
        locusInfo: S::Locus<'_>,
    ) -> JResult<()> {
        let stratifier=self.stratifier.as_mut().ok_or_else(||missing(concat!(
            r#"Cannot invoke "picard.sam.SamErrorMetric.ReadBaseStratification$RecordAndOffsetStratifier."#,
            "stratify(htsjdk.samtools.util.SamLocusIterator$RecordAndOffset, ",
            r#"htsjdk.samtools.reference.SamLocusAndReferenceIterator$SAMLocusAndReference)" because "this.stratifier" is null"#
        )))?;
        let Some(key) = stratifier.group(recordAndOffset, locusInfo)? else {
            return Ok(());
        };
        let slot = match self.strata.entry(key) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                let supplier=self.generator.as_mut().ok_or_else(||missing(
                    r#"Cannot invoke "java.util.function.Supplier.get()" because "simpleAggregatorGenerator" is null"#
                ))?;
                // DefaultingMap injects even a null result. A subsequent
                // addBase failure also leaves the calculator in the map.
                entry.insert(supplier()?)
            }
        };
        let calculator = slot.as_mut().ok_or_else(|| {
            missing(concat!(
                r#"Cannot invoke "picard.sam.SamErrorMetric.BaseCalculator.addBase("#,
                "htsjdk.samtools.util.SamLocusIterator$RecordAndOffset, ",
                r#"htsjdk.samtools.reference.SamLocusAndReferenceIterator$SAMLocusAndReference)" "#,
                r#"because the return value of "java.util.Map.get(Object)" is null"#
            ))
        })?;
        calculator.observe(recordAndOffset, locusInfo)
    }

    pub fn getSuffix(&mut self) -> JResult<String> {
        let supplier=self.generator.as_mut().ok_or_else(||missing(
            r#"Cannot invoke "java.util.function.Supplier.get()" because "this.simpleAggregatorGenerator" is null"#
        ))?;
        let mut calculator = supplier()?.ok_or_else(|| {
            missing(concat!(
                r#"Cannot invoke "picard.sam.SamErrorMetric.BaseCalculator.getSuffix()" "#,
                r#"because the return value of "java.util.function.Supplier.get()" is null"#
            ))
        })?;
        let left = calculator.calculator_suffix()?;
        let stratifier=self.stratifier.as_ref().ok_or_else(||missing(concat!(
            r#"Cannot invoke "picard.sam.SamErrorMetric.ReadBaseStratification$RecordAndOffsetStratifier."#,
            r#"getSuffix()" because "this.stratifier" is null"#
        )))?;
        let right = stratifier.group_suffix()?;
        Ok(format!(
            "{}_by_{}",
            left.as_deref().unwrap_or("null"),
            right.as_deref().unwrap_or("null")
        ))
    }

    pub fn getMetrics(&mut self) -> JResult<Vec<C::Row>> {
        // Compare the original keys before invoking any metric callbacks.
        let mut entries: Vec<_> = self.strata.iter_mut().collect();
        entries.sort_unstable_by(|a, b| a.0.cmp(b.0));
        let mut rows = Vec::with_capacity(entries.len());
        for (key, slot) in entries {
            let calculator = slot.as_mut().ok_or_else(|| {
                missing(concat!(
                    r#"Cannot invoke "picard.sam.SamErrorMetric.BaseCalculator.getMetric()" "#,
                    r#"because the return value of "java.util.Map.get(Object)" is null"#
                ))
            })?;
            let metric = calculator.metric()?;
            // Java evaluates stratum.toString before checking the receiver
            // of the field assignment, even when getMetric returned null.
            let label = S::label(key)?;
            let mut row = metric.ok_or_else(|| {
                missing(r#"Cannot assign field "COVARIATE" because "metric" is null"#)
            })?;
            row.set_covariate(label);
            rows.push(row);
        }
        Ok(rows)
    }
}

#[cfg(test)]
mod aggregation_tests {
    use super::super::{
        indel_error_calculator::IndelErrorCalculator, read_base_stratification::Stratifier,
        simple_error_calculator::SimpleErrorCalculator,
    };
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMSequenceRecord, util::LocusInfo};
    use std::cell::Cell;

    fn observed(quality: i32) -> RecordAndOffset {
        let mut record = SAMRecord::new(None);
        record.setReadBases(vec![b'T']);
        record.setMappingQuality(quality);
        RecordAndOffset::new(record, 0)
    }
    fn locus() -> SAMLocusAndReference {
        SAMLocusAndReference::new(
            LocusInfo::new(SAMSequenceRecord::new("chr1", 100).unwrap(), 1),
            b'A',
        )
    }

    #[test]
    fn lazy_factory_separate_suffix_and_natural_sort() {
        let calls = Cell::new(0);
        let mut agg = BaseErrorAggregation::new(
            Some(Box::new(|| {
                calls.set(calls.get() + 1);
                Ok(Some(SimpleErrorCalculator::new()))
            })),
            Some(Stratifier::MAPPING_QUALITY.makeStratifier()),
        );
        assert!(agg.getMetrics().unwrap().is_empty());
        assert_eq!(calls.get(), 0);
        assert_eq!(agg.getSuffix().unwrap(), "error_by_mapping_quality");
        for quality in [10, 2, 10, 41] {
            agg.addBase(&observed(quality), &locus()).unwrap();
        }
        let mut rows = agg.getMetrics().unwrap();
        assert_eq!(calls.get(), 4);
        let state = rows
            .iter()
            .map(|m| {
                (
                    m.COVARIATE.as_deref().unwrap(),
                    m.TOTAL_BASES,
                    m.ERROR_BASES,
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(state, [("2", 1, 1), ("10", 2, 2), ("41", 1, 1)]);
        rows[0].COVARIATE = None;
        assert_eq!(agg.getMetrics().unwrap()[0].COVARIATE.as_deref(), Some("2"));
        assert_eq!(agg.getSuffix().unwrap(), "error_by_mapping_quality");
        assert_eq!(calls.get(), 5);
    }

    #[test]
    fn null_key_skips_the_missing_supplier() {
        let mut agg = BaseErrorAggregation::<SimpleErrorCalculator, _>::new(
            None,
            Some(Stratifier::READ_ORDINALITY.makeStratifier()),
        );
        agg.addBase(&observed(1), &locus()).unwrap();
        assert!(agg.getMetrics().unwrap().is_empty());
        assert_eq!(
            agg.getSuffix().unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }
    #[test]
    fn thrown_factory_result_is_retried_while_null_is_retained() {
        let calls = Cell::new(0);
        let mut agg = BaseErrorAggregation::<SimpleErrorCalculator, _>::new(
            Some(Box::new(|| {
                calls.set(calls.get() + 1);
                if calls.get() == 1 {
                    Err(missing("factory"))
                } else {
                    Ok(None)
                }
            })),
            Some(Stratifier::ALL.makeStratifier()),
        );
        assert_eq!(
            agg.addBase(&observed(27), &locus()).unwrap_err().message,
            Some("factory".into())
        );
        assert!(agg.getMetrics().unwrap().is_empty());
        for _ in 0..2 {
            assert_eq!(
                agg.addBase(&observed(27), &locus()).unwrap_err().class,
                "java.lang.NullPointerException"
            );
        }
        assert_eq!(calls.get(), 2);
        assert_eq!(
            agg.getMetrics().unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }
    #[test]
    fn deletion_error_retains_partial_counter() {
        use ruhtsjdk::htsjdk::samtools::util::AlignmentType;
        let mut agg = BaseErrorAggregation::new(
            Some(Box::new(|| Ok(Some(IndelErrorCalculator::new())))),
            Some(Stratifier::ALL.makeStratifier()),
        );
        let mut record = SAMRecord::new(None);
        record.setCigarString("1D");
        let bad = RecordAndOffset::withAlignmentType(record, -2, AlignmentType::Deletion);
        assert!(agg.addBase(&bad, &locus()).is_err());
        let m = agg.getMetrics().unwrap();
        assert_eq!((m[0].NUM_DELETIONS, m[0].NUM_DELETED_BASES), (1, 0));
    }
}
