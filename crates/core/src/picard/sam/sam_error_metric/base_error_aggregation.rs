//! Port of `picard/sam/SamErrorMetric/BaseErrorAggregation.java` (owner: T31).

use ruhtsjdk::htsjdk::samtools::{reference::SAMLocusAndReference, util::RecordAndOffset};

// Copyright (c) 2018 The Broad Institute. See licenses/picard-LICENSE.txt.
use super::{
    base_calculator::BaseCalculator,
    base_error_metric::BaseErrorMetric,
    error_type::ErrorCalculator,
    indel_error_metric::IndelErrorMetric,
    overlapping_error_metric::OverlappingErrorMetric,
    read_base_stratification::{BoxedStratifier, RecordAndOffsetStratifier, StratumValue},
};
use ruhtsjdk::htsjdk::samtools::util::fast_hash::FastHashMap;
use rupicard_jdk::java::lang::throwable::JResult;
use std::{
    collections::hash_map::Entry,
    hash::{BuildHasher, RandomState},
    sync::Mutex,
};

/// The metric classes derive from ErrorMetric, whose COVARIATE names the stratum.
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
covariate!(BaseErrorMetric, IndelErrorMetric, OverlappingErrorMetric);

/// One calculator for each stratum, created on first use. The key is ordered
/// by the stratifier's natural ordering, never by the text in the report.
pub struct BaseErrorAggregation<C, S: RecordAndOffsetStratifier> {
    generator: fn() -> C,
    stratifier: S,
    strata: FastHashMap<S::Stratum, C>,
}

#[allow(non_snake_case)]
impl<C, S> BaseErrorAggregation<C, S>
where
    C: BaseCalculator,
    C::Metric: Covariate,
    S: RecordAndOffsetStratifier,
{
    pub fn new(generator: fn() -> C, stratifier: S) -> Self {
        Self {
            generator,
            stratifier,
            strata: FastHashMap::default(),
        }
    }

    // Equivalence: EQP-SAM-ERRORS
    #[inline(always)]
    pub fn addBase(
        &mut self,
        recordAndOffset: &RecordAndOffset,
        locusInfo: &SAMLocusAndReference,
    ) -> JResult<()> {
        let Some(key) = self.stratifier.stratify(recordAndOffset, locusInfo)? else {
            return Ok(());
        };
        // Most keys already have a calculator. Borrow it without moving the key into
        // an entry. A new calculator stays in the map even if its first addBase fails.
        let calculator = match self.strata.get_mut(&key) {
            Some(found) => found,
            None => self.strata.entry(key).or_insert_with(self.generator),
        };
        calculator.addBase(recordAndOffset, locusInfo)
    }

    pub(crate) fn strata_count(&self) -> usize {
        self.strata.len()
    }

    // Equivalence: EQP-SAM-ERROR-BATCHES
    /// Move the counts into the larger table, leaving the smaller one empty for reuse.
    pub(crate) fn addCounts(&mut self, other: &mut Self) {
        if self.strata.len() < other.strata.len() {
            std::mem::swap(&mut self.strata, &mut other.strata);
        }
        for (stratum, calculator) in other.strata.drain() {
            self.add_counts(stratum, calculator);
        }
    }

    /// A deep locus can overshoot the private limit in one batch. Keep enough space
    /// to reuse an ordinary table, but do not carry that peak in every spare list.
    pub(crate) fn release_excess(&mut self, max_capacity: usize) {
        debug_assert!(self.strata.is_empty());
        if self.strata.capacity() > max_capacity {
            self.strata = FastHashMap::default();
        }
    }

    fn add_counts(&mut self, stratum: S::Stratum, calculator: C) {
        match self.strata.entry(stratum) {
            Entry::Occupied(mut own) => own.get_mut().addCounts(&calculator),
            Entry::Vacant(place) => {
                place.insert(calculator);
            }
        }
    }

    /// A calculator as this makes one for each stratum.
    pub fn calculator(&self) -> C {
        (self.generator)()
    }

    pub fn getSuffix(&self) -> JResult<String> {
        Ok(format!(
            "{}_by_{}",
            (self.generator)().getSuffix(),
            self.stratifier.getSuffix()?
        ))
    }

    // Equivalence: EQP-SAM-ERRORS
    pub fn getMetrics(&self) -> Vec<C::Metric> {
        // Table order is unobservable. See EQP-SAM-ERRORS.
        let mut entries: Vec<_> = self.strata.iter().collect();
        entries.sort_unstable_by(|a, b| a.0.cmp(b.0));
        entries
            .into_iter()
            .map(|(stratum, calculator)| {
                let mut metric = calculator.getMetric();
                metric.set_covariate(Some(stratum.to_string()));
                metric
            })
            .collect()
    }
}

type Rows = FastHashMap<StratumValue, Box<[ErrorCalculator]>>;

// Equivalence: EQP-SAM-ERROR-BATCHES
/// Directives with identical stratifiers have the same keys. Keep one row of calculators
/// per key, in directive order. Partition by a separate hash so that the choice of lock
/// does not constrain the choice of bucket in the map.
pub(crate) struct SharedStrata {
    hash: RandomState,
    parts: Vec<Mutex<Rows>>,
}

impl SharedStrata {
    pub(crate) fn new() -> Self {
        Self {
            hash: RandomState::new(),
            parts: (0..1024).map(|_| Mutex::default()).collect(),
        }
    }

    pub(crate) fn add_base(
        &self,
        list: &mut [BaseErrorAggregation<ErrorCalculator, BoxedStratifier>],
        at: &RecordAndOffset,
        info: &SAMLocusAndReference,
    ) -> JResult<()> {
        let Some(key) = list[0].stratifier.stratify(at, info)? else {
            return Ok(());
        };
        let part = self.hash.hash_one(&key) as usize % self.parts.len();
        let mut rows = self.parts[part].lock().unwrap_or_else(|e| e.into_inner());
        let row = rows
            .entry(key)
            .or_insert_with(|| list.iter().map(BaseErrorAggregation::calculator).collect());
        for calculator in row {
            calculator.addBase(at, info)?;
        }
        Ok(())
    }

    /// Expand keys only once, after the last job. Counts made before the switch or
    /// on the calling thread still belong to the individual aggregations.
    pub(crate) fn add_to(
        &self,
        list: &mut [BaseErrorAggregation<ErrorCalculator, BoxedStratifier>],
    ) {
        for part in &self.parts {
            let mut rows = part.lock().unwrap_or_else(|e| e.into_inner());
            for (key, row) in rows.drain() {
                for (sum, calculator) in list.iter_mut().zip(row) {
                    sum.add_counts(key.clone(), calculator);
                }
            }
        }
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
    fn strata_are_created_on_use_and_sorted_by_value() {
        let mut agg = BaseErrorAggregation::new(
            SimpleErrorCalculator::new,
            Stratifier::MAPPING_QUALITY.makeStratifier(),
        );
        assert!(agg.getMetrics().is_empty());
        assert_eq!(agg.getSuffix().unwrap(), "error_by_mapping_quality");
        for quality in [10, 2, 10, 41] {
            agg.addBase(&observed(quality), &locus()).unwrap();
        }
        let rows = agg.getMetrics();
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
    }

    #[test]
    fn merging_keeps_each_count_once_and_empties_the_other_table() {
        let make = || {
            BaseErrorAggregation::new(
                SimpleErrorCalculator::new,
                Stratifier::MAPPING_QUALITY.makeStratifier(),
            )
        };
        let mut total = make();
        let mut private = make();
        let mut serial = make();
        for batch in [&[10, 20, 30][..], &[20], &[40, 30, 10, 50]] {
            for &q in batch {
                private.addBase(&observed(q), &locus()).unwrap();
                serial.addBase(&observed(q), &locus()).unwrap();
            }
            total.addCounts(&mut private);
            assert_eq!(private.strata_count(), 0);
            let capacity = private.strata.capacity();
            private.release_excess(capacity);
            assert_eq!(private.strata.capacity(), capacity);
            private.release_excess(0);
            assert_eq!(private.strata.capacity(), 0);
            let rows = |a: &BaseErrorAggregation<SimpleErrorCalculator, _>| {
                a.getMetrics()
                    .into_iter()
                    .map(|m| (m.COVARIATE.clone(), m.TOTAL_BASES, m.ERROR_BASES))
                    .collect::<Vec<_>>()
            };
            assert_eq!(rows(&total), rows(&serial));
        }
    }

    #[test]
    fn null_stratum_creates_no_calculator() {
        let mut agg = BaseErrorAggregation::new(
            SimpleErrorCalculator::new,
            Stratifier::READ_ORDINALITY.makeStratifier(),
        );
        agg.addBase(&observed(1), &locus()).unwrap();
        assert!(agg.getMetrics().is_empty());
    }

    #[test]
    fn deletion_error_retains_partial_counter() {
        use ruhtsjdk::htsjdk::samtools::util::AlignmentType;
        let mut agg =
            BaseErrorAggregation::new(IndelErrorCalculator::new, Stratifier::ALL.makeStratifier());
        let mut record = SAMRecord::new(None);
        record.setCigarString("1D");
        let bad = RecordAndOffset::withAlignmentType(record, -2, AlignmentType::Deletion);
        assert!(agg.addBase(&bad, &locus()).is_err());
        let m = agg.getMetrics();
        assert_eq!((m[0].NUM_DELETIONS, m[0].NUM_DELETED_BASES), (1, 0));
    }
}
