//! Port of picard/sam/markduplicates/UmiAwareDuplicateSetIterator.java (owner: T17).
#![allow(non_snake_case)]
use super::{
    umi_graph::{Checked, UmiGraph, record_error},
    umi_metrics::UmiMetrics,
    umi_util::UmiUtil,
};
use crate::helpers::exceptions::{self, raised};
use ruhtsjdk::htsjdk::samtools::{DuplicateSet, DuplicateSetIterator, util::StringUtil};
use rupicard_jdk::java::{
    lang::{j_str::JStr, throwable::ThrowableRef},
    util::hash_map::StringValueMap,
};

pub type UmiMetricsMap = StringValueMap<UmiMetrics>;

pub struct UmiAwareDuplicateSetIterator<'reader, 'metrics> {
    wrappedIterator: DuplicateSetIterator<'reader>,
    nextSetsIterator: std::vec::IntoIter<DuplicateSet>,
    maxEditDistanceToJoin: i32,
    umiTag: String,
    molecularIdentifierTag: Option<String>,
    allowMissingUmis: bool,
    isOpen: bool,
    duplexUmi: bool,
    umiMetricsMap: &'metrics mut UmiMetricsMap,
    haveWeSeenFirstRead: bool,
    observedUmiBases: i64,
}

impl<'reader, 'metrics> UmiAwareDuplicateSetIterator<'reader, 'metrics> {
    pub fn new(
        wrappedIterator: DuplicateSetIterator<'reader>,
        maxEditDistanceToJoin: i32,
        umiTag: String,
        molecularIdentifierTag: Option<String>,
        allowMissingUmis: bool,
        duplexUmi: bool,
        umiMetricsMap: &'metrics mut UmiMetricsMap,
    ) -> Self {
        Self {
            wrappedIterator,
            nextSetsIterator: Vec::new().into_iter(),
            maxEditDistanceToJoin,
            umiTag,
            molecularIdentifierTag,
            allowMissingUmis,
            isOpen: true,
            duplexUmi,
            umiMetricsMap,
            haveWeSeenFirstRead: false,
            observedUmiBases: 0,
        }
    }

    pub fn close(&mut self) {
        self.isOpen = false;
        self.wrappedIterator.close();
        self.umiMetricsMap
            .for_each_value_mut(UmiMetrics::calculateDerivedFields);
    }

    pub fn hasNext(&mut self) -> bool {
        if self.isOpen && self.nextSetsIterator.len() == 0 && !self.wrappedIterator.hasNext() {
            self.isOpen = false;
        }
        self.isOpen
    }

    // Java next() does not ask hasNext() first. Buffered sets remain
    // reachable through this method after close().
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Checked<DuplicateSet> {
        if self.nextSetsIterator.len() == 0 {
            let set = self
                .wrappedIterator
                .nextSet()
                .map_err(|e| exceptions::of(&e))?;
            self.process(set)?;
        }
        self.nextSetsIterator.next().ok_or_else(|| {
            ThrowableRef::from(exceptions::without_message(
                "java.util.NoSuchElementException",
            ))
        })
    }

    // Equivalence: EQP-UMI-SINGLE
    fn process(&mut self, mut set: DuplicateSet) -> Checked<()> {
        if self.nextSetsIterator.len() != 0 {
            return Err(raised(
                "picard.PicardException",
                "nextSetsIterator is expected to be empty, but already contains data.",
            ));
        }
        let graph = UmiGraph::new(
            &mut set,
            &self.umiTag,
            self.molecularIdentifierTag.as_deref(),
            self.allowMissingUmis,
            self.duplexUmi,
        )?;
        let rep=graph.set.getRepresentative().ok_or_else(||raised("java.lang.NullPointerException",
            r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadGroup()" because the return value of "htsjdk.samtools.DuplicateSet.getRepresentative()" is null"#))?;
        let group=rep.getReadGroup().map_err(record_error)?.ok_or_else(||raised("java.lang.NullPointerException",
            r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getLibrary()" because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#))?;
        let library = group.getLibrary().map(JStr::from);
        let metrics = self
            .umiMetricsMap
            .compute_if_absent(library, |key| UmiMetrics::with_library(key.clone()));
        let mut subsets = graph.into_subsets(self.maxEditDistanceToJoin)?;
        for subset in &mut subsets {
            for rec in subset.getRecords().map_err(record_error)? {
                let Some(current) = UmiUtil::getTopStrandNormalizedUmi(
                    Some(rec),
                    Some(&self.umiTag),
                    self.duplexUmi,
                )?
                else {
                    continue;
                };
                if current.contains('N') {
                    metrics.addUmiObservationN();
                    continue;
                }
                let observed = JStr::from(current.as_str());
                let length = UmiUtil::getUmiLength(Some(&observed))?;
                // The first-read flag is shared by all libraries in this
                // iterator, while the mean is stored in each library.
                if !self.haveWeSeenFirstRead {
                    metrics.MEAN_UMI_LENGTH = f64::from(length);
                    self.haveWeSeenFirstRead = true;
                } else if metrics.MEAN_UMI_LENGTH != f64::from(length) {
                    return Err(raised(
                        "picard.PicardException",
                        "UMIs of differing lengths were found.",
                    ));
                }
                let inferred = rec
                    .getTransientAttribute(UmiUtil::INFERRED_UMI_TRANSIENT_TAG)
                    .and_then(|v| v.downcast::<String>().ok())
                    .ok_or_else(|| {
                        ThrowableRef::from(exceptions::without_message(
                            "java.lang.NullPointerException",
                        ))
                    })?;
                let distance = StringUtil::hammingDistance(&current, &inferred)
                    .map_err(|s| raised("java.lang.IllegalArgumentException", s))?;
                metrics.OBSERVED_BASE_ERRORS = metrics
                    .OBSERVED_BASE_ERRORS
                    .wrapping_add(i64::from(distance));
                self.observedUmiBases = self.observedUmiBases.wrapping_add(i64::from(length));
                metrics.addUmiObservation(Some(&observed), Some(&JStr::from(inferred.as_str())))?;
            }
        }
        metrics.DUPLICATE_SETS_WITH_UMI = metrics
            .DUPLICATE_SETS_WITH_UMI
            .wrapping_add(subsets.len() as i64);
        metrics.DUPLICATE_SETS_IGNORING_UMI = metrics.DUPLICATE_SETS_IGNORING_UMI.wrapping_add(1);
        self.nextSetsIterator = subsets.into_iter();
        Ok(())
    }
}
