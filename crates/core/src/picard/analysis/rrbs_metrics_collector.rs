/*
 * The MIT License
 *
 * Copyright (c) 2013 The Broad Institute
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

#![allow(non_snake_case)]
use super::{
    metric_accumulation_level::MetricAccumulationLevel,
    rrbs_cpg_detail_metrics::RrbsCpgDetailMetrics, rrbs_metrics::RrbsMetrics,
    rrbs_summary_metrics::RrbsSummaryMetrics,
};
use crate::helpers::exceptions::{Outcome, error, library_error, record_error};
use crate::picard::metrics::{
    multi_level_collector::{ChildRef, CollectorFactory, MultiLevelCollector},
    multilevel_metrics::MultilevelMetrics,
    per_unit_metric_collector::PerUnitMetricCollector,
    sam_record_and_reference::{RecordRef, ReferenceRef, SAMRecordAndReference},
    sam_record_and_reference_multi_level_collector::SAMRecordAndReferenceMultiLevelCollector,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord,
    util::{Histogram, HistogramKey, SequenceUtil as Seq},
};
use rupicard_jdk::java::lang::math::round_f64;
use std::{borrow::Cow, cell::RefCell, rc::Rc};

#[derive(Clone, Debug)]
pub struct CpgLocation {
    sequence: Rc<str>,
    position: i32,
}
impl CpgLocation {
    pub fn new(sequence: impl Into<Rc<str>>, position: i32) -> Self {
        Self {
            sequence: sequence.into(),
            position,
        }
    }
    pub fn compareTo(&self, other: &Self) -> i32 {
        if self.sequence != other.sequence {
            for (a, b) in self
                .sequence
                .encode_utf16()
                .zip(other.sequence.encode_utf16())
            {
                if a != b {
                    return i32::from(a) - i32::from(b);
                }
            }
            return (self.sequence.encode_utf16().count() as i32)
                - (other.sequence.encode_utf16().count() as i32);
        }
        self.position.cmp(&other.position) as i32
    }
    pub fn equals(&self, other: Option<&Self>) -> bool {
        other.is_some_and(|x| self.position == x.position && self.sequence == x.sequence)
    }
    pub fn hashCode(&self) -> i32 {
        self.sequence
            .encode_utf16()
            .fold(0i32, |h, u| h.wrapping_mul(31).wrapping_add(i32::from(u)))
            .wrapping_mul(31)
            .wrapping_add(self.position)
    }
    pub fn getSequence(&self) -> &str {
        &self.sequence
    }
    pub fn getPosition(&self) -> i32 {
        self.position
    }
}
impl HistogramKey for CpgLocation {
    fn histogramCompare(&self, other: &Self) -> i32 {
        self.compareTo(other)
    }
    fn histogramHashCode(&self) -> i32 {
        self.hashCode()
    }
    fn histogramText(&self) -> String {
        format!("picard.analysis.CpgLocation@{:x}", self.hashCode())
    }
}

#[derive(Clone, Copy)]
pub struct RrbsOptions {
    cQualityThreshold: i32,
    nextBaseQualityThreshold: i32,
    minReadLength: i32,
    maxMismatchRate: f64,
}
pub struct RrbsMetricsCollector {
    pub levels: MultiLevelCollector<RrbsOptions>,
}
impl RrbsMetricsCollector {
    pub fn new(
        accumulationLevels: &[MetricAccumulationLevel],
        samRgRecords: &[SAMReadGroupRecord],
        cQualityThreshold: i32,
        nextBaseQualityThreshold: i32,
        minReadLength: i32,
        maxMismatchRate: f64,
    ) -> Outcome<Self> {
        let mut levels = MultiLevelCollector::new(RrbsOptions {
            cQualityThreshold,
            nextBaseQualityThreshold,
            minReadLength,
            maxMismatchRate,
        });
        let groups = samRgRecords.iter().cloned().map(Some).collect::<Vec<_>>();
        levels.setup(Some(accumulationLevels), Some(&groups))?;
        Ok(Self { levels })
    }
    pub fn makeChildCollector(
        options: RrbsOptions,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> PerUnitRrbsMetricsCollector {
        PerUnitRrbsMetricsCollector::new(options, sample, library, readGroup)
    }
    // Preserve Arrays.copyOfRange padding. Forward blocks within bounds need no copies.
    fn getFragment(fullArray: &[u8], fragmentStart: i32, length: i32) -> Outcome<Cow<'_, [u8]>> {
        let end = fragmentStart.wrapping_add(length);
        if length < 0 {
            return Err(error(
                "java.lang.IllegalArgumentException",
                format!("{fragmentStart} > {end}"),
            )
            .into());
        }
        if fragmentStart < 0 {
            return Err(error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "arraycopy: source index {fragmentStart} out of bounds for byte[{}]",
                    fullArray.len()
                ),
            )
            .into());
        }
        let start = fragmentStart as usize;
        let tail = fullArray.get(start..).ok_or_else(|| {
            error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "arraycopy: length {} is negative",
                    (fullArray.len() as i32).wrapping_sub(fragmentStart)
                ),
            )
        })?;
        if let Some(slice) = tail.get(..length as usize) {
            return Ok(Cow::Borrowed(slice));
        }
        let mut fragment = vec![0; length as usize];
        fragment[..tail.len()].copy_from_slice(tail);
        Ok(Cow::Owned(fragment))
    }
    fn isC(refBase: u8, readBase: u8) -> bool {
        Seq::basesEqual(refBase, b'C') && Seq::bisulfiteBasesEqual(readBase, refBase)
    }
    fn isValidCpg(
        options: &RrbsOptions,
        refBases: &[u8],
        readBases: &[u8],
        readQualities: &[u8],
        index: usize,
    ) -> bool {
        Self::isC(refBases[index], readBases[index])
            && Seq::basesEqual(refBases[index + 1], readBases[index + 1])
            && Self::isAboveCytoQcThreshold(options, readQualities, index)
    }
    fn isAboveCytoQcThreshold(options: &RrbsOptions, readQualities: &[u8], index: usize) -> bool {
        index + 1 < readQualities.len()
            && i32::from(readQualities[index] as i8) >= options.cQualityThreshold
            && i32::from(readQualities[index + 1] as i8) >= options.nextBaseQualityThreshold
    }
    fn getCurRefIndex(refStart: i32, blockLength: i32, idx: i32, isNegative: bool) -> i32 {
        if isNegative {
            refStart
                .wrapping_add(blockLength.wrapping_sub(1))
                .wrapping_sub(idx)
                .wrapping_sub(1)
        } else {
            refStart.wrapping_add(idx)
        }
    }
}
impl CollectorFactory for RrbsOptions {
    type Arg = SAMRecordAndReference;
    type Child = PerUnitRrbsMetricsCollector;
    fn makeArg(
        &mut self,
        record: Option<RecordRef>,
        reference: Option<ReferenceRef>,
    ) -> Outcome<Self::Arg> {
        Ok(SAMRecordAndReferenceMultiLevelCollector::makeArg(
            record, reference,
        ))
    }
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Outcome<Option<ChildRef<Self::Child>>> {
        Ok(Some(Rc::new(RefCell::new(
            RrbsMetricsCollector::makeChildCollector(*self, sample, library, readGroup),
        ))))
    }
}
pub struct PerUnitRrbsMetricsCollector {
    options: RrbsOptions,
    labels: MultilevelMetrics,
    sequence: Rc<str>,
    nCytoConverted: i32,
    nCytoTotal: i32,
    cpgTotal: Histogram<CpgLocation>,
    cpgConverted: Histogram<CpgLocation>,
    mappedRecordCount: i32,
    smallReadCount: i32,
    mismatchCount: i32,
    noCpgCount: i32,
    cytoConversionRate: f64,
    cpgConversionRate: f64,
    nCpgSeen: i32,
    nCpgConverted: i32,
    coverageMean: f64,
    coverageMedian: i32,
}
impl PerUnitRrbsMetricsCollector {
    pub fn new(
        options: RrbsOptions,
        sample: Option<&str>,
        library: Option<&str>,
        readGroup: Option<&str>,
    ) -> Self {
        let labels = MultilevelMetrics {
            SAMPLE: sample.map(str::to_owned),
            LIBRARY: library.map(str::to_owned),
            READ_GROUP: readGroup.map(str::to_owned),
        };
        Self {
            options,
            labels,
            sequence: Rc::from(""),
            nCytoConverted: 0,
            nCytoTotal: 0,
            cpgTotal: Histogram::new(),
            cpgConverted: Histogram::new(),
            mappedRecordCount: 0,
            smallReadCount: 0,
            mismatchCount: 0,
            noCpgCount: 0,
            cytoConversionRate: 0.0,
            cpgConversionRate: 0.0,
            nCpgSeen: 0,
            nCpgConverted: 0,
            coverageMean: 0.0,
            coverageMedian: 0,
        }
    }
    fn buildSummaryMetrics(&self) -> RrbsSummaryMetrics {
        RrbsSummaryMetrics {
            multilevel: self.labels.clone(),
            READS_ALIGNED: Some(self.mappedRecordCount),
            NON_CPG_BASES: Some(self.nCytoTotal),
            NON_CPG_CONVERTED_BASES: Some(self.nCytoConverted),
            PCT_NON_CPG_BASES_CONVERTED: Some(self.cytoConversionRate),
            CPG_BASES_SEEN: Some(self.nCpgSeen),
            CPG_BASES_CONVERTED: Some(self.nCpgConverted),
            PCT_CPG_BASES_CONVERTED: Some(self.cpgConversionRate),
            MEAN_CPG_COVERAGE: Some(self.coverageMean),
            MEDIAN_CPG_COVERAGE: Some(self.coverageMedian),
            READS_IGNORED_SHORT: Some(self.smallReadCount),
            READS_WITH_NO_CPG: Some(self.noCpgCount),
            READS_IGNORED_MISMATCHES: Some(self.mismatchCount),
        }
    }
    fn buildDetailMetrics(&self) -> Vec<RrbsCpgDetailMetrics> {
        self.cpgTotal
            .values()
            .map(|bin| {
                let key = bin.getId();
                let total = bin.getValue() as i32;
                let converted = self
                    .cpgConverted
                    .get(key)
                    .map_or(0, |x| x.getValue() as i32);
                RrbsCpgDetailMetrics {
                    multilevel: self.labels.clone(),
                    SEQUENCE_NAME: Some(key.getSequence().to_owned()),
                    POSITION: Some(key.getPosition()),
                    TOTAL_SITES: Some(total),
                    CONVERTED_SITES: Some(converted),
                    PCT_CONVERTED: Some(if converted == 0 {
                        0.0
                    } else {
                        f64::from(converted) / f64::from(total)
                    }),
                }
            })
            .collect()
    }
}
impl PerUnitMetricCollector<SAMRecordAndReference> for PerUnitRrbsMetricsCollector {
    type File = Vec<RrbsMetrics>;
    fn acceptRecord(&mut self, args: &SAMRecordAndReference) -> Outcome<()> {
        self.mappedRecordCount = self.mappedRecordCount.wrapping_add(1);
        let rec=args.getSamRecord().ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadBases()" because "samRecord" is null"#))?;
        let record = rec.borrow();
        let readBases = record
            .tryGetReadBases()
            .map_err(record_error)?
            .unwrap_or_default();
        let readQualities = record
            .tryGetBaseQualities()
            .map_err(record_error)?
            .unwrap_or_default();
        let seq=args.getReferenceSequence().ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.reference.ReferenceSequence.getBases()" because "referenceSequence" is null"#))?;
        let reference = seq.borrow();
        let refBases = reference.getBases();
        let options = &self.options;
        if record.getReadLength() < options.minReadLength {
            self.smallReadCount = self.smallReadCount.wrapping_add(1);
            return Ok(());
        }
        let mismatches =
            Seq::countMismatchesWithBisulfite(&record, refBases, true).map_err(library_error)?;
        if i64::from(mismatches)
            > round_f64(f64::from(record.getReadLength()) * options.maxMismatchRate)
        {
            self.mismatchCount = self.mismatchCount.wrapping_add(1);
            return Ok(());
        }
        let reverse = record.getReadNegativeStrandFlag();
        let mut recordCpgs = 0i32;
        for block in record.getAlignmentBlocks().map_err(record_error)? {
            let n = block.getLength();
            let start = block.getReferenceStart().wrapping_sub(1);
            let readStart = block.getReadStart().wrapping_sub(1);
            let mut genome = RrbsMetricsCollector::getFragment(refBases, start, n)?;
            let mut read = RrbsMetricsCollector::getFragment(readBases, readStart, n)?;
            let mut qualities = RrbsMetricsCollector::getFragment(readQualities, readStart, n)?;
            if reverse {
                Seq::reverseComplementInPlace(genome.to_mut());
                Seq::reverseComplementInPlace(read.to_mut());
                Seq::reverseQualities(qualities.to_mut());
            }
            let mut i = 0usize;
            while i + 1 < genome.len() {
                if Seq::basesEqual(genome[i], b'C') && Seq::basesEqual(genome[i + 1], b'G') {
                    if RrbsMetricsCollector::isValidCpg(options, &genome, &read, &qualities, i) {
                        recordCpgs = recordCpgs.wrapping_add(1);
                        let pos = RrbsMetricsCollector::getCurRefIndex(start, n, i as i32, reverse);
                        if self.sequence.as_ref() != record.getReferenceName() {
                            self.sequence = Rc::from(record.getReferenceName())
                        }
                        let key = CpgLocation::new(self.sequence.clone(), pos);
                        self.cpgTotal.increment(key.clone());
                        if Seq::isBisulfiteConverted(read[i], genome[i]) {
                            self.cpgConverted.increment(key)
                        }
                    }
                    i += 1;
                // Picard checks the full unreversed quality array at the block-relative
                // offset here, unlike the trimmed, oriented array used for CpG sites.
                } else if RrbsMetricsCollector::isC(genome[i], read[i])
                    && RrbsMetricsCollector::isAboveCytoQcThreshold(options, readQualities, i)
                    && Seq::bisulfiteBasesEqualOnStrand(false, read[i + 1], genome[i + 1])
                {
                    self.nCytoTotal = self.nCytoTotal.wrapping_add(1);
                    if Seq::isBisulfiteConverted(read[i], genome[i]) {
                        self.nCytoConverted = self.nCytoConverted.wrapping_add(1)
                    }
                }
                i += 1;
            }
        }
        if recordCpgs == 0 {
            self.noCpgCount = self.noCpgCount.wrapping_add(1)
        }
        Ok(())
    }
    fn finish(&mut self) -> Outcome<()> {
        self.cytoConversionRate = if self.nCytoTotal == 0 {
            0.0
        } else {
            f64::from(self.nCytoConverted) / f64::from(self.nCytoTotal)
        };
        self.nCpgSeen = self.cpgTotal.getSumOfValues() as i32;
        self.nCpgConverted = self.cpgConverted.getSumOfValues() as i32;
        self.cpgConversionRate = if self.nCpgSeen == 0 {
            0.0
        } else {
            f64::from(self.nCpgConverted) / f64::from(self.nCpgSeen)
        };
        self.coverageMean = self.cpgTotal.getMeanBinSize();
        self.coverageMedian = self.cpgTotal.getMedianBinSize() as i32;
        Ok(())
    }
    fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> Outcome<()> {
        let summary = Rc::new(RefCell::new(self.buildSummaryMetrics()));
        let details = self
            .buildDetailMetrics()
            .into_iter()
            .map(|row| Some(Rc::new(RefCell::new(row))))
            .collect();
        let rrbs = RrbsMetrics::new(Some(summary), Some(Rc::new(RefCell::new(details))));
        file.ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.metrics.MetricsFile.addMetric(htsjdk.samtools.metrics.MetricBase)" because "metricsFile" is null"#))?.push(rrbs);
        Ok(())
    }
}

/// Observed with Picard: the exception for the read has a second one as its cause.
#[test]
fn a_read_past_the_end_of_its_contig_fails_with_a_cause() {
    use crate::picard::analysis::gc_bias_metrics_collector::GcBiasMetricsCollector;
    use ruhtsjdk::htsjdk::samtools::{
        SAMFileHeader, SAMRecord, SAMSequenceRecord, reference::ReferenceSequence,
    };
    use std::{cell::RefCell, sync::Arc};
    let mut header = SAMFileHeader::new();
    header
        .addSequence(SAMSequenceRecord::new("c", 120).unwrap())
        .unwrap();
    let mut record = SAMRecord::new(Some(Arc::new(header)));
    record.setReadName("r");
    record.setReferenceIndex(0).unwrap();
    record.setAlignmentStart(1);
    record.setCigarString("130M");
    record.setReadBases(b"ACGTACGTAC".repeat(13));
    record.setBaseQualities(vec![30; 130]);
    let record = Rc::new(RefCell::new(record));
    let contig = ReferenceSequence::new("c", 0, b"ACGT".repeat(30));
    let contig = Rc::new(RefCell::new(contig));
    let levels = [MetricAccumulationLevel::ALL_READS];
    let mut rrbs = RrbsMetricsCollector::new(&levels, &[], 20, 10, 5, 0.1).unwrap();
    let mut gc = GcBiasMetricsCollector::new(&levels, vec![0; 101], &[], 100, false).unwrap();
    for error in [
        rrbs.levels
            .acceptRecord(Some(record.clone()), Some(contig.clone())),
        gc.levels.acceptRecord(Some(record), Some(contig)),
    ] {
        let error = error.unwrap_err();
        let text =
            "htsjdk.samtools.SAMException: Exception counting mismatches for read r\t0\tc\t1\t";
        assert!(error.toString().to_string().starts_with(text));
        assert_eq!(
            error.getCause().unwrap().toString().to_string(),
            "java.lang.ArrayIndexOutOfBoundsException: Index 120 out of bounds for length 120"
        );
    }
}
