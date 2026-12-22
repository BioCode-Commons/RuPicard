//! Native CollectSamErrorMetrics from Picard 3.5.0.
// Copyright (c) 2018 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    base_error_aggregation::BaseErrorAggregation,
    error_metric::ErrorMetric,
    error_type::{CalculatedMetric, ErrorCalculator, ErrorType},
    read_base_stratification::{
        BoxedStratifier, CollectionStratifier, ReadBaseStratification, Stratifier,
    },
};
use crate::picard::cmdline::command_line_program::{NativeResult, local_path, native_double_text};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, SamReader, SamReaderFactory, SortOrder,
        metrics::{MetricBase, MetricField, MetricsFile},
        reference::{
            ReferenceSequenceFileWalker, SAMLocusAndReference, SamLocusAndReferenceIterator,
        },
        util::{
            AlignmentType, IOUtil, IntervalList, LocusInfo, QualityUtil, RecordAndOffset,
            SamLocusIterator,
        },
    },
    tribble::{CloseableTribbleIterator, util::ParsingUtils},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_jdk::java::{
    lang::throwable::{JResult, JavaException},
    util::random::Random,
};
use std::{collections::HashSet, iter::Peekable, path::Path};
type Aggregation = BaseErrorAggregation<'static, ErrorCalculator, BoxedStratifier>;
type Cursor<'a> = Peekable<Box<dyn CloseableTribbleIterator<VariantContext> + 'a>>;
fn exception(class: &'static str, s: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(s.into().into()),
    }
}
fn invalid(s: impl Into<String>) -> JavaException {
    exception("java.lang.IllegalArgumentException", s)
}
fn picard(s: impl Into<String>) -> JavaException {
    exception("picard.PicardException", s)
}
pub struct CollectSamErrorMetrics {
    pub INPUT: String,
    pub OUTPUT: String,
    pub ERROR_METRICS: Vec<String>,
    pub ERROR_VALUE: Option<ErrorType>,
    pub STRATIFIER_VALUE: Option<Stratifier>,
    pub VCF: Option<String>,
    pub INTERVALS: Vec<String>,
    pub MIN_MAPPING_Q: i32,
    pub MIN_BASE_Q: i32,
    pub PRIOR_Q: i32,
    pub MAX_LOCI: i64,
    pub LONG_HOMOPOLYMER: i32,
    pub LOCATION_BIN_SIZE: i32,
    pub PROBABILITY: f64,
    pub PROGRESS_STEP_INTERVAL: i32,
    pub INTERVAL_ITERATOR: bool,
    pub FILE_EXTENSION: String,
    pub REFERENCE_SEQUENCE: Option<String>,
    pub headers: MetricsFile<i32>,
    pub nTotalLoci: i64,
    pub nSkippedLoci: i64,
    pub nProcessedLoci: i64,
    random: Random,
    aggregatorList: Vec<Aggregation>,
    previouslySeenDeletions: Vec<(RecordAndOffset, (i32, i32))>,
    currentLocus: Option<(i32, i32)>,
}
pub const DEFAULT_DIRECTIVES: [&str; 26] = [
    "ERROR",
    "ERROR:BASE_QUALITY",
    "ERROR:INSERT_LENGTH",
    "ERROR:GC_CONTENT",
    "ERROR:READ_DIRECTION",
    "ERROR:PAIR_ORIENTATION",
    "ERROR:HOMOPOLYMER",
    "ERROR:BINNED_HOMOPOLYMER",
    "ERROR:CYCLE",
    "ERROR:READ_ORDINALITY",
    "ERROR:READ_ORDINALITY:CYCLE",
    "ERROR:READ_ORDINALITY:HOMOPOLYMER",
    "ERROR:READ_ORDINALITY:GC_CONTENT",
    "ERROR:READ_ORDINALITY:PRE_DINUC",
    "ERROR:MAPPING_QUALITY",
    "ERROR:READ_GROUP",
    "ERROR:MISMATCHES_IN_READ",
    "ERROR:ONE_BASE_PADDED_CONTEXT",
    "OVERLAPPING_ERROR",
    "OVERLAPPING_ERROR:BASE_QUALITY",
    "OVERLAPPING_ERROR:INSERT_LENGTH",
    "OVERLAPPING_ERROR:READ_ORDINALITY",
    "OVERLAPPING_ERROR:READ_ORDINALITY:CYCLE",
    "OVERLAPPING_ERROR:READ_ORDINALITY:HOMOPOLYMER",
    "OVERLAPPING_ERROR:READ_ORDINALITY:GC_CONTENT",
    "INDEL_ERROR",
];
impl Default for CollectSamErrorMetrics {
    fn default() -> Self {
        Self {
            INPUT: String::new(),
            OUTPUT: String::new(),
            ERROR_METRICS: DEFAULT_DIRECTIVES.map(str::to_owned).into(),
            ERROR_VALUE: None,
            STRATIFIER_VALUE: None,
            VCF: None,
            INTERVALS: Vec::new(),
            MIN_MAPPING_Q: 20,
            MIN_BASE_Q: 20,
            PRIOR_Q: 30,
            MAX_LOCI: 0,
            LONG_HOMOPOLYMER: 6,
            LOCATION_BIN_SIZE: 2500,
            PROBABILITY: 1.0,
            PROGRESS_STEP_INTERVAL: 100000,
            INTERVAL_ITERATOR: false,
            FILE_EXTENSION: String::new(),
            REFERENCE_SEQUENCE: None,
            headers: MetricsFile::new(),
            nTotalLoci: 0,
            nSkippedLoci: 0,
            nProcessedLoci: 0,
            random: Random::new(42),
            aggregatorList: Vec::new(),
            previouslySeenDeletions: Vec::new(),
            currentLocus: None,
        }
    }
}
impl CollectSamErrorMetrics {
    pub fn requiresReference(&self) -> bool {
        true
    }
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let mut errors = Vec::new();
        if self.ERROR_VALUE.is_some() {
            errors.push("ERROR_VALUE is a fake argument that is only there to show what are the different Error aggregation options. Please use it within the ERROR_METRICS argument.".into())
        }
        if self.STRATIFIER_VALUE.is_some() {
            errors.push("STRATIFIER_VALUE is a fake argument that is only there to show what are the different Stratification options. Please use it within the STRATIFIER_VALUE argument.".into())
        }
        for (key, value) in [
            ("MIN_MAPPING_Q", i64::from(self.MIN_MAPPING_Q)),
            ("MIN_BASE_Q", i64::from(self.MIN_BASE_Q)),
            ("PRIOR_Q", i64::from(self.PRIOR_Q)),
            ("MAX_LOCI", self.MAX_LOCI),
            ("LONG_HOMOPOLYMER", i64::from(self.LONG_HOMOPOLYMER)),
        ] {
            if value < 0 {
                let rule = if key == "PRIOR_Q" {
                    "2 or more"
                } else {
                    "non-negative"
                };
                errors.push(format!("{key} must be {rule}. found value: {value}"))
            }
        }
        if self.PROBABILITY < 0.0 || self.PROBABILITY > 1.0 {
            errors.push(format!(
                "PROBABILITY must be between 0 and 1. found value: {}",
                native_double_text(self.PROBABILITY)
            ))
        }
        (!errors.is_empty()).then_some(errors)
    }
    pub fn parseDirective(directive: &str) -> JResult<Aggregation> {
        let max = Stratifier::values().len() + 1;
        let mut terms = vec![""; max + 1];
        let n = ParsingUtils::splitIntoWithCondense(directive, &mut terms, ':', false)
            .map_err(invalid)?;
        if n > max {
            return Err(invalid(format!(
                "Cannot parse more than the number of different stratifiers plus one ({max}) terms in a single directive. (What are you trying to do?)"
            )));
        }
        if n == 0 {
            return Err(invalid("Found no directives at all. Cannot process."));
        }
        let trim = |c: char| c <= ' ';
        let stratifier = if n == 1 {
            Stratifier::ALL.makeStratifier()
        } else {
            let stratifiers = terms[1..n]
                .iter()
                .map(|t| Stratifier::valueOf(t.trim_matches(trim)).map(Stratifier::makeStratifier))
                .collect::<JResult<Vec<_>>>()?;
            BoxedStratifier::new(CollectionStratifier::new(stratifiers)?)
        };
        let supplier = ErrorType::valueOf(Some(terms[0].trim_matches(trim)))?.getErrorSupplier();
        Ok(Aggregation::new(
            Some(supplier.for_aggregation()),
            Some(stratifier),
        ))
    }
    pub fn getAggregatorList(&self) -> JResult<Vec<Aggregation>> {
        ReadBaseStratification::setLongHomopolymer(self.LONG_HOMOPOLYMER);
        ReadBaseStratification::setLocationBinSize(self.LOCATION_BIN_SIZE);
        let mut seen = HashSet::new();
        let mut items = Vec::new();
        for d in &self.ERROR_METRICS {
            let mut agg = Self::parseDirective(d)?;
            let suffix = agg.getSuffix()?;
            if !seen.insert(suffix.clone()) {
                return Err(invalid(format!(
                    "Duplicated suffix ({suffix}) found in aggregator class picard.sam.SamErrorMetric.BaseErrorAggregation."
                )));
            }
            items.push(agg)
        }
        Ok(items)
    }
    pub fn initializeAggregationState(&mut self) -> JResult<()> {
        self.random = Random::new(42);
        self.aggregatorList = self.getAggregatorList()?;
        self.nTotalLoci = 0;
        self.nSkippedLoci = 0;
        self.nProcessedLoci = 0;
        Ok(())
    }
    pub fn processDeletionLocus(
        &mut self,
        rao: &RecordAndOffset,
        info: &LocusInfo,
    ) -> JResult<bool> {
        let key = (info.getSequenceIndex(), info.getPosition());
        if self.currentLocus != Some(key) {
            self.currentLocus = Some(key);
            self.previouslySeenDeletions
                .retain(|(_, p)| p.0 == key.0 && p.1.abs_diff(key.1) <= 1);
        }
        for (old, loc) in &mut self.previouslySeenDeletions {
            if old
                .getRecord()
                .equals(rao.getRecord())
                .map_err(|e| exception(e.className(), e.getMessageOrNull().unwrap_or_default()))?
            {
                *loc = key;
                return Ok(true);
            }
        }
        self.previouslySeenDeletions.push((rao.clone(), key));
        Ok(false)
    }
    pub fn addRecordAndOffset(
        &mut self,
        at: &RecordAndOffset,
        info: &SAMLocusAndReference,
    ) -> JResult<()> {
        let deletion = at.getAlignmentType() == AlignmentType::Deletion;
        if deletion && self.processDeletionLocus(at, info.getLocus())? {
            return Ok(());
        }
        for item in &mut self.aggregatorList {
            if at.getRecord().getMappingQuality() >= self.MIN_MAPPING_Q {
                if !deletion {
                    let q=at.getRecord().getBaseQualities().ok_or_else(||exception("java.lang.NullPointerException","Cannot load from byte array because the return value of \"htsjdk.samtools.SAMRecord.getBaseQualities()\" is null"))?;
                    let b = *q.get(at.getOffset() as usize).ok_or_else(|| {
                        exception(
                            "java.lang.ArrayIndexOutOfBoundsException",
                            format!(
                                "Index {} out of bounds for length {}",
                                at.getOffset(),
                                q.len()
                            ),
                        )
                    })?;
                    if i32::from(b as i8) < self.MIN_BASE_Q {
                        continue;
                    }
                }
                item.addBase(at, info)?
            }
        }
        Ok(())
    }
    pub fn addLocusBases(&mut self, info: &SAMLocusAndReference) -> JResult<()> {
        for a in info
            .getRecordAndOffsets()
            .iter()
            .chain(info.getLocus().getDeletedInRecord())
            .chain(info.getLocus().getInsertedInRecord())
        {
            self.addRecordAndOffset(a, info)?
        }
        Ok(())
    }
    pub fn CompareVariantContextToLocus(
        dict: &SAMSequenceDictionary,
        v: &VariantContext,
        l: &LocusInfo,
    ) -> i32 {
        let d = dict
            .getSequenceIndex(v.getContig())
            .wrapping_sub(l.getSequenceIndex());
        let p = l.getPosition();
        if d < 0 {
            i32::MIN
        } else if d > 0 {
            i32::MAX
        } else if p < v.getStart() {
            v.getStart().wrapping_sub(p)
        } else if p > v.getEnd() {
            v.getEnd().wrapping_sub(p)
        } else {
            0
        }
    }
    fn initializeVcfDataSource(&self) -> NativeResult<Option<VCFFileReader>> {
        let Some(input) = &self.VCF else {
            return Ok(None);
        };
        let mut reader = VCFFileReader::withRequirement(local_path(input)?, true).map_err(|e| {
 // The indexed path's finally clause closes the unassigned field if construction fails.
 if self.INTERVAL_ITERATOR {exception("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.variant.vcf.VCFFileReader.close()" because "this.vcfFileReader" is null"#)}
 else {exception("htsjdk.tribble.TribbleException",e.to_string())}
})?;
        if self.INTERVAL_ITERATOR && !reader.isQueryable()? {
            return Err(picard("Cannot query VCF File!  VCF Files must be queryable!  Please index input VCF and re-run.").into());
        }
        Ok(Some(reader))
    }
    fn advanceIteratorAndCheckLocus(
        cursor: &mut Cursor<'_>,
        locus: &LocusInfo,
        dict: &SAMSequenceDictionary,
    ) -> NativeResult<bool> {
        loop {
            match cursor.peek() {
                None => return Ok(false),
                Some(Err(_)) => {
                    cursor.next().unwrap()?;
                }
                Some(Ok(v)) => {
                    let cmp = Self::CompareVariantContextToLocus(dict, v, locus);
                    if !v.isFiltered() && cmp >= 0 {
                        return Ok(cmp == 0);
                    }
                    cursor.next().unwrap()?;
                }
            }
        }
    }
    fn checkLocus(
        reader: Option<&mut VCFFileReader>,
        locus: Option<&LocusInfo>,
    ) -> NativeResult<bool> {
        let Some(l) = locus else { return Ok(false) };
        let mut it=reader.ok_or_else(||exception("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.variant.vcf.VCFFileReader.query(htsjdk.samtools.util.Locatable)" because "vcfFileReader" is null"#))?.queryLocus(l)?;
        let mut hit = false;
        for v in it.by_ref() {
            if !v?.isFiltered() {
                hit = true;
                break;
            }
        }
        it.close();
        Ok(hit)
    }
    fn checkLocusForVariantOverlap(
        source: &mut Source<'_>,
        locus: &LocusInfo,
        dict: &SAMSequenceDictionary,
    ) -> NativeResult<bool> {
        match source {
            Source::Empty => Ok(false),
            Source::Indexed(reader) => Self::checkLocus(reader.as_deref_mut(), Some(locus)),
            Source::Streaming(it) => Self::advanceIteratorAndCheckLocus(it, locus, dict),
        }
    }
    fn closeVcfDataSource(reader: &mut Option<VCFFileReader>) -> NativeResult<()> {
        if let Some(v) = reader {
            v.close()?
        }
        Ok(())
    }
    fn getIntervals(&self, dict: &SAMSequenceDictionary) -> NativeResult<Option<IntervalList>> {
        let mut region: Option<IntervalList> = None;
        for path in &self.INTERVALS {
            if !Path::new(path).exists() {
                return Err(invalid(format!("Input file {path} doesn't seem to exist. ")).into());
            }
            let temp = IntervalList::fromFile(path)?;
            dict.assertSameDictionary(temp.getHeader().getSequenceDictionary())
                .map_err(|m| exception("java.lang.AssertionError", m))?;
            region = Some(if let Some(left) = region {
                left.intersection(&temp)?
            } else {
                temp
            })
        }
        Ok(region)
    }
    fn createSamLocusAndReferenceIterator<'a, 'reference, 'reader, 'input>(
        &mut self,
        loci: &'a mut SamLocusIterator<'reader, 'input>,
        walker: &'a mut ReferenceSequenceFileWalker<'reference>,
    ) -> NativeResult<SamLocusAndReferenceIterator<'a, 'reference, 'reader, 'input>> {
        loci.setIncludeIndels(true)?;
        loci.setEmitUncoveredLoci(false)?;
        loci.setMappingQualityScoreCutoff(self.MIN_MAPPING_Q);
        loci.setQualityScoreCutoff(self.MIN_BASE_Q)?;
        for a in &mut self.aggregatorList {
            IOUtil::assertFileIsWritable(format!(
                "{}{}{}",
                self.OUTPUT,
                a.getSuffix()?,
                self.FILE_EXTENSION
            ))
            .map_err(|e| exception(e.className(), e.getMessage()))?;
        }
        let mut it = SamLocusAndReferenceIterator::new(walker, loci)?;
        it.hasNext()?;
        Ok(it)
    }
    fn processData(&mut self) -> NativeResult<i32> {
        let mut factory = SamReaderFactory::makeDefault();
        let reference = self
            .REFERENCE_SEQUENCE
            .clone()
            .ok_or_else(|| invalid("A reference sequence is required."))?;
        factory.referenceSequence(&reference)?;
        let mut sam = factory.openPath(local_path(&self.INPUT)?)?;
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference)?;
        let mut reader = self.initializeVcfDataSource()?;
        let result = (|| -> NativeResult<i32> {
            let mut source = if self.INTERVAL_ITERATOR {
                Source::Indexed(reader.as_mut())
            } else if let Some(input) = reader.as_mut() {
                Source::Streaming(Box::new(input.iterator()?.peekable()))
            } else {
                Source::Empty
            };
            let header = sam
                .getFileHeader()
                .ok_or_else(|| picard("Missing header"))?;
            if header.getSortOrder() != SortOrder::coordinate {
                return Err(picard("Input BAM must be sorted by coordinate").into());
            }
            let dict=walker.getSequenceDictionary().ok_or_else(||exception("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.assertSameDictionary(htsjdk.samtools.SAMSequenceDictionary)" because "this.sequenceDictionary" is null"#))?.clone();
            dict.assertSameDictionary(header.getSequenceDictionary())
                .map_err(|m| exception("java.lang.AssertionError", m))?;
            let intervals = self.getIntervals(&dict)?;
            let use_index = sam.hasIndex();
            let mut loci = SamLocusIterator::withOptions(&mut sam, intervals.as_ref(), use_index)?;
            let mut it = self.createSamLocusAndReferenceIterator(&mut loci, &mut walker)?;
            while let Some(info) = it.nextLocus()? {
                if self.random.nextDouble() > self.PROBABILITY {
                    continue;
                }
                self.nTotalLoci = self.nTotalLoci.wrapping_add(1);
                if Self::checkLocusForVariantOverlap(&mut source, info.getLocus(), &dict)? {
                    self.nSkippedLoci = self.nSkippedLoci.wrapping_add(1);
                    continue;
                }
                self.addLocusBases(&info)?;
                self.nProcessedLoci = self.nProcessedLoci.wrapping_add(1);
                if self.PROGRESS_STEP_INTERVAL == 0 {
                    return Err(exception("java.lang.ArithmeticException", "/ by zero").into());
                }
                if self.MAX_LOCI != 0 && self.nProcessedLoci >= self.MAX_LOCI {
                    break;
                }
            }
            Ok(0)
        })();
        let reference_close = walker.close();
        let sam_close = sam.close();
        Self::closeVcfDataSource(&mut reader)?;
        let code = result?;
        reference_close?;
        sam_close?;
        Ok(code)
    }
    pub fn writeMetricsFileForAggregator(&mut self, index: usize) -> NativeResult<()> {
        let agg = &mut self.aggregatorList[index];
        let mut out = MetricsFile::<i32>::new();
        for h in self.headers.getHeaders() {
            out.addHeader(h.clone())
        }
        ErrorMetric::setPriorError(
            QualityUtil::getErrorProbabilityFromPhredScore(self.PRIOR_Q)
                .map_err(|e| exception("java.lang.ArrayIndexOutOfBoundsException", e))?,
        );
        let suffix = agg.getSuffix()?;
        for m in agg.getMetrics()? {
            if let Some(row) = metric_row(m, suffix.starts_with("error")) {
                out.addMetric(row)
            }
        }
        out.writeFile(format!("{}.{suffix}{}", self.OUTPUT, self.FILE_EXTENSION))?;
        Ok(())
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        self.initializeAggregationState()?;
        IOUtil::assertFileIsReadable(local_path(&self.INPUT)?)
            .map_err(|e| exception(e.className(), e.getMessage()))?;
        if let Some(v) = &self.VCF {
            IOUtil::assertFileIsReadable(local_path(v)?)
                .map_err(|e| exception(e.className(), e.getMessage()))?
        }
        IOUtil::assertFileIsReadableNullable(self.REFERENCE_SEQUENCE.as_deref().map(Path::new))
            .map_err(|e| exception(e.className(), e.getMessage()))?;
        for i in &self.INTERVALS {
            IOUtil::assertFileIsReadable(i).map_err(|e| exception(e.className(), e.getMessage()))?
        }
        let rc = self.processData()?;
        if rc == 0 {
            for i in 0..self.aggregatorList.len() {
                self.writeMetricsFileForAggregator(i)?
            }
        }
        Ok(rc)
    }
}
enum Source<'a> {
    Empty,
    Indexed(Option<&'a mut VCFFileReader>),
    Streaming(Box<Cursor<'a>>),
}
fn metric_row(row: CalculatedMetric, simple: bool) -> Option<MetricBase> {
    use ruhtsjdk::htsjdk::samtools::util::FormatValue;
    match row {
        CalculatedMetric::Simple(mut m) => {
            m.calculateDerivedFields();
            if simple && m.TOTAL_BASES == 0 {
                return None;
            }
            Some(MetricBase::withFields(
                "picard.sam.SamErrorMetric.BaseErrorMetric",
                [
                    MetricField::new("ERROR_BASES", m.ERROR_BASES),
                    MetricField::new("Q_SCORE", m.Q_SCORE),
                    MetricField::new(
                        "COVARIATE",
                        m.COVARIATE
                            .clone()
                            .map_or(FormatValue::Null, FormatValue::String),
                    ),
                    MetricField::new("TOTAL_BASES", m.TOTAL_BASES),
                ],
            ))
        }
        CalculatedMetric::Indel(mut m) => {
            m.calculateDerivedFields();
            if simple && m.TOTAL_BASES == 0 {
                return None;
            }
            Some(MetricBase::withFields(
                "picard.sam.SamErrorMetric.IndelErrorMetric",
                [
                    MetricField::new("NUM_INSERTIONS", m.NUM_INSERTIONS),
                    MetricField::new("NUM_INSERTED_BASES", m.NUM_INSERTED_BASES),
                    MetricField::new("INSERTIONS_Q", m.INSERTIONS_Q),
                    MetricField::new("NUM_DELETIONS", m.NUM_DELETIONS),
                    MetricField::new("NUM_DELETED_BASES", m.NUM_DELETED_BASES),
                    MetricField::new("DELETIONS_Q", m.DELETIONS_Q),
                    MetricField::new("ERROR_BASES", m.ERROR_BASES),
                    MetricField::new("Q_SCORE", m.Q_SCORE),
                    MetricField::new(
                        "COVARIATE",
                        m.COVARIATE
                            .clone()
                            .map_or(FormatValue::Null, FormatValue::String),
                    ),
                    MetricField::new("TOTAL_BASES", m.TOTAL_BASES),
                ],
            ))
        }
        CalculatedMetric::Overlapping(mut m) => {
            m.calculateDerivedFields();
            if simple && m.TOTAL_BASES == 0 {
                return None;
            }
            Some(MetricBase::withFields(
                "picard.sam.SamErrorMetric.OverlappingErrorMetric",
                [
                    MetricField::new(
                        "NUM_BASES_WITH_OVERLAPPING_READS",
                        m.NUM_BASES_WITH_OVERLAPPING_READS,
                    ),
                    MetricField::new(
                        "NUM_DISAGREES_WITH_REFERENCE_ONLY",
                        m.NUM_DISAGREES_WITH_REFERENCE_ONLY,
                    ),
                    MetricField::new(
                        "DISAGREES_WITH_REFERENCE_ONLY_Q",
                        m.DISAGREES_WITH_REFERENCE_ONLY_Q,
                    ),
                    MetricField::new(
                        "NUM_DISAGREES_WITH_REF_AND_MATE",
                        m.NUM_DISAGREES_WITH_REF_AND_MATE,
                    ),
                    MetricField::new(
                        "DISAGREES_WITH_REF_AND_MATE_ONLY_Q",
                        m.DISAGREES_WITH_REF_AND_MATE_ONLY_Q,
                    ),
                    MetricField::new("NUM_THREE_WAYS_DISAGREEMENT", m.NUM_THREE_WAYS_DISAGREEMENT),
                    MetricField::new(
                        "THREE_WAYS_DISAGREEMENT_ONLY_Q",
                        m.THREE_WAYS_DISAGREEMENT_ONLY_Q,
                    ),
                    MetricField::new(
                        "COVARIATE",
                        m.COVARIATE
                            .clone()
                            .map_or(FormatValue::Null, FormatValue::String),
                    ),
                    MetricField::new("TOTAL_BASES", m.TOTAL_BASES),
                ],
            ))
        }
    }
}
