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
use crate::helpers::{
    exceptions::{self, error, illegal_argument, picard_error},
    lifecycle::log,
    locus_threads::LocusThreads,
    uncaught,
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
            AlignmentType, IOUtil, IntervalList, LocusInfo, ProgressLogger, QualityUtil,
            RecordAndOffset, SamLocusIterator,
        },
    },
    tribble::{CloseableTribbleIterator, util::ParsingUtils},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_jdk::java::{lang::throwable::JResult, util::random::Random};
use std::{collections::HashSet, iter::Peekable, path::Path};

const CLASS: &str = "CollectSamErrorMetrics";

pub type Aggregation = BaseErrorAggregation<ErrorCalculator, BoxedStratifier>;
type Cursor<'a> = Peekable<Box<dyn CloseableTribbleIterator<VariantContext> + 'a>>;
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
            .map_err(illegal_argument)?;
        if n > max {
            return Err(illegal_argument(format!(
                "Cannot parse more than the number of different stratifiers plus one ({max}) terms in a single directive. (What are you trying to do?)"
            )));
        }
        if n == 0 {
            return Err(illegal_argument(
                "Found no directives at all. Cannot process.",
            ));
        }
        let trim = |c: char| c <= ' ';
        let stratifier = if n == 1 {
            Stratifier::ALL.makeStratifier()
        } else {
            let stratifiers = terms[1..n]
                .iter()
                .map(|t| Stratifier::valueOf(t.trim_matches(trim)).map(Stratifier::makeStratifier))
                .collect::<JResult<Vec<_>>>()?;
            CollectionStratifier::new(stratifiers)?.stratifier
        };
        let supplier = ErrorType::valueOf(Some(terms[0].trim_matches(trim)))?.getErrorSupplier();
        Ok(Aggregation::new(supplier.0, stratifier))
    }
    pub fn getAggregatorList(&self) -> JResult<Vec<Aggregation>> {
        ReadBaseStratification::setLongHomopolymer(self.LONG_HOMOPOLYMER);
        ReadBaseStratification::setLocationBinSize(self.LOCATION_BIN_SIZE);
        let mut seen = HashSet::new();
        let mut items = Vec::new();
        for d in &self.ERROR_METRICS {
            let agg = Self::parseDirective(d)?;
            let suffix = agg.getSuffix()?;
            if !seen.insert(suffix.clone()) {
                return Err(illegal_argument(format!(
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
    // Equivalence: EQP-SAM-ERRORS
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
        // Java asks a HashMap for the record.
        exceptions::check_hash_code(rao.getRecord())?;
        for (old, loc) in &mut self.previouslySeenDeletions {
            if old
                .getRecord()
                .equals(rao.getRecord())
                .map_err(exceptions::record_error)?
            {
                *loc = key;
                return Ok(true);
            }
        }
        self.previouslySeenDeletions.push((rao.clone(), key));
        Ok(false)
    }
    // Equivalence: EQP-SAM-ERRORS
    pub fn addRecordAndOffset(
        &mut self,
        at: &RecordAndOffset,
        info: &SAMLocusAndReference,
    ) -> JResult<()> {
        if self.counts(at, info)? {
            Self::aggregate(&mut self.aggregatorList, at, info)?
        }
        Ok(())
    }
    // Equivalence: EQP-SAM-ERRORS
    /// The same loop for the reader and the pool.
    #[inline(always)]
    pub fn aggregate(
        list: &mut [Aggregation],
        at: &RecordAndOffset,
        info: &SAMLocusAndReference,
    ) -> JResult<()> {
        for item in list {
            item.addBase(at, info)?
        }
        Ok(())
    }
    // Equivalence: EQP-SAM-ERRORS
    /// Whether the aggregators get this base.
    #[inline(always)]
    fn counts(&mut self, at: &RecordAndOffset, info: &SAMLocusAndReference) -> JResult<bool> {
        let deletion = at.getAlignmentType() == AlignmentType::Deletion;
        if deletion && self.processDeletionLocus(at, info.getLocus())? {
            return Ok(false);
        }
        // Every calculator sees the same mapping and base qualities. An empty
        // list must not trigger a quality lookup. See “Sam error aggregation”.
        if self.aggregatorList.is_empty() || at.getRecord().getMappingQuality() < self.MIN_MAPPING_Q
        {
            return Ok(false);
        }
        if !deletion {
            let q = at.getRecord().tryGetBaseQualities().map_err(exceptions::record_error)?.ok_or_else(|| {
                error("java.lang.NullPointerException", "Cannot load from byte array because the return value of \"htsjdk.samtools.SAMRecord.getBaseQualities()\" is null")
            })?;
            let b = *q.get(at.getOffset() as usize).ok_or_else(|| {
                error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!(
                        "Index {} out of bounds for length {}",
                        at.getOffset(),
                        q.len()
                    ),
                )
            })?;
            if i32::from(b as i8) < self.MIN_BASE_Q {
                return Ok(false);
            }
        }
        Ok(true)
    }
    pub fn addLocusBases(&mut self, info: &SAMLocusAndReference) -> JResult<()> {
        for a in Self::observations(info) {
            self.addRecordAndOffset(a, info)?
        }
        Ok(())
    }
    /// What `addLocusBases` goes through.
    pub fn observations(info: &SAMLocusAndReference) -> impl Iterator<Item = &RecordAndOffset> {
        info.getRecordAndOffsets()
            .iter()
            .chain(info.getLocus().getDeletedInRecord())
            .chain(info.getLocus().getInsertedInRecord())
    }
    // Equivalence: EQP-SAM-ERROR-BATCHES
    /// `addLocusBases` with other threads.
    fn passLocusBases(
        &mut self,
        info: SAMLocusAndReference,
        threads: &mut LocusThreads,
    ) -> NativeResult<()> {
        if threads.turn_to(&info)? {
            threads.alone(|| self.addLocusBases(&info))?;
            threads.merge_large(&mut self.aggregatorList);
            return Ok(());
        }
        let mut result = Ok(());
        for (place, a) in Self::observations(&info).enumerate() {
            match self.counts(a, &info) {
                Ok(true) => threads.add(place),
                Ok(false) => (),
                Err(e) => {
                    result = Err(e.into());
                    break;
                }
            }
        }
        // The bases before a failure still count: one of them may fail first.
        threads.end(info)?;
        result
    }
    // Equivalence: EQP-SAM-ERROR-BATCHES
    /// The end of the loop in `processData`. Returns whether it goes on.
    fn countLocus(
        &mut self,
        info: SAMLocusAndReference,
        contig: &mut Contig,
        threads: &mut Option<LocusThreads>,
        progress: Option<&mut ProgressLogger>,
    ) -> NativeResult<bool> {
        let position = info.getLocus().getPosition();
        contig.follow(info.getLocus());
        match threads {
            Some(threads) => self.passLocusBases(info, threads)?,
            None => self.addLocusBases(&info)?,
        }
        self.nProcessedLoci = self.nProcessedLoci.wrapping_add(1);
        // The threads can still find a failure at this locus. `LocusThreads` holds what is printed
        // here until they have counted it.
        progress
            .ok_or_else(|| error("java.lang.ArithmeticException", "/ by zero"))?
            .recordPosition(contig.name.as_deref(), position);
        if self.MAX_LOCI != 0 && self.nProcessedLoci >= self.MAX_LOCI {
            log(CLASS).warn(["Early stopping due to having processed MAX_LOCI loci."]);
            return Ok(false);
        }
        Ok(true)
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
 if self.INTERVAL_ITERATOR {error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.variant.vcf.VCFFileReader.close()" because "this.vcfFileReader" is null"#)}
 else {error("htsjdk.tribble.TribbleException",e.to_string())}
})?;
        if self.INTERVAL_ITERATOR && !reader.isQueryable()? {
            return Err(picard_error("Cannot query VCF File!  VCF Files must be queryable!  Please index input VCF and re-run.").into());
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
        let mut it=reader.ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.variant.vcf.VCFFileReader.query(htsjdk.samtools.util.Locatable)" because "vcfFileReader" is null"#))?.queryLocus(l)?;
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
                return Err(
                    illegal_argument(format!("Input file {path} doesn't seem to exist. ")).into(),
                );
            }
            let log = log(CLASS);
            log.info(["Reading IntervalList ", path.as_str(), "."]);
            let temp = IntervalList::fromFile(path)?;
            dict.assertSameDictionary(temp.getHeader().getSequenceDictionary())
                .map_err(|m| error("java.lang.AssertionError", m))?;
            region = Some(if let Some(left) = region {
                log.info(["Intersecting interval_list: ", path.as_str(), "."]);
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
        let log = log(CLASS);
        log.info([format!("Using {} aggregators.", self.aggregatorList.len())]);
        for a in &mut self.aggregatorList {
            IOUtil::assertFileIsWritable(format!(
                "{}{}{}",
                self.OUTPUT,
                a.getSuffix()?,
                self.FILE_EXTENSION
            ))
            .map_err(|e| error(e.className(), e.getMessage()))?;
        }
        log.info(["Starting iteration over loci"]);
        let mut it = SamLocusAndReferenceIterator::new(walker, loci)?;
        it.hasNext()?;
        Ok(it)
    }
    fn processData(&mut self, mut progress: Option<&mut ProgressLogger>) -> NativeResult<i32> {
        let log = log(CLASS);
        let mut factory = SamReaderFactory::makeDefault();
        let reference = self
            .REFERENCE_SEQUENCE
            .clone()
            .ok_or_else(|| illegal_argument("A reference sequence is required."))?;
        let reference = IOUtil::absolutePath(reference)?;
        factory.referenceSequence(&reference)?;
        let mut sam = factory.openPath(local_path(&self.INPUT)?)?;
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference)?;
        let mut reader = self.initializeVcfDataSource()?;
        let policy = factory.validationStringency();
        let mut threads = LocusThreads::start(&self.ERROR_METRICS, &self.aggregatorList, policy);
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
                .ok_or_else(|| picard_error("Missing header"))?;
            if header.getSortOrder() != SortOrder::coordinate {
                return Err(picard_error("Input BAM must be sorted by coordinate").into());
            }
            let dict=walker.getSequenceDictionary()?.ok_or_else(||error("java.lang.NullPointerException",r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.assertSameDictionary(htsjdk.samtools.SAMSequenceDictionary)" because "this.sequenceDictionary" is null"#))?.clone();
            dict.assertSameDictionary(header.getSequenceDictionary())
                .map_err(|m| error("java.lang.AssertionError", m))?;
            let intervals = self.getIntervals(&dict)?;
            let use_index = sam.hasIndex();
            log.info(["Getting SamLocusIterator"]);
            let mut loci = SamLocusIterator::withOptions(&mut sam, intervals.as_ref(), use_index)?;
            let mut it = self.createSamLocusAndReferenceIterator(&mut loci, &mut walker)?;
            log.info(["Really starting iteration now."]);
            let mut contig = Contig::default();
            while let Some(info) = it.nextLocus()? {
                if self.random.nextDouble() > self.PROBABILITY {
                    continue;
                }
                self.nTotalLoci = self.nTotalLoci.wrapping_add(1);
                if Self::checkLocusForVariantOverlap(&mut source, info.getLocus(), &dict)? {
                    log.debugLazy(|| {
                        let locus = info.getLocus();
                        if let Source::Streaming(cursor) = &mut source
                            && let Some(Ok(v)) = cursor.peek()
                        {
                            format!(
                                "Locus overlaps a known variant from VCF: {locus} -> {}",
                                v.toStringWithoutGenotypes()
                            )
                        } else {
                            format!("Locus overlaps a known variant: {locus}")
                        }
                    });
                    log.debug(["Skipping overlapping locus."]);
                    self.nSkippedLoci = self.nSkippedLoci.wrapping_add(1);
                    continue;
                }
                if !self.countLocus(info, &mut contig, &mut threads, progress.as_deref_mut())? {
                    break;
                }
            }
            Ok(0)
        })();
        let reference_close = walker.close();
        let sam_close = sam.close();
        let vcf_close = Self::closeVcfDataSource(&mut reader);
        let result = match threads {
            Some(threads) => threads.complete(&mut self.aggregatorList, result),
            None => result,
        };
        vcf_close?;
        let code = result?;
        reference_close?;
        sam_close?;
        Ok(code)
    }
    pub fn writeMetricsFileForAggregator(&mut self, index: usize) -> NativeResult<()> {
        let agg = &self.aggregatorList[index];
        let mut out = MetricsFile::<i32>::new();
        for h in self.headers.getHeaders() {
            out.addHeader(h.clone())
        }
        ErrorMetric::setPriorError(
            QualityUtil::getErrorProbabilityFromPhredScore(self.PRIOR_Q)
                .map_err(|e| error("java.lang.ArrayIndexOutOfBoundsException", e))?,
        );
        let suffix = agg.getSuffix()?;
        for m in agg.getMetrics() {
            if let Some(row) = metric_row(m, suffix.starts_with("error")) {
                out.addMetric(row)
            }
        }
        out.writeFile(format!("{}.{suffix}{}", self.OUTPUT, self.FILE_EXTENSION))
            .map_err(|e| {
                exceptions::metrics_file(
                    format!("{}.{suffix}{}", self.OUTPUT, self.FILE_EXTENSION),
                    e,
                )
            })?;
        Ok(())
    }
    /// The steps of `doWork` for which Java catches an `IOException`.
    fn read_loci(&mut self, progress: Option<&mut ProgressLogger>) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(local_path(&self.INPUT)?)
            .map_err(|e| error(e.className(), e.getMessage()))?;
        if let Some(v) = &self.VCF {
            IOUtil::assertFileIsReadable(local_path(v)?)
                .map_err(|e| error(e.className(), e.getMessage()))?
        }
        IOUtil::assertFileIsReadableNullable(self.REFERENCE_SEQUENCE.as_deref().map(Path::new))
            .map_err(|e| error(e.className(), e.getMessage()))?;
        for i in &self.INTERVALS {
            IOUtil::assertFileIsReadable(i).map_err(|e| error(e.className(), e.getMessage()))?
        }
        self.processData(progress)
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        self.initializeAggregationState()?;
        let log = log(CLASS);
        let interval = self.PROGRESS_STEP_INTERVAL;
        // In Java the first record divides by an interval of 0.
        let mut progress =
            ProgressLogger::withNames(log.clone(), interval, "Processed", "records").ok();
        let rc = match self.read_loci(progress.as_mut()) {
            Err(e) if exceptions::is_instance(e.as_ref(), "java.io.IOException") => {
                let message = uncaught::message(e.as_ref());
                log.errorWithThrowable(
                    &uncaught::describe(e.as_ref()),
                    ["A problem occurred:", &message],
                );
                1
            }
            rc => rc?,
        };
        if rc == 0 {
            log.info(["Iteration complete, generating metric files"]);
            for i in 0..self.aggregatorList.len() {
                self.writeMetricsFileForAggregator(i)?
            }
            log.info([format!(
                "Examined {} loci, Processed {} loci, Skipped {} loci.\nComputation took {} seconds.",
                self.nTotalLoci,
                self.nProcessedLoci,
                self.nSkippedLoci,
                progress.map_or(0, |progress| progress.getElapsedSeconds())
            )]);
        }
        Ok(rc)
    }
}
/// The sequence of the last locus. Its name is needed after the locus has gone to a thread.
#[derive(Default)]
struct Contig {
    index: Option<i32>,
    name: Option<String>,
}
impl Contig {
    fn follow(&mut self, locus: &LocusInfo) {
        let index = Some(locus.getSequenceIndex());
        if self.index != index {
            self.index = index;
            self.name = locus.getSequenceName().map(str::to_owned);
        }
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        helpers::{hts_records::AlignmentIo, uncaught::describe},
        picard::{
            analysis::single_pass_sam_program::tests::Lines,
            sam::sam_error_metric::overlapping_reads_error_calculator::ReadNameSets,
        },
    };
    use ruhtsjdk::htsjdk::samtools::{
        SAMFileHeader, SAMReadGroupRecord, SAMRecord, SAMSequenceRecord, SAMTagValue,
        SamInputResource, ValidationStringency,
        util::{BlockCompressedInputStream, BlockCompressedOutputStream},
    };
    use std::{
        io::{Read, Write},
        sync::Arc,
    };

    /// Random pairs, and between the contigs `b` and `c` pairs with a mate on each, where the last
    /// position of the one is the first of the other.
    fn reads(random: &mut Random) -> (Arc<SAMFileHeader>, Vec<SAMRecord>) {
        let mut below = |n| random.nextIntBounded(n).unwrap();
        let mut header = SAMFileHeader::new();
        for name in ["a", "b", "c"] {
            header
                .addSequence(SAMSequenceRecord::new(name, 500).unwrap())
                .unwrap();
        }
        for id in ["one", "two"] {
            let mut group = SAMReadGroupRecord::new(id);
            group.setSample(Some("s"));
            header.addReadGroup(group).unwrap();
        }
        header.setSortOrder(SortOrder::coordinate);
        let header = Arc::new(header);
        let cigars = [
            "40M", "40M", "10M2I28M", "15M3D25M", "2I38M", "38M2I", "5S35M", "20M1D20M",
        ];
        let mut reads = Vec::new();
        for pair in 0..120 {
            let ends = match pair {
                0..90 => {
                    let contig = pair % 2 * 2;
                    let first = below(130) + 240 * (contig / 2);
                    [(contig, first + 1), (contig, first + 1 + below(20))]
                }
                90..110 => [(1, 201), (2, 240)],
                _ => [(1, 201), (1, 201)],
            };
            let name = format!("m:1:f:{}:{}:{pair}:7", pair % 3 + 1, pair % 5);
            for (k, (contig, start)) in ends.into_iter().enumerate() {
                let mut read = SAMRecord::new(header.clone());
                read.setReadName(name.as_str());
                read.setReferenceIndex(contig).unwrap();
                read.setAlignmentStart(start);
                read.setReadPairedFlag(true);
                read.setFirstOfPairFlag(k == 0);
                read.setSecondOfPairFlag(k == 1);
                read.setReadNegativeStrandFlag(k == 1);
                read.setMateNegativeStrandFlag(k == 0);
                read.setProperPairFlag(contig == ends[1 - k].0);
                read.setMateReferenceIndex(ends[1 - k].0).unwrap();
                read.setMateAlignmentStart(ends[1 - k].1);
                read.setInferredInsertSize(ends[1 - k].1 - start);
                read.setMappingQuality(below(40) + 15);
                let cigar = if pair < 90 { below(8) } else { 0 };
                read.setCigarString(cigars[cigar as usize]);
                let base = |_| b"ACGTACGTACGTN"[below(13) as usize];
                read.setReadBases((0..40).map(base).collect::<Vec<_>>());
                let quality = |_| below(25) as u8 + 15;
                read.setBaseQualities((0..40).map(quality).collect::<Vec<_>>());
                read.setAttribute("NM", SAMTagValue::Integer(below(4)))
                    .unwrap();
                let group = ["one", "two"][pair as usize % 2];
                read.setAttribute("RG", SAMTagValue::String(group.into()))
                    .unwrap();
                let mark = format!("mark{}!", reads.len());
                read.setAttribute("XZ", SAMTagValue::String(mark)).unwrap();
                reads.push(read);
            }
        }
        (header, reads)
    }

    /// An unpaired read.
    fn single(header: &Arc<SAMFileHeader>, contig: i32, start: i32) -> SAMRecord {
        let mut single = SAMRecord::new(header.clone());
        single.setReadName("m:1:f:1:1:200:7");
        single.setReferenceIndex(contig).unwrap();
        single.setAlignmentStart(start);
        single.setMappingQuality(50);
        single.setCigarString("40M");
        single.setReadBases(vec![b'A'; 40]);
        single.setBaseQualities(vec![30; 40]);
        single
    }

    /// The BAM file of the records. HTSJDK cannot decode the tags of those in `damaged`.
    fn bam(name: &str, reads: &(Arc<SAMFileHeader>, Vec<SAMRecord>), damaged: &[usize]) -> Vec<u8> {
        let path = format!("rupicard-errors-{name}-{}.bam", std::process::id());
        let path = std::env::temp_dir().join(path);
        let mut writer = AlignmentIo::default()
            .writer(reads.0.clone(), false, path.to_str().unwrap())
            .unwrap();
        for read in &reads.1 {
            writer.addAlignment(read.clone()).unwrap();
        }
        writer.close().unwrap();
        let blocks = std::fs::read(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        let mut bytes = Vec::new();
        BlockCompressedInputStream::new(blocks.as_slice())
            .read_to_end(&mut bytes)
            .unwrap();
        for i in damaged {
            let mark = format!("XZZmark{i}!");
            let at = bytes.windows(mark.len()).position(|w| w == mark.as_bytes());
            bytes[at.unwrap() + 2] = b'?';
        }
        let mut blocks = Vec::new();
        let mut output = BlockCompressedOutputStream::new(&mut blocks, None).unwrap();
        output.write_all(&bytes).unwrap();
        output.close().unwrap();
        drop(output);
        blocks
    }

    /// The error or the text of all metrics files. The calling thread logs `mark` before each locus.
    fn outcome(
        bam: &[u8],
        policy: ValidationStringency,
        directives: &[String],
        threads: bool,
        mark: Option<&str>,
    ) -> Result<Vec<String>, String> {
        let job = CollectSamErrorMetrics {
            ERROR_METRICS: directives.to_vec(),
            ..CollectSamErrorMetrics::default()
        };
        outcome_of(job, bam, policy, threads, mark)
    }

    fn outcome_of(
        mut job: CollectSamErrorMetrics,
        bam: &[u8],
        policy: ValidationStringency,
        threads: bool,
        mark: Option<&str>,
    ) -> Result<Vec<String>, String> {
        ReadNameSets::default().install();
        job.initializeAggregationState().unwrap();
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(policy);
        let mut reader = factory
            .openResource(SamInputResource::ofInputStream(bam))
            .unwrap();
        let mut loci = SamLocusIterator::withOptions(&mut reader, None, false).unwrap();
        loci.setIncludeIndels(true).unwrap();
        loci.setEmitUncoveredLoci(false).unwrap();
        let mut threads =
            threads.then(|| LocusThreads::new(&job.ERROR_METRICS, &job.aggregatorList, policy));
        let log = log(CLASS);
        let interval = job.PROGRESS_STEP_INTERVAL;
        let mut progress =
            ProgressLogger::withNames(log.clone(), interval, "Processed", "records").ok();
        let mut contig = Contig::default();
        let result = (|| -> NativeResult<()> {
            while let Some(locus) = loci.nextLocus()? {
                if let Some(mark) = mark {
                    log.warn([format!("{mark}{}", locus.getPosition())]);
                }
                let base = b"ACGT"[locus.getPosition() as usize * 7 / 3 % 4];
                let info = SAMLocusAndReference::new(locus, base);
                if !job.countLocus(info, &mut contig, &mut threads, progress.as_mut())? {
                    break;
                }
            }
            Ok(())
        })();
        let result = match threads {
            Some(threads) => threads.complete(&mut job.aggregatorList, result),
            None => result,
        };
        result.map_err(|e| describe(&*e))?;
        let text = |list: &Aggregation| {
            let mut file = MetricsFile::<i32>::new();
            for m in list.getMetrics() {
                file.addMetric(metric_row(m, false).unwrap());
            }
            let mut bytes = Vec::new();
            file.write(&mut bytes).unwrap();
            String::from_utf8(bytes).unwrap()
        };
        Ok(job.aggregatorList.iter().map(text).collect())
    }

    fn directives() -> Vec<String> {
        let mut all = vec!["OVERLAPPING_ERROR:READ_ORDINALITY:CYCLE".to_owned()];
        for kind in ["ERROR", "OVERLAPPING_ERROR", "INDEL_ERROR"] {
            let of = |s: Stratifier| format!("{kind}:{}", s.name());
            all.extend(Stratifier::values().map(of));
        }
        all
    }

    #[test]
    fn threads_count_like_one_thread() {
        let mut random = Random::new(7);
        let all = directives();
        // The only one asks for the reads at a locus late, or never.
        let few = [
            vec!["OVERLAPPING_ERROR:INDEL_LENGTH".to_owned()],
            vec!["OVERLAPPING_ERROR:READ_ORDINALITY".to_owned()],
            vec!["OVERLAPPING_ERROR:CONSENSUS".to_owned(), "ERROR".to_owned()],
            vec!["ERROR:FLOWCELL_TILE".to_owned()],
        ];
        for round in 0..3 {
            let mut reads = reads(&mut random);
            let paired = bam("equal", &reads, &[]);
            // Unpaired reads are alone at the last positions of `b` and the first ones of `c`. Some
            // stratifiers fail for them.
            reads.1.push(single(&reads.0, 1, 225));
            reads.1.push(single(&reads.0, 2, 235));
            let mixed = bam("mixed", &reads, &[]);
            for policy in [ValidationStringency::STRICT, ValidationStringency::SILENT] {
                let short = few.iter().map(|list| (&mixed, list));
                for (input, list) in [(&paired, &all)].into_iter().chain(short) {
                    let run = |threads| outcome(input, policy, list, threads, None);
                    let expected = run(false).unwrap();
                    assert!(
                        run(true).unwrap() == expected,
                        "{round} {policy:?} {list:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn threads_fail_in_a_later_batch() {
        let lines = Lines::new();
        let (header, _) = reads(&mut Random::new(9));
        // Two batches of 64 bases, with a missing read group at locus 76. A message before
        // this locus belongs to the failing batch and must survive along with the earlier ones.
        let mut records = Vec::new();
        for start in [1, 41, 76] {
            let mut read = single(&header, 0, start);
            if start != 76 {
                read.setAttribute("RG", SAMTagValue::String("one".into()))
                    .unwrap();
            }
            records.push(read);
        }
        let input = bam("late", &(header, records), &[]);
        let run = |threads| {
            let mark = format!("late-{threads}-");
            let result = outcome(
                &input,
                ValidationStringency::STRICT,
                &["ERROR:READ_GROUP".into()],
                threads,
                Some(&mark),
            );
            let places: Vec<_> = lines
                .with(&mark)
                .iter()
                .map(|line| line.split_once(&mark).unwrap().1.to_owned())
                .collect();
            (result.unwrap_err(), places)
        };
        let serial = run(false);
        assert!(serial.0.contains("getReadGroupId"));
        assert_eq!(
            serial.1,
            (1..=76).map(|i| i.to_string()).collect::<Vec<_>>()
        );
        assert_eq!(run(true), serial);
    }

    /// The marks, the progress and the end at MAX_LOCI, in order and without times.
    #[test]
    fn threads_print_like_one_thread() {
        let lines = Lines::new();
        let (header, _) = reads(&mut Random::new(9));
        // One base at each locus. A batch has 64. The read group is missing from `fails` on.
        let input = |fails: i32| {
            let starts = [1, 41, 64, 65, 105, 129, 169, 209];
            let read = |ends: &[i32]| {
                let (start, length) = (ends[0], ends[1] - ends[0]);
                let mut read = single(&header, 0, start);
                read.setCigarString(
                    match length {
                        40 => "40M".to_owned(),
                        _ => format!("{length}M{}S", 40 - length),
                    }
                    .as_str(),
                );
                if start < fails {
                    read.setAttribute("RG", SAMTagValue::String("one".into()))
                        .unwrap();
                }
                read
            };
            let reads = starts.windows(2).map(read).collect();
            bam(&format!("print-{fails}"), &(header.clone(), reads), &[])
        };
        let text = |line: String| {
            let text = line.split(CLASS).nth(1).unwrap().trim().to_owned();
            match text.split_once("Elapsed") {
                Some((count, rest)) => {
                    let place = rest.split("Last").nth(1).unwrap();
                    format!("{count}{place}")
                }
                None => text,
            }
        };
        let (mut failed, mut stopped, mut reported) = (0, 0, 0);
        for fails in [1, 64, 65, 129, 1000] {
            let input = input(fails);
            for max in [0, 1, 2, 63, 64, 65, 66, 127, 128, 129, 1000] {
                for interval in [0, 1, 32, 63, 64, 65] {
                    let run = |threads: bool| {
                        let before = lines.with(CLASS).len();
                        let job = CollectSamErrorMetrics {
                            ERROR_METRICS: vec!["ERROR:READ_GROUP".into()],
                            MAX_LOCI: max,
                            PROGRESS_STEP_INTERVAL: interval,
                            ..CollectSamErrorMetrics::default()
                        };
                        let policy = ValidationStringency::STRICT;
                        let result = outcome_of(job, &input, policy, threads, Some("at "));
                        let printed = lines.with(CLASS).split_off(before);
                        (result, printed.into_iter().map(text).collect::<Vec<_>>())
                    };
                    let expected = run(false);
                    failed += usize::from(expected.0.is_err());
                    let count = |text| expected.1.iter().filter(|line| line.contains(text)).count();
                    stopped += count("Early stopping");
                    reported += count("Processed");
                    // Java prints what comes before the failure, and nothing behind it.
                    let last = i64::from(fails)
                        .min(if max == 0 { 1000 } else { max })
                        .min(208);
                    let last = if interval == 0 { 1 } else { last };
                    assert_eq!(count("at "), last as usize, "{fails} {max} {interval}");
                    assert_eq!(run(true), expected, "{fails} {max} {interval}");
                }
            }
        }
        assert!(failed > 100 && stopped > 100 && reported > 1000);
    }

    /// HTSJDK reports tags that cannot be decoded once, to whoever asks first.
    #[test]
    fn threads_fail_like_one_thread() {
        let mut random = Random::new(8);
        let lines = Lines::new();
        let reads = reads(&mut random);
        // The threads take long until they ask for a tag. The calling thread asks for those of a read
        // with a deletion.
        let mut slow = directives();
        slow.retain(|d| d != "ERROR:MISMATCHES_IN_READ" && !d.ends_with("READ_GROUP"));
        slow.truncate(24);
        slow.push("ERROR:MISMATCHES_IN_READ".to_owned());
        let lists = [
            slow,
            ["ERROR", "ERROR:PAIR_PROPERNESS", "OVERLAPPING_ERROR"]
                .map(str::to_owned)
                .to_vec(),
            vec!["ERROR:MISMATCHES_IN_READ".to_owned()],
            vec!["OVERLAPPING_ERROR".to_owned(), "ERROR".to_owned()],
        ];
        let mut failed = 0;
        for round in 0..12 {
            let mut below = |n| random.nextIntBounded(n).unwrap();
            let deletion = |i: usize| {
                reads.1[i]
                    .tryGetCigarString()
                    .unwrap()
                    .unwrap()
                    .contains('D')
            };
            let mut damaged = Vec::new();
            let mut all = (reads.0.clone(), reads.1.clone());
            if round % 2 == 0 {
                while damaged.len() <= round % 3 {
                    let i = below(240) as usize;
                    if round % 4 == 0 || deletion(i) {
                        damaged.push(i);
                    }
                }
            } else {
                // A stratifier fails for the first read, and the calling thread for the second one.
                let start = below(120) + 1;
                all.1.push(single(&all.0, 0, start));
                let mut plain = reads.1[0].clone();
                plain.setAlignmentStart(start + below(30));
                plain.setReferenceIndex(0).unwrap();
                plain.setBaseQualities(Vec::new());
                all.1.push(plain);
            }
            let input = bam("fails", &all, &damaged);
            for (k, list) in lists.iter().enumerate() {
                let run = |threads: bool| {
                    let mark = format!("locus-{round}-{k}-{threads}-");
                    let policy = ValidationStringency::SILENT;
                    let result = outcome(&input, policy, list, threads, Some(&mark));
                    let printed = lines.with(&mark);
                    let place = |line: &String| line.rsplit('-').next().unwrap().to_owned();
                    (result, printed.iter().map(place).collect::<Vec<_>>())
                };
                let expected = run(false);
                failed += usize::from(expected.0.is_err());
                assert!(run(true) == expected, "{round} {damaged:?} {k}");
            }
        }
        assert!((24..48).contains(&failed), "{failed}");
    }
}
