//! UMI prevalence among duplicate sets, in Picard's filtering order.
use crate::helpers::exceptions;
use crate::{
    helpers::{
        arguments::Late, hts_records::AlignmentIo, lifecycle, progress::progress_logger_from_option,
    },
    picard::{
        cmdline::command_line_program::NativeResult,
        filter::{
            counting_filter::CountingFilter, counting_filter_wrapper::CountingFilterWrapper,
            counting_map_q_filter::CountingMapQFilter,
            counting_paired_filter::CountingPairedFilter,
        },
    },
};
use ruhtsjdk::htsjdk::samtools::{
    DuplicateSetIterator, SAMRecord, SAMUtils, SamReader, SamReaderError,
    metrics::MetricsFile,
    util::{CloseableIterator, Histogram, IOUtil},
};
use std::{borrow::Cow, cell::Cell, collections::HashSet, iter::Peekable};

const CLASS: &str = "CollectUmiPrevalenceMetrics";

pub struct BarcodeQualityFilter<'a> {
    pub tag: Late<&'a str>,
    minimum: Option<i32>,
}
#[allow(non_snake_case)]
impl<'a> BarcodeQualityFilter<'a> {
    pub fn new(tag: Late<&'a str>, minimum: Option<i32>) -> Self {
        Self { tag, minimum }
    }
    pub fn filterOut(&self, r: &SAMRecord) -> NativeResult<bool> {
        let tag = self.tag.clone()?;
        if !r.hasAttribute(tag)? {
            return Ok(false);
        }
        let quality = r.getStringAttribute(tag)?.ok_or_else(|| {
            exceptions::error("java.lang.NullPointerException", "null barcode quality")
        })?;
        let quality = match quality.contains(' ') {
            true => Cow::Owned(quality.replace(' ', "")),
            false => Cow::Borrowed(quality),
        };
        let scores = SAMUtils::fastqToPhred(&*quality)?.ok_or_else(|| {
            exceptions::error("java.lang.NullPointerException", "null barcode qualities")
        })?;
        if scores.is_empty() {
            return Ok(true);
        }
        let minimum = self.minimum.ok_or_else(|| {
            exceptions::null(
                r#"Cannot invoke "java.lang.Integer.intValue()" because "this.minValue" is null"#,
            )
        })?;
        // The reference returns !badQuality. A present tag with no low scores is rejected.
        Ok(!scores.iter().any(|&q| i32::from(q) < minimum))
    }
    pub fn filterOutPair(&self, a: &SAMRecord, b: &SAMRecord) -> NativeResult<bool> {
        Ok(self.filterOut(a)? && self.filterOut(b)?)
    }
}
pub struct UMITagPresentFilter<'a> {
    pub tag: Late<&'a str>,
}
#[allow(non_snake_case)]
impl UMITagPresentFilter<'_> {
    pub fn filterOut(&self, r: &SAMRecord) -> NativeResult<bool> {
        Ok(!r.hasAttribute(self.tag.clone()?)?)
    }
    pub fn filterOutPair(&self, a: &SAMRecord, b: &SAMRecord) -> NativeResult<bool> {
        Ok(self.filterOut(a)? && self.filterOut(b)?)
    }
}
/// `FilteringSamIterator`. It is one read ahead, so it reports a failure in place of the read before.
struct Filtered<I: Iterator>(Peekable<I>);
impl<T, E, I: Iterator<Item = Result<T, E>>> Filtered<I> {
    fn new(reads: I) -> Result<Self, E> {
        let mut reads = Self(reads.peekable());
        reads.failure().map_or(Ok(reads), Err)
    }
    fn failure(&mut self) -> Option<E> {
        self.0.next_if(Result::is_err).and_then(Result::err)
    }
}
impl<T, E, I: Iterator<Item = Result<T, E>>> Iterator for Filtered<I> {
    type Item = I::Item;
    fn next(&mut self) -> Option<Self::Item> {
        let read = self.0.next()?;
        Some(self.failure().map_or(read, Err))
    }
}
impl<T, E, I: Iterator<Item = Result<T, E>>> CloseableIterator for Filtered<I> {
    fn hasNext(&mut self) -> bool {
        self.0.peek().is_some()
    }
    fn close(&mut self) {}
}

pub struct CollectUmiPrevalenceMetrics<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub minimum_mq: Late<i32>,
    pub barcode_tag: Late<&'a str>,
    pub barcode_bq: Late<&'a str>,
    pub minimum_barcode_bq: Option<i32>,
    pub filter_unpaired: bool,
    pub progress_interval: i32,
    pub io: AlignmentIo,
    pub file: MetricsFile<i32>,
}
#[allow(non_snake_case)]
impl CollectUmiPrevalenceMetrics<'_> {
    // Equivalence: EQP-SORT-USERS
    pub fn doWork(&mut self) -> NativeResult<()> {
        if let Some(limit) = self.io.max_records {
            ruhtsjdk::htsjdk::samtools::SAMFileWriterImpl::setDefaultMaxRecordsInRam(limit);
        }
        IOUtil::assertFileIsReadable(self.input)?;
        let mut hist = Histogram::withLabels("numUmis", "duplicateSets");
        let tag = UMITagPresentFilter {
            tag: self.barcode_tag.clone(),
        };
        let qual = BarcodeQualityFilter::new(self.barcode_bq.clone(), self.minimum_barcode_bq);
        let mut aligned = CountingFilterWrapper::new(|r| Ok(r.getReadUnmappedFlag()));
        let mut mapq = CountingMapQFilter::new(self.minimum_mq.clone()?);
        let mut secondary = CountingFilterWrapper::new(|r| Ok(r.isSecondaryOrSupplementary()));
        let mut present = CountingFilterWrapper::new(|r| tag.filterOut(r));
        let mut quality = CountingFilterWrapper::new(|r| qual.filterOut(r));
        let mut paired = CountingPairedFilter::default();
        let log = lifecycle::log(CLASS);
        let mut progress = progress_logger_from_option(
            CLASS,
            self.progress_interval,
            "examined",
            "duplicate sets",
        );
        // `PicardHtsPath.toPath` is absolute, and errors in the records name the file.
        let mut reader = self.io.reader(IOUtil::absolutePath(self.input)?)?;
        IOUtil::assertFileIsWritable(self.output)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut reject = |r: &SAMRecord| -> NativeResult<bool> {
            Ok(aligned.filterOut(r)?
                || mapq.filterOut(r)?
                || secondary.filterOut(r)?
                || present.filterOut(r)?
                || quality.filterOut(r)?
                || (self.filter_unpaired && paired.filterOut(r)?))
        };
        // The error of a filter as it was thrown. An iterator of reads has no place for it.
        let failure = Cell::new(None);
        let mut reads = reader.iterator()?;
        // `PeekableIterator`, from which the filter gets its reads, is one read ahead too.
        let mut ahead = reads.next().transpose()?;
        let accepted = std::iter::from_fn(|| {
            loop {
                let r = ahead.take()?;
                match reads.next().transpose() {
                    Ok(next) => ahead = next,
                    Err(e) => return Some(Err(e)),
                }
                match reject(&r) {
                    Ok(true) => (),
                    Ok(false) => return Some(Ok(r)),
                    Err(e) => {
                        let text = std::io::Error::other(e.to_string());
                        failure.set(Some(e));
                        return Some(Err(SamReaderError::Io(text)));
                    }
                }
            }
        });
        let accepted =
            Filtered::new(accepted).map_err(|e| failure.take().unwrap_or_else(|| e.into()))?;
        log.info(["Queried BAM, getting duplicate sets."]);
        let sets = DuplicateSetIterator::withOptions(accepted, header, false, None, Some(&log))
            .map_err(|e| failure.take().unwrap_or_else(|| e.into()))?;
        log.info(["Starting iteration on duplicate sets"]);
        for item in sets {
            let mut set = item?;
            let representative = set.getRepresentative().ok_or("empty duplicate set")?;
            progress
                .as_mut()
                .map_err(|e| e.clone())?
                .record(representative)?;
            let mut codes = HashSet::new();
            for r in set.getRecords()? {
                codes.insert(r.getStringAttribute(self.barcode_tag.clone()?)?);
            }
            hist.increment(codes.len() as i32);
        }
        drop(reads);
        drop(reader);
        log.info(["Iteration done. Emitting metrics."]);
        let sets = progress.map_or(0, |progress| progress.getCount());
        log.info([format!("Processed {sets} sets")]);
        for (count, what) in [
            (paired.getFilteredRecords(), "unpaired reads"),
            (aligned.getFilteredRecords(), "unaligned reads"),
            (mapq.getFilteredRecords(), "low mapQ reads"),
            (
                secondary.getFilteredRecords(),
                "Secondary or Supplementary reads",
            ),
            (present.getFilteredRecords(), "reads that had no UMI tag"),
            (
                quality.getFilteredRecords(),
                "reads that had poor quality UMI",
            ),
        ] {
            log.info([format!("Filtered {count} {what}")]);
        }
        self.file.addHistogram(hist);
        self.file
            .writeFile(self.output)
            .map_err(|e| exceptions::metrics_file(self.output, e))?;
        Ok(())
    }
}
