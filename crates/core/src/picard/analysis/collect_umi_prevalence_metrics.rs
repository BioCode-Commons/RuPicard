//! UMI prevalence among duplicate sets, in Picard's filtering order.
use crate::{
    helpers::hts_records::AlignmentIo,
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
use std::{collections::HashSet, iter::Peekable};

pub struct BarcodeQualityFilter<'a> {
    pub tag: &'a str,
    minimum: i32,
}
#[allow(non_snake_case)]
impl<'a> BarcodeQualityFilter<'a> {
    pub fn new(tag: &'a str, minimum: i32) -> Self {
        Self { tag, minimum }
    }
    pub fn filterOut(&self, r: &SAMRecord) -> NativeResult<bool> {
        if !r.hasAttribute(self.tag)? {
            return Ok(false);
        }
        let quality = r
            .getStringAttribute(self.tag)?
            .ok_or("NullPointerException: null barcode quality")?;
        let scores = SAMUtils::fastqToPhred(quality.replace(' ', "").as_str())?
            .ok_or("NullPointerException: null barcode qualities")?;
        // The reference returns !badQuality. A present tag with no low scores is rejected.
        Ok(!scores.iter().any(|&q| i32::from(q) < self.minimum))
    }
    pub fn filterOutPair(&self, a: &SAMRecord, b: &SAMRecord) -> NativeResult<bool> {
        Ok(self.filterOut(a)? && self.filterOut(b)?)
    }
}
pub struct UMITagPresentFilter<'a> {
    pub tag: &'a str,
}
#[allow(non_snake_case)]
impl UMITagPresentFilter<'_> {
    pub fn filterOut(&self, r: &SAMRecord) -> NativeResult<bool> {
        Ok(!r.hasAttribute(self.tag)?)
    }
    pub fn filterOutPair(&self, a: &SAMRecord, b: &SAMRecord) -> NativeResult<bool> {
        Ok(self.filterOut(a)? && self.filterOut(b)?)
    }
}
struct Filtered<I: Iterator>(Peekable<I>);
impl<I: Iterator> Iterator for Filtered<I> {
    type Item = I::Item;
    fn next(&mut self) -> Option<Self::Item> {
        self.0.next()
    }
}
impl<I: Iterator> CloseableIterator for Filtered<I> {
    fn hasNext(&mut self) -> bool {
        self.0.peek().is_some()
    }
    fn close(&mut self) {}
}

pub struct CollectUmiPrevalenceMetrics<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub minimum_mq: i32,
    pub barcode_tag: &'a str,
    pub barcode_bq: &'a str,
    pub minimum_barcode_bq: i32,
    pub filter_unpaired: bool,
    pub progress_interval: i32,
    pub io: AlignmentIo,
    pub file: MetricsFile<i32>,
}
#[allow(non_snake_case)]
impl CollectUmiPrevalenceMetrics<'_> {
    pub fn doWork(&mut self) -> NativeResult<()> {
        if let Some(limit) = self.io.max_records {
            ruhtsjdk::htsjdk::samtools::SAMFileWriterImpl::setDefaultMaxRecordsInRam(limit);
        }
        IOUtil::assertFileIsReadable(self.input)?;
        let mut hist = Histogram::withLabels("numUmis", "duplicateSets");
        let tag = UMITagPresentFilter {
            tag: self.barcode_tag,
        };
        let qual = BarcodeQualityFilter::new(self.barcode_bq, self.minimum_barcode_bq);
        let mut aligned = CountingFilterWrapper::new(|r| Ok(r.getReadUnmappedFlag()));
        let mut mapq = CountingMapQFilter::new(self.minimum_mq);
        let mut secondary = CountingFilterWrapper::new(|r| Ok(r.isSecondaryOrSupplementary()));
        let mut present = CountingFilterWrapper::new(|r| tag.filterOut(r));
        let mut quality = CountingFilterWrapper::new(|r| qual.filterOut(r));
        let mut paired = CountingPairedFilter::default();
        let mut reader = self.io.reader(self.input)?;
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
        let iter = reader.iterator()?.filter_map(|item| {
            let r = match item {
                Ok(r) => r,
                Err(e) => return Some(Err(e)),
            };
            match reject(&r) {
                Ok(true) => None,
                Ok(false) => Some(Ok(r)),
                Err(e) => Some(Err(SamReaderError::Io(std::io::Error::other(
                    e.to_string(),
                )))),
            }
        });
        let sets = DuplicateSetIterator::new(Filtered(iter.peekable()), header)?;
        for item in sets {
            let mut set = item?;
            // ProgressLogger.record performs its division only on the first accepted set.
            if self.progress_interval == 0 {
                return Err("ArithmeticException: / by zero".into());
            }
            let mut codes = HashSet::new();
            for r in set.getRecords()? {
                codes.insert(r.getStringAttribute(self.barcode_tag)?);
            }
            hist.increment(codes.len() as i32);
        }
        drop(reader);
        self.file.addHistogram(hist);
        self.file.writeFile(self.output)?;
        Ok(())
    }
}
