//! Port of picard/illumina/MarkIlluminaAdapters.java (owner: T04).
// Copyright (c) The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::custom_adapter_pair::CustomAdapterPair;
use crate::helpers::exceptions::{self, error, picard_error, record_error};
use crate::{
    helpers::{hts_records::AlignmentIo, progress::progress_logger, written_reads::WrittenReads},
    picard::{
        cmdline::command_line_program::NativeResult,
        util::{
            adapter_marker::{
                AdapterMarker, DEFAULT_ADAPTER_LENGTH, DEFAULT_NUM_ADAPTERS_TO_KEEP,
                DEFAULT_PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN, MarkerRead,
            },
            clipping_utility::{
                AdapterRef, MAX_ERROR_RATE, MAX_PE_ERROR_RATE, MIN_MATCH_BASES, MIN_MATCH_PE_BASES,
            },
            illumina_util::IlluminaAdapterId as Id,
        },
    },
};
use ruhtsjdk::htsjdk::samtools::{
    ReservedTagConstants, SAMRecord, SamReader, SortOrder,
    metrics::MetricsFile,
    util::{Histogram, IOUtil},
};
use std::{
    cell::RefCell,
    rc::Rc,
    sync::{Arc, Mutex},
};

fn hold(record: SAMRecord) -> MarkerRead {
    Arc::new(Mutex::new(RefCell::new(record)))
}
fn clipped_bases(record: &SAMRecord) -> NativeResult<Option<i32>> {
    let clip = record.getIntegerAttribute(ReservedTagConstants::XT)?;
    Ok(clip.map(|clip| record.getReadLength().wrapping_sub(clip).wrapping_add(1)))
}

pub struct MarkIlluminaAdapters {
    pub INPUT: String,
    pub OUTPUT: Option<String>,
    pub METRICS: String,
    pub MIN_MATCH_BASES_SE: i32,
    pub MIN_MATCH_BASES_PE: i32,
    pub MAX_ERROR_RATE_SE: f64,
    pub MAX_ERROR_RATE_PE: f64,
    pub PAIRED_RUN: Option<bool>,
    pub ADAPTERS: Vec<Id>,
    pub FIVE_PRIME_ADAPTER: Option<String>,
    pub THREE_PRIME_ADAPTER: Option<String>,
    pub ADAPTER_TRUNCATION_LENGTH: i32,
    pub PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN: i32,
    pub NUM_ADAPTERS_TO_KEEP: i32,
    pub io: AlignmentIo,
    pub headers: MetricsFile<i32>,
}
impl Default for MarkIlluminaAdapters {
    fn default() -> Self {
        Self {
            INPUT: String::new(),
            OUTPUT: None,
            METRICS: String::new(),
            MIN_MATCH_BASES_SE: MIN_MATCH_BASES,
            MIN_MATCH_BASES_PE: MIN_MATCH_PE_BASES,
            MAX_ERROR_RATE_SE: MAX_ERROR_RATE,
            MAX_ERROR_RATE_PE: MAX_PE_ERROR_RATE,
            PAIRED_RUN: None,
            ADAPTERS: Self::DEFAULTS.to_vec(),
            FIVE_PRIME_ADAPTER: None,
            THREE_PRIME_ADAPTER: None,
            ADAPTER_TRUNCATION_LENGTH: DEFAULT_ADAPTER_LENGTH,
            PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN:
                DEFAULT_PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN,
            NUM_ADAPTERS_TO_KEEP: DEFAULT_NUM_ADAPTERS_TO_KEEP,
            io: AlignmentIo::default(),
            headers: MetricsFile::new(),
        }
    }
}

impl MarkIlluminaAdapters {
    pub const DEFAULTS: [Id; 3] = [Id::INDEXED, Id::DUAL_INDEXED, Id::PAIRED_END];
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        self.hasEitherAdapter().then(||vec!["THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER must either both be null or both be set.".into()])
    }
    fn hasEitherAdapter(&self) -> bool {
        self.FIVE_PRIME_ADAPTER.is_some() != self.THREE_PRIME_ADAPTER.is_some()
    }
    // Equivalence: EQP-HELD-MARKS
    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(&self.INPUT)
            .map_err(|e| error(e.className(), e.getMessage()))?;
        IOUtil::assertFileIsWritable(&self.METRICS)
            .map_err(|e| error(e.className(), e.getMessage()))?;
        let mut input = self.io.reader(&self.INPUT)?;
        let header = input.getSharedFileHeader().ok_or("Missing SAM header")?;
        let order = header.getSortOrder();
        let mut output = if let Some(path) = &self.OUTPUT {
            IOUtil::assertFileIsWritable(path).map_err(|e| error(e.className(), e.getMessage()))?;
            self.io.refuse_input([&self.INPUT], path)?;
            Some(self.io.writer(header, true, path)?)
        } else {
            None
        };
        let mut histo = Histogram::<i32>::withLabels("clipped_bases", "read_count");
        let mut adapters = self
            .ADAPTERS
            .iter()
            .map(|&id| Some(AdapterRef::Illumina(id)))
            .collect::<Vec<_>>();
        if self.hasBothAdapters() {
            let extra = CustomAdapterPair::new(
                self.FIVE_PRIME_ADAPTER.as_deref().map(Into::into),
                self.THREE_PRIME_ADAPTER.as_deref().map(Into::into),
            )?;
            adapters.push(Some(AdapterRef::Other(Rc::new(RefCell::new(extra)))));
        }
        let mut progress = progress_logger("MarkIlluminaAdapters", 1_000_000, "Read", "records");
        let mut iter = input.iterator()?;
        let marker = AdapterMarker::with_length(self.ADAPTER_TRUNCATION_LENGTH, Some(&adapters))?;
        marker
            .setMaxPairErrorRate(self.MAX_ERROR_RATE_PE)
            .setMinPairMatchBases(self.MIN_MATCH_BASES_PE)
            .setMaxSingleEndErrorRate(self.MAX_ERROR_RATE_SE)
            .setMinSingleEndMatchBases(self.MIN_MATCH_BASES_SE)
            .setNumAdaptersToKeep(self.NUM_ADAPTERS_TO_KEEP)?
            .setThresholdForSelectingAdaptersToKeep(
                self.PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN,
            );
        let mut written = WrittenReads::default();
        while let Some(record) = iter.next() {
            let mut rec = record?;
            let paired = rec.getReadPairedFlag();
            let other = if paired {
                iter.next().transpose()?
            } else {
                None
            };
            rec.setAttribute(ReservedTagConstants::XT, None)?;
            let (first, second) = if paired {
                if order != SortOrder::queryname {
                    return Err(picard_error("Input file must be sorted by queryname").into());
                }
                let name = rec
                    .tryGetReadName()
                    .map_err(record_error)?
                    .unwrap_or("null");
                let mut mate = other.ok_or_else(|| {
                    picard_error(format!("Missing mate pair for paired read: {name}"))
                })?;
                mate.setAttribute(ReservedTagConstants::XT, None)?;
                let other_name = mate
                    .tryGetReadName()
                    .map_err(record_error)?
                    .unwrap_or("null");
                if name != other_name {
                    return Err(picard_error(format!("Adjacent reads expected to be mate-pairs have different names: {name}, {other_name}")).into());
                }
                let reversed = if rec.getFirstOfPairFlag().map_err(record_error)?
                    && mate.getSecondOfPairFlag().map_err(record_error)?
                {
                    false
                } else if rec.getSecondOfPairFlag().map_err(record_error)?
                    && mate.getFirstOfPairFlag().map_err(record_error)?
                {
                    true
                } else {
                    return Err(picard_error(format!("Two reads with same name but not correctly marked as 1st/2nd of pair: {name}")).into());
                };
                let a = hold(rec);
                let b = hold(mate);
                if reversed {
                    marker.adapterTrimIlluminaPairedReads(Some(&b), Some(&a))?;
                } else {
                    marker.adapterTrimIlluminaPairedReads(Some(&a), Some(&b))?;
                }
                (a, Some(b))
            } else {
                let read = hold(rec);
                marker.adapterTrimIlluminaSingleRead(Some(&read))?;
                (read, None)
            };
            // Keep the writer in input order, even when the first mate occurred second.
            for read in std::iter::once(first).chain(second) {
                let bin = {
                    let read = read.lock().unwrap_or_else(|e| e.into_inner());
                    progress.record(&read.borrow())?;
                    clipped_bases(&read.borrow())?
                };
                if let Some(out) = &mut output {
                    written.write(read, &mut **out)?;
                }
                if let Some(clipped) = bin {
                    histo.increment(clipped);
                }
            }
        }
        written.update();
        if let Some(out) = &mut output {
            out.close()?;
        }
        self.headers.setHistogram(histo);
        self.headers
            .writeFile(&self.METRICS)
            .map_err(|e| exceptions::metrics_file(&self.METRICS, e))?;
        drop(iter);
        let _ = input.close();
        Ok(0)
    }
    fn hasBothAdapters(&self) -> bool {
        self.FIVE_PRIME_ADAPTER.is_some() && self.THREE_PRIME_ADAPTER.is_some()
    }
}
