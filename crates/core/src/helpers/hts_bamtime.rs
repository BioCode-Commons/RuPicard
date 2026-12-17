//! Resolve BAM record ends in write order when the size of an earlier
//! compressed member is still unknown. Only the foreground touches the BAI.
//! The queue covers at most the outstanding blocks and one current record.
use ruhtsjdk::htsjdk::samtools::{
    BAMFileSpan, BAMIndexer, Chunk, SAMFileSource, SAMRecord,
    util::{BlockCompressedFilePointerUtil as Pointer, BlockCompressedStreamConstants as Bgzf},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use std::{collections::VecDeque, sync::Arc};

use super::hts_records as hts;

const BLOCK: usize = Bgzf::DEFAULT_UNCOMPRESSED_BLOCK_SIZE;

struct End {
    block: u64,
    offset: i32,
    record: SAMRecord,
}

/// Tracks only complete members submitted while indexing. A sync drains
/// the queue without flushing the partially filled raw block.
#[derive(Default)]
pub struct IndexQueue {
    records: VecDeque<End>,
    submitted: u64,
    written: u64,
    start: i64,
}

impl IndexQueue {
    /// The oldest unfinished record is the one whose write filled the
    /// next member, including a record spanning several full members.
    pub fn crossing(&self) -> Option<&SAMRecord> {
        self.records.front().map(|end| &end.record)
    }

    /// Queue an owned alignment. The initial pointer is needed only when
    /// no earlier alignment is pending. Each raw length includes the
    /// unsubmitted suffix of the previous alignment.
    pub fn push(&mut self, start: i64, raw_len: usize, record: SAMRecord) {
        if self.records.is_empty() {
            self.start = start;
        }
        self.submitted += (raw_len / BLOCK) as u64;
        self.records.push_back(End {
            block: self.submitted,
            offset: (raw_len % BLOCK) as i32,
            record,
        });
    }

    /// Publish all newly known spans before the following member write.
    pub fn committed<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        index: &mut BAMIndexer<'_>,
        address: i64,
    ) -> Result<(), Fault> {
        self.written += 1;
        while let Some(mut end) = self.pop_ready() {
            let stop = Pointer::makeFilePointer(address, end.offset).map_err(Fault::Internal)?;
            Self::process(ch, index, &mut end.record, self.start, stop)?;
            self.start = stop;
        }
        Ok(())
    }

    fn pop_ready(&mut self) -> Option<End> {
        if self.records.front()?.block == self.written {
            self.records.pop_front()
        } else {
            None
        }
    }

    /// Same record source and index operation for both write paths.
    pub fn process<T: Transport>(
        ch: &mut Channel<T>,
        index: &mut BAMIndexer<'_>,
        record: &mut SAMRecord,
        start: i64,
        stop: i64,
    ) -> Result<(), Fault> {
        let span = BAMFileSpan::fromChunk(Chunk::new(start, stop));
        record.setFileSource(Arc::new(SAMFileSource::new(None, Some(span))));
        index
            .processAlignment(record)
            .map_err(|e| hts::exception(ch, e.getClassName(), e.getMessage().map(str::to_owned)))
    }
}
