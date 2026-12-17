//! FilteringSamIterator and DuplicateSetIterator with Picard progress effects.
//! The two T30 collectors supply different filters and consume the resulting
//! sets in order. The input may be a reader iterator or an indexed query.
use crate::helpers::{hts_records as hts, hts_sort::info};
use crate::picard::sam::markduplicates::util::optical_duplicate_finder::Progress;
use ruhtsjdk::htsjdk::samtools::util::SortingCollection;
use ruhtsjdk::htsjdk::samtools::{
    BAMRecordCodec, DuplicateSet, DuplicateSetIterator, SAMFileHeader, SAMFileWriterImpl,
    SAMRecord, SAMRecordComparator, SAMRecordDuplicateComparator, SAMRecordError, SAMUtilsError,
    SamReadIterator,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::runtime;
use std::{cell::OnceCell, sync::Arc};

// Save the position before handing ownership to the sorter. Only a
// backwards count over 1000 makes the last read name visible.
#[derive(Default)]
pub(crate) struct Locations {
    pub count: i64,
    chrom: String,
    pos: i32,
    backwards: i64,
    name: Option<String>,
}

impl Locations {
    pub fn observe(&mut self, r: &SAMRecord) {
        let chrom = r.getReferenceName();
        let pos = r.getAlignmentStart();
        if self.chrom != chrom {
            chrom.clone_into(&mut self.chrom);
        } else if pos < self.pos {
            self.backwards += 1;
        }
        self.pos = pos;
        if self.backwards > 1000 {
            self.name = r.getReadName().map(str::to_owned);
        }
        self.count = self.count.wrapping_add(1);
    }

    pub fn record<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        progress: &mut Progress,
        class: &str,
    ) -> Result<(), Fault> {
        if progress.tick(ch)? {
            progress.report(ch, class, &self.chrom, self.pos, self.name.as_deref())?;
        }
        Ok(())
    }
}

pub(crate) fn record_error<T: Transport>(ch: &mut Channel<T>, e: &SAMRecordError) -> Fault {
    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
}

pub(crate) struct DuplicateSort {
    pub class: &'static str,
    pub start: &'static str,
    pub max: Option<i32>,
}

impl DuplicateSort {
    /// Return false from visit to stop taking sets early.
    pub fn run<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        header: Arc<SAMFileHeader>,
        mut it: SamReadIterator<'_>,
        mut accept: impl FnMut(&SAMRecord) -> Result<bool, SAMUtilsError>,
        mut visit: impl FnMut(&mut Channel<T>, DuplicateSet) -> Result<bool, Fault>,
    ) -> Result<(), Fault> {
        // PeekableIterator reads ahead once, then FilteringSamIterator
        // buffers one accepted read, including before the first log.
        let mut lookahead = it.next().transpose().map_err(|e| hts::read_error(ch, e))?;
        let mut accepted = |ch: &mut Channel<T>| -> Result<_, Fault> {
            while let Some(r) = lookahead.take() {
                lookahead = it.next().transpose().map_err(|e| hts::read_error(ch, e))?;
                if accept(&r)
                    .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?
                {
                    return Ok(Some(r));
                }
            }
            Ok(None)
        };
        let mut next = accepted(ch)?;
        info(ch, self.class, "Queried BAM, getting duplicate sets.")?;
        let comparator = Arc::new(SAMRecordDuplicateComparator::withHeader(&header));
        let mut sorting = Progress::new(ch, 100_000, "Processed", "records", true)?;
        let mut reads = Locations::default();
        info(ch, self.class, "Duplicate set iterator initializing.")?;
        // Do the presort explicitly so the caller's heap limit, temp
        // directory and JVM progress effects apply to the same records.
        let dir = runtime::property(ch, "java.io.tmpdir")?
            .ok_or_else(|| Fault::Internal("missing temp directory".into()))?;
        let failed = OnceCell::new();
        let check = |ch: &mut Channel<T>| match failed.get() {
            None => Ok(()),
            Some(e) => Err(record_error(ch, e)),
        };
        let mut sort = SortingCollection::newInstanceFromPaths(
            BAMRecordCodec::new(header.clone()),
            |a: &SAMRecord, b: &SAMRecord| {
                if failed.get().is_some() {
                    return 0;
                }
                comparator.compare(a, b).unwrap_or_else(|e| {
                    let _ = failed.set(e);
                    0
                })
            },
            self.max
                .unwrap_or_else(SAMFileWriterImpl::getDefaultMaxRecordsInRam),
            [dir.to_string_lossy()],
        )
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        while let Some(r) = next {
            next = accepted(ch)?;
            reads.observe(&r);
            let result = sort.add(r);
            check(ch)?;
            result.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
            reads.record(ch, &mut sorting, self.class)?;
        }
        it.close();
        drop(it);
        let sorted = sort.iterator();
        check(ch)?;
        let sorted = sorted.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        info(ch, self.class, "Duplicate set iterator initialized.")?;
        let sets =
            DuplicateSetIterator::withComparator(sorted, header, true, Some(comparator.clone()))
                .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        check(ch)?;

        info(ch, self.class, self.start)?;
        for result in sets {
            check(ch)?;
            let set = result.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
            if !visit(ch, set)? {
                break;
            }
        }
        Ok(())
    }
}
