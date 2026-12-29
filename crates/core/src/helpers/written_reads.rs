//! Reads that the adapter marker can still change after they have gone to a writer.
//!
//! When the marker has chosen its adapters, it takes back the marks of all others. In
//! Picard the marker and the writer have the same record, and a CRAM writer converts a
//! record only when its slice is complete. Until then the mark can still go.
use crate::picard::util::adapter_marker::MarkerRead;
use ruhtsjdk::htsjdk::samtools::{SAMFileWriter, SAMRecord, SAMWriterError};
use std::{
    cell::RefCell,
    collections::VecDeque,
    rc::Rc,
    sync::{Arc, PoisonError},
};

// Equivalence: EQP-HELD-MARKS
/// The marker and a writer share no handle here: the marker is used by several threads,
/// and the library has its own kind of shared record. So the writer gets a copy, and
/// this brings it up to date.
#[derive(Default)]
pub struct WrittenReads {
    /// The marker's reads and the copies of the writer, in the order of writing.
    reads: VecDeque<(MarkerRead, Rc<RefCell<SAMRecord>>)>,
    /// Whether the copies stay as they are, because in Picard the writer converts
    /// the next records before the marker makes its changes.
    pub frozen: bool,
}
impl WrittenReads {
    // Equivalence: EQP-HELD-MARKS
    /// Write a read, after the changes that the marker has made to earlier ones.
    pub fn write(
        &mut self,
        read: MarkerRead,
        writer: &mut dyn SAMFileWriter,
    ) -> Result<(), SAMWriterError> {
        self.update();
        let read = match Arc::try_unwrap(read) {
            // The marker does not hold it.
            Ok(read) => {
                let read = read.into_inner().unwrap_or_else(PoisonError::into_inner);
                return writer.addAlignment(read.into_inner());
            }
            Err(read) => read,
        };
        let written = {
            let read = read.lock().unwrap_or_else(PoisonError::into_inner);
            let written = Rc::new(RefCell::new(read.borrow().clone()));
            writer.addAlignmentShared(&written)?;
            if Rc::strong_count(&written) == 1 {
                // Converted already, like every record in a SAM or BAM file.
                return Ok(());
            }
            // The writer has set the header.
            read.replace(written.borrow().clone());
            written
        };
        self.reads.push_back((read, written));
        Ok(())
    }

    // Equivalence: EQP-HELD-MARKS
    /// Bring the copies up to date. `write` does this itself. It must also happen before
    /// the writer is closed, which completes the last slice.
    pub fn update(&mut self) {
        while !self.frozen
            && let Some((read, written)) = self.reads.front_mut()
        {
            // Without a second handle, the writer has converted the record.
            if Rc::strong_count(written) > 1 {
                // The marker keeps its reads until it has chosen and changed them.
                let Some(read) = Arc::get_mut(read) else {
                    return;
                };
                written.swap(read.get_mut().unwrap_or_else(PoisonError::into_inner));
            }
            self.reads.pop_front();
        }
    }

    // Equivalence: EQP-HELD-MARKS
    /// Whether the marker can still change a record that the writer has not converted.
    pub fn can_change(&mut self) -> bool {
        self.update();
        !self.reads.is_empty()
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::picard::{
        illumina::illumina_basecalls_to_sam::marker,
        util::{
            adapter_marker::AdapterMarker, clipping_utility::AdapterRef,
            illumina_util::IlluminaAdapterId as Id,
        },
    };
    use ruhtsjdk::htsjdk::samtools::{
        SAMFileHeader, SAMFileWriterFactory, util::ProgressLoggerInterface,
    };
    use std::sync::Mutex;

    pub(crate) type Tags = Arc<Mutex<Vec<Option<i32>>>>;
    pub(crate) fn tag(record: &SAMRecord) -> Option<i32> {
        record.getIntegerAttribute("XT").unwrap()
    }

    /// Like a CRAM file with `size` records per slice. It logs the XT tags.
    pub(crate) struct Slices {
        pub size: usize,
        pub pending: Vec<Rc<RefCell<SAMRecord>>>,
        pub tags: Tags,
    }
    impl Slices {
        fn convert(&mut self) {
            let records = self.pending.drain(..);
            let mut tags = self.tags.lock().unwrap();
            tags.extend(records.map(|record| tag(&record.borrow())));
        }
    }
    impl SAMFileWriter for Slices {
        fn addAlignment(&mut self, record: SAMRecord) -> Result<(), SAMWriterError> {
            self.addAlignmentShared(&Rc::new(RefCell::new(record)))
        }
        fn addAlignmentShared(
            &mut self,
            record: &Rc<RefCell<SAMRecord>>,
        ) -> Result<(), SAMWriterError> {
            if self.pending.len() == self.size {
                self.convert();
            }
            self.pending.push(record.clone());
            Ok(())
        }
        fn getFileHeader(&self) -> Option<&SAMFileHeader> {
            None
        }
        fn setProgressLogger(&mut self, _: Option<Box<dyn ProgressLoggerInterface + Send>>) {}
        fn close(&mut self) -> Result<(), SAMWriterError> {
            self.convert();
            Ok(())
        }
    }

    /// A read that ends with the adapter 0 or 1, or with none.
    pub(crate) fn read(adapter: usize) -> MarkerRead {
        let adapters = ["AGATCGGAAGAGCACACGTCT", "CTGTCTCTTATACACATCTCC", ""];
        let bases = "ACGTTGCAAGCTTACGGATC".to_owned() + adapters[adapter];
        let mut record = SAMRecord::new(None);
        record.setReadName(Some("R"));
        record.setFlags(4);
        record.setBaseQualities(vec![30; bases.len()]);
        record.setReadBases(bases.into_bytes());
        marker(record)
    }
    /// Its threshold is six adapters, and it keeps one.
    pub(crate) fn adapters() -> AdapterMarker {
        let adapters = [Id::INDEXED, Id::NEXTERA_V2].map(|id| Some(AdapterRef::Illumina(id)));
        let marker = AdapterMarker::new(Some(&adapters)).unwrap();
        marker.setThresholdForSelectingAdaptersToKeep(6);
        marker
    }

    #[test]
    fn a_mark_can_go_until_the_slice_is_complete() {
        // The eleventh read is the sixth with an adapter.
        let reads = [0, 2, 1, 2, 0, 1, 2, 2, 1, 2, 1, 2, 0, 1];
        let kept = |i: &usize| (reads[*i] == 1).then_some(21);
        for size in 1..20 {
            let tags = Tags::default();
            let mut writer = Slices {
                size,
                pending: Vec::new(),
                tags: tags.clone(),
            };
            let (marker, mut written) = (adapters(), WrittenReads::default());
            for (i, &kind) in reads.iter().enumerate() {
                let read = read(kind);
                marker.adapterTrimIlluminaSingleRead(Some(&read)).unwrap();
                written.write(read, &mut writer).unwrap();
                let current = i / size * size..i + 1;
                let held = i < 10 && current.clone().any(|i| reads[i] != 2);
                assert_eq!(written.can_change(), held, "{size} {i}");
            }
            written.update();
            writer.close().unwrap();
            // The slices that were complete before the choice keep all marks.
            let complete = 9 / size * size;
            let mark = |i: usize| (reads[i] != 2).then_some(21);
            let expected = (0..14).map(|i| if i < complete { mark(i) } else { kept(&i) });
            assert_eq!(
                *tags.lock().unwrap(),
                expected.collect::<Vec<_>>(),
                "{size}"
            );
        }
    }

    #[test]
    fn a_frozen_slice_keeps_the_marks_from_before_the_choice() {
        for frozen in [false, true] {
            let tags = Tags::default();
            let mut writer = Slices {
                size: 4,
                pending: Vec::new(),
                tags: tags.clone(),
            };
            let (marker, mut written) = (adapters(), WrittenReads::default());
            // The first slice gets two marks. The others are in another file.
            for kind in [0, 0, 1, 1, 1, 1] {
                let read = read(kind);
                marker.adapterTrimIlluminaSingleRead(Some(&read)).unwrap();
                if kind == 0 {
                    written.write(read, &mut writer).unwrap();
                }
            }
            assert!(marker.isThresholdReached());
            written.frozen = frozen;
            for _ in 0..3 {
                written.write(read(2), &mut writer).unwrap();
            }
            let mark = frozen.then_some(21);
            assert_eq!(*tags.lock().unwrap(), [mark, mark, None, None]);
        }
    }

    #[test]
    fn only_cram_files_can_change() {
        for (suffix, held) in [("sam", false), ("bam", false), ("cram", true)] {
            let name = format!("written-{}.{suffix}", std::process::id());
            let path = std::env::temp_dir().join(name);
            let factory = SAMFileWriterFactory::new();
            let mut writer = factory
                .makeWriter(SAMFileHeader::new(), true, path.clone(), None)
                .unwrap();
            let (marker, mut written) = (adapters(), WrittenReads::default());
            for (adapter, held) in [(2, false), (0, held), (2, held)] {
                let read = read(adapter);
                marker.adapterTrimIlluminaSingleRead(Some(&read)).unwrap();
                written.write(read, &mut writer).unwrap();
                assert_eq!(written.can_change(), held, "{suffix}");
            }
            writer.close().unwrap();
            assert!(!written.can_change());
            std::fs::remove_file(&path).unwrap();
        }
    }
}
