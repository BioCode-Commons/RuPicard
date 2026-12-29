//! Read-only projections of a regular BAM. Keep the join and all visible
//! effects on the caller. No reader or writer is shared with a job.
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SamReadIterator, SamReaderError,
    util::{
        held_messages::HeldMessage,
        parallelism::{self, Ordered},
    },
};
use std::sync::Arc;

const LIMIT: usize = if cfg!(test) { 7 } else { 512 };

struct Batch<T> {
    rows: std::vec::IntoIter<T>,
    bytes: Vec<u8>,
    messages: Vec<HeldMessage>,
    result: Result<(), SamReaderError>,
}

type Project<T, S> = dyn Fn(&SAMRecord, &mut Vec<u8>, &mut S) -> T + Send + Sync;

// Equivalence: EQP-BAM-PROJECTION
pub(crate) struct Scan<'a, T, S = ()> {
    iter: SamReadIterator<'a>,
    project: Arc<Project<T, S>>,
    reference: Option<i32>,
    jobs: Ordered<Batch<T>>,
    current: Option<Batch<T>>,
    single: Vec<u8>,
    #[cfg(test)]
    pub(crate) batched: usize,
}

impl<'a, T: Send + 'static> Scan<'a, T> {
    pub(crate) fn new(
        iter: SamReadIterator<'a>,
        project: impl Fn(&SAMRecord, &mut Vec<u8>) -> T + Send + Sync + 'static,
    ) -> Self {
        Self::with_scratch(iter, move |r, bytes, _| project(r, bytes))
    }
}

impl<'a, T: Send + 'static, S: Default + 'static> Scan<'a, T, S> {
    // A scratch value belongs to one visit. Its allocations can be reused
    // between rows, but no result can borrow it or expose it to another job.
    pub(crate) fn with_scratch(
        iter: SamReadIterator<'a>,
        project: impl Fn(&SAMRecord, &mut Vec<u8>, &mut S) -> T + Send + Sync + 'static,
    ) -> Self {
        Self {
            iter,
            project: Arc::new(project),
            reference: None,
            jobs: Ordered::new(),
            current: None,
            single: Vec::new(),
            #[cfg(test)]
            batched: 0,
        }
    }

    // Equivalence: EQP-BAM-PROJECTION
    fn fill(&mut self) {
        let Some(reference) = self.reference else {
            return;
        };
        while self.jobs.len() < parallelism::threads().min(8) {
            let Some(batch) = self.iter.take_batch(reference, LIMIT) else {
                break;
            };
            #[cfg(test)]
            {
                self.batched += batch.count();
            }
            let project = Arc::clone(&self.project);
            self.jobs.submit(move || {
                let mut rows = Vec::with_capacity(batch.count());
                let mut bytes = Vec::new();
                let mut scratch = S::default();
                let (result, messages) = batch.visit(|r| {
                    rows.push(project(r, &mut bytes, &mut scratch));
                    Ok(())
                });
                Batch {
                    rows: rows.into_iter(),
                    bytes,
                    messages,
                    result,
                }
            });
        }
    }

    // Equivalence: EQP-BAM-PROJECTION
    pub(crate) fn next(&mut self) -> Result<Option<(T, &[u8])>, SamReaderError> {
        if self.current.as_ref().is_none_or(|b| b.rows.len() == 0) {
            if let Some(done) = self.current.take() {
                done.messages.into_iter().for_each(HeldMessage::print);
                done.result?;
            }
            self.fill();
            self.current = self.jobs.take();
        }
        if let Some(batch) = &mut self.current {
            // STRICT and SILENT have no validation warnings in the complete
            // frames. Only the boundary read can produce a reader message.
            if batch.rows.len() <= 1 && (batch.result.is_ok() || batch.rows.len() == 0) {
                batch.messages.drain(..).for_each(HeldMessage::print);
            }
            if let Some(row) = batch.rows.next() {
                return Ok(Some((row, &batch.bytes)));
            }
            // A failure decoding the successor can hide the whole batch.
            std::mem::replace(&mut batch.result, Ok(()))?;
            return Ok(None);
        }
        let Some(row) = self.iter.next().transpose()? else {
            return Ok(None);
        };
        // No frames were taken. This includes a change of reference and
        // a single exceptional record. Reconsider the very next frame.
        self.reference = row.getReferenceIndex().ok();
        self.single.clear();
        let value = (self.project)(&row, &mut self.single, &mut S::default());
        Ok(Some((value, &self.single)))
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{
        SAMFileHeader, SAMFileWriterFactory, SAMReadGroupRecord, SAMSequenceRecord, SAMTagValue,
        SamReader, SamReaderFactory, ValidationStringency, util::BlockCompressedOutputStream,
    };
    use std::{
        io::{Read, Write},
        path::{Path, PathBuf},
    };

    pub(crate) struct Random(pub u32);
    impl Random {
        pub(crate) fn below(&mut self, n: u32) -> u32 {
            self.0 = self.0.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            (self.0 >> 8) % n
        }
    }

    /// Pairs on three sequences, with unmapped, long, empty and secondary reads, in the order
    /// of the header.
    pub(crate) fn reads(
        order: &str,
        pairs: u32,
        seed: u32,
    ) -> (Arc<SAMFileHeader>, Vec<SAMRecord>) {
        let mut random = Random(seed);
        let mut header = SAMFileHeader::new();
        for name in ["chr1", "chr2", "chr3"] {
            let sequence = SAMSequenceRecord::new(name, 100_000).unwrap();
            header.addSequence(sequence).unwrap();
        }
        for name in ["a", "b"] {
            let mut group = SAMReadGroupRecord::new(name);
            group.setSample(Some("s"));
            group.setPlatformUnit(Some(format!("unit-{name}").as_str()));
            header.addReadGroup(group).unwrap();
        }
        header.setAttribute("SO", Some(order)).unwrap();
        let header = Arc::new(header);
        let mut all = Vec::new();
        for i in 0..pairs {
            let place = |random: &mut Random| {
                let mapped = random.below(12) != 0;
                (
                    mapped,
                    random.below(3) as i32,
                    random.below(90_000) as i32 + 1,
                )
            };
            let (first, mut second) = (place(&mut random), place(&mut random));
            if random.below(8) != 0 {
                second = (second.0, first.1, first.2 + random.below(3_000) as i32);
            }
            let reverse = [random.below(2) != 0, random.below(2) != 0];
            let duplicate = random.below(5) == 0;
            for (k, (own, mate)) in [(first, second), (second, first)].into_iter().enumerate() {
                let mut read = SAMRecord::new(Some(header.clone()));
                read.setReadName(format!("r{i}").as_str());
                read.setFlags(1);
                read.setFirstOfPairFlag(k == 0);
                read.setSecondOfPairFlag(k == 1);
                read.setReadUnmappedFlag(!own.0);
                read.setMateUnmappedFlag(!mate.0);
                read.setReadNegativeStrandFlag(reverse[k]);
                read.setMateNegativeStrandFlag(reverse[1 - k]);
                read.setDuplicateReadFlag(duplicate);
                read.setSecondaryAlignment(own.0 && random.below(40) == 0);
                let length = match random.below(60) {
                    0 => 5_000,
                    1 => 0,
                    _ => 20 + random.below(60),
                };
                let bases = (0..length).map(|_| b"ACGTN"[random.below(5) as usize]);
                read.setReadBases(bases.collect::<Vec<_>>());
                let qualities = (0..length).map(|_| random.below(42) as u8);
                read.setBaseQualities(qualities.collect::<Vec<_>>());
                // An unmapped read has the place of its mate, if that has one.
                for (place, of_mate) in [(if own.0 { own } else { mate }, false), (mate, true)] {
                    let (index, start) = if place.0 { (place.1, place.2) } else { (-1, 0) };
                    if of_mate {
                        read.setMateReferenceIndex(index).unwrap();
                        read.setMateAlignmentStart(start);
                    } else {
                        read.setReferenceIndex(index).unwrap();
                        read.setAlignmentStart(start);
                    }
                }
                if own.0 {
                    read.setMappingQuality(random.below(61) as i32);
                    let length = if length > 0 { length } else { 30 };
                    read.setCigarString(format!("{length}M").as_str());
                    let sign = if own.2 <= mate.2 { 1 } else { -1 };
                    if mate.0 && own.1 == mate.1 {
                        read.setInferredInsertSize(sign * ((own.2 - mate.2).abs() + 50));
                    }
                }
                let group = ["a", "b"][random.below(2) as usize];
                read.setAttribute("RG", SAMTagValue::String(group.into()))
                    .unwrap();
                all.push(read);
            }
        }
        if order == "coordinate" {
            all.sort_by_key(|r| {
                let index = r.getReferenceIndex().unwrap();
                (index < 0, index, r.getAlignmentStart())
            });
        } else if order == "queryname" {
            all.sort_by(|a, b| {
                a.tryGetReadName()
                    .unwrap()
                    .cmp(&b.tryGetReadName().unwrap())
            });
        }
        (header, all)
    }

    /// The commands take batches from a BAM file only. SAM text takes their sequential way.
    pub(crate) fn write(path: &Path, header: &Arc<SAMFileHeader>, reads: &[SAMRecord]) {
        let factory = SAMFileWriterFactory::new();
        let mut out = factory
            .makeSAMOrBAMWriter(header.clone(), true, path)
            .unwrap();
        for read in reads {
            out.addAlignment(read.clone()).unwrap();
        }
        out.close().unwrap();
    }

    /// Writes the records of a SAM file to a BAM file beside it.
    pub(crate) fn to_bam(sam: &Path) -> PathBuf {
        let bam = sam.with_extension("bam");
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(ValidationStringency::SILENT);
        let mut reader = factory.open(sam).unwrap();
        let header = reader.getSharedFileHeader().unwrap();
        let reads: Vec<_> = reader.iterator().unwrap().map(Result::unwrap).collect();
        write(&bam, &header, &reads);
        bam
    }
    pub(crate) fn directory(name: &str) -> PathBuf {
        let path = std::env::temp_dir().join(format!("rupicard-{name}-{}", std::process::id()));
        std::fs::create_dir(&path).unwrap();
        path
    }

    fn row(read: &SAMRecord) -> String {
        let place = (read.getReferenceIndex().ok(), read.getAlignmentStart());
        let text = (
            read.tryGetReadName().unwrap(),
            read.tryGetReadBases().is_ok(),
        );
        format!(
            "{text:?} {place:?} {} {:?}",
            read.getFlags(),
            read.getReadString()
        )
    }

    #[test]
    fn a_scan_gives_the_rows_and_the_error_of_the_iterator() {
        let directory = directory("projection");
        let path = directory.join("reads.bam");
        let (header, reads) = reads("coordinate", 1_500, 3);
        write(&path, &header, &reads);
        let mut whole = Vec::new();
        ruhtsjdk::htsjdk::samtools::util::BlockCompressedInputStream::new(
            std::fs::File::open(&path).unwrap(),
        )
        .read_to_end(&mut whole)
        .unwrap();
        let mut random = Random(9);
        let (mut batched, mut failed) = (0, 0);
        for round in 0..120 {
            // The complete file, then files that are cut or have a wrong byte
            let mut bytes = whole.clone();
            let at = 2_000 + random.below(bytes.len() as u32 - 2_000) as usize;
            if round > 0 && round % 3 == 0 {
                bytes.truncate(at);
            } else if round > 0 {
                bytes[at] ^= 1 << random.below(8);
            }
            let mut out = BlockCompressedOutputStream::create(&path).unwrap();
            out.write_all(&bytes).unwrap();
            out.close().unwrap();
            for policy in [ValidationStringency::SILENT, ValidationStringency::STRICT] {
                let mut factory = SamReaderFactory::makeDefault();
                factory.setValidationStringency(policy);
                let mut expected = Vec::new();
                let mut reader = factory.open(&path).unwrap();
                for read in reader.iterator().unwrap() {
                    let read = read.map(|r| row(&r));
                    expected.push(read.map_err(|e| (e.className(), e.getMessage())));
                    if expected.last().is_some_and(Result::is_err) {
                        failed += 1;
                        break;
                    }
                }
                let mut actual = Vec::new();
                let mut reader = factory.open(&path).unwrap();
                let mut scan = Scan::new(reader.iterator().unwrap(), |read, bytes| {
                    let start = bytes.len();
                    bytes.extend_from_slice(row(read).as_bytes());
                    start..bytes.len()
                });
                loop {
                    match scan.next() {
                        Ok(Some((range, bytes))) => {
                            let text = std::str::from_utf8(&bytes[range]).unwrap();
                            actual.push(Ok(text.to_owned()));
                        }
                        Ok(None) => break,
                        Err(e) => {
                            actual.push(Err((e.className(), e.getMessage())));
                            break;
                        }
                    }
                }
                batched += scan.batched;
                let place = actual.iter().zip(&expected).position(|(a, b)| a != b);
                let place = place.unwrap_or(actual.len().min(expected.len()));
                let (a, b) = (actual.get(place), expected.get(place));
                assert!(
                    actual == expected,
                    "{round} {policy:?} {place}: {a:?} {b:?}"
                );
            }
        }
        std::fs::remove_dir_all(directory).unwrap();
        assert!(batched > 200_000 && failed > 60, "{batched} {failed}");
    }
}
