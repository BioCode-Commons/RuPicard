//! Port of picard/illumina/UnsortedBasecallsConverter.java.
#![allow(non_snake_case)]

use super::{
    basecalls_converter::{
        BasecallsConverter, ConversionOrder, InlineMatching, Outcome, Output, PendingWrite,
        SharedConverter, TileProcessor, Turn, WriterHandle, thrown,
    },
    parser::{
        cluster_data::ClusterData,
        illumina_data_provider_factory::IlluminaDataProviderFactory as Factory,
        read_data::ReadData, read_type::ReadType,
    },
    sorted_basecalls_converter::unexpected_barcode,
};
use crate::helpers::{
    exceptions,
    progress::{SharedProgress, progress_logger},
};
use crate::picard::util::thread_pool_executor_with_exceptions::ThreadPoolExecutorWithExceptions as Executor;
use ruhtsjdk::htsjdk::{
    io::Writer,
    samtools::util::held_messages::{self, HeldMessage},
};
use rupicard_jdk::java::{
    lang::{j_str::JStr, throwable::JResult},
    util::hash_map::StringValueMap,
};
use std::{
    collections::HashMap,
    ops::{Deref, DerefMut},
    sync::Arc,
};

pub struct UnsortedBasecallsConverter<O> {
    pub base: BasecallsConverter<O>,
    numThreads: i32,
    inline: Option<InlineMatching>,
    progress: Arc<SharedProgress>,
    /// How many records a task may keep back.
    keep: usize,
}
impl<O> Deref for UnsortedBasecallsConverter<O> {
    type Target = BasecallsConverter<O>;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}
impl<O> DerefMut for UnsortedBasecallsConverter<O> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

// Equivalence: EQP-BARCODE-GROUPS
/// Clusters of one tile and one barcode on their way to a writer thread. Their
/// bytes are in a few large blocks. Millions of small arrays that one thread
/// allocates and another one frees would slow down both.
#[derive(Default)]
struct ClusterQueue {
    blocks: Vec<Block>,
}
#[derive(Default)]
struct Block {
    /// The matched barcode, which all clusters of a block have in common.
    barcode: Option<String>,
    /// The type and the numbers of bases and qualities of each read.
    layout: Vec<(Option<ReadType>, Option<usize>, Option<usize>)>,
    /// The bases and qualities of all reads, one cluster after the other.
    bytes: Vec<u8>,
    /// The clusters without their barcode and reads.
    clusters: Vec<ClusterData>,
}
impl ClusterQueue {
    const BLOCK: usize = 1024;

    // Equivalence: EQP-BARCODE-GROUPS
    fn push(&mut self, mut cluster: ClusterData) {
        let layout = |read: &ReadData| {
            let length = |bytes: Option<&[u8]>| bytes.map(<[u8]>::len);
            let (bases, qualities) = (read.get_bases(), read.get_qualities());
            (read.get_read_type(), length(bases), length(qualities))
        };
        let reads = std::mem::take(cluster.reads_mut());
        let fits = |block: &&mut Block| {
            block.clusters.len() < Self::BLOCK
                && block.barcode.as_deref() == cluster.get_matched_barcode()
                && reads.iter().map(layout).eq(block.layout.iter().copied())
        };
        let block = match self.blocks.last_mut().filter(fits) {
            Some(block) => block,
            None => self.blocks.push_mut(Block {
                barcode: cluster.get_matched_barcode().map(str::to_owned),
                layout: reads.iter().map(layout).collect(),
                ..Block::default()
            }),
        };
        for read in &reads {
            let (bases, qualities) = (read.get_bases(), read.get_qualities());
            block.bytes.extend_from_slice(bases.unwrap_or_default());
            block.bytes.extend_from_slice(qualities.unwrap_or_default());
        }
        cluster.set_matched_barcode(None);
        block.clusters.push(cluster);
    }

    // Equivalence: EQP-BARCODE-GROUPS
    fn into_clusters(self) -> impl Iterator<Item = ClusterData> {
        self.blocks.into_iter().flat_map(|block| {
            let mut position = 0;
            block.clusters.into_iter().map(move |mut cluster| {
                let mut take = |length: usize| {
                    let start = position;
                    position += length;
                    block.bytes[start..position].to_vec()
                };
                for &(kind, bases, qualities) in &block.layout {
                    let mut read = ReadData::with_type(kind);
                    read.set_bases(bases.map(&mut take));
                    read.set_qualities(qualities.map(&mut take));
                    cluster.reads_mut().push(read);
                }
                cluster.set_matched_barcode(block.barcode.clone());
                cluster
            })
        })
    }
}

fn progress() -> Arc<SharedProgress> {
    let class = "UnsortedBasecallsConverter";
    let logger = progress_logger(class, 1_000_000, "Processed", "records");
    Arc::new(SharedProgress::new(logger))
}

struct TileRecordToWriterPump<O> {
    clusterDataQueue: ClusterQueue,
    converter: SharedConverter<O>,
    turn: Turn,
    progress: Arc<SharedProgress>,
    /// How many records it may keep back.
    keep: usize,
}
impl<O: Send + 'static> TileRecordToWriterPump<O> {
    fn new(
        clusterDataQueue: ClusterQueue,
        converter: SharedConverter<O>,
        turn: Turn,
        progress: &Arc<SharedProgress>,
        keep: usize,
    ) -> Self {
        Self {
            clusterDataQueue,
            converter,
            turn,
            progress: progress.clone(),
            keep,
        }
    }
    // Equivalence: EQP-ADAPTER-ORDER, EQP-FAILED-CONVERSIONS
    /// Queue the conversion. What this returns queues the writing of the records that it
    /// has kept back. That has to come behind the conversions of all tasks of the tile.
    fn submit(self, writer: &WriterHandle<O>) -> impl FnOnce() -> PendingWrite {
        let (order, task) = (self.turn.order.clone(), self.turn.task);
        let (converter, progress) = (self.converter.clone(), self.progress.clone());
        let converted = writer.submit_with(|output| {
            let mut kept = Vec::new();
            let result = self.run(output, &mut kept);
            // A failed write comes before the failure to make a later record.
            let result = output.settle().map_err(thrown).and(result);
            Ok((kept, result))
        });
        move || {
            writer.submit_with(move |output| {
                let (mut kept, result) = converted.wait()?;
                if !kept.is_empty() {
                    order.wait(task, || converter.settled_by().is_some());
                    let changed = converter.settled_by().is_some_and(|by| by < task);
                    output.freeze(!changed);
                    let written = write_all(output, &mut kept, &progress);
                    output.freeze(false);
                    written?;
                }
                result
            })
        }
    }
    // Equivalence: EQP-ADAPTER-ORDER
    fn run(self, writer: &mut Output<O>, kept: &mut Vec<O>) -> Outcome {
        let is_settled = || self.converter.settled_by().is_some();
        for cluster in self.clusterDataQueue.into_clusters() {
            // When the marker counts an adapter, it is this task's turn. The writer must
            // have the record before a later task makes the choice.
            let mut counted = false;
            let mut settle = || {
                counted = true;
                write_all(writer, kept, &self.progress)?;
                writer.settle().map_err(thrown)
            };
            let record =
                self.converter
                    .convertClusterToOutputRecord(cluster, &self.turn, &mut settle)?;
            kept.push(record);
            // The record can complete a slice of a CRAM file. Its records must have the
            // changes that all earlier tasks make to them.
            if !counted && !is_settled() && writer.can_change() {
                if kept.len() <= self.keep {
                    continue;
                }
                if !self.turn.is_next() {
                    self.turn.wait(is_settled);
                }
            }
            write_all(writer, kept, &self.progress)?;
        }
        Ok(())
    }
}
// Equivalence: EQP-ADAPTER-ORDER
fn write_all<O>(
    writer: &mut Output<O>,
    records: &mut Vec<O>,
    progress: &SharedProgress,
) -> Outcome {
    for record in records.drain(..) {
        Writer::write(writer, record).map_err(thrown)?;
        progress.recordPosition(None, 0);
    }
    Ok(())
}

// Equivalence: EQP-BARCODE-GROUPS
/// The clusters of one tile by barcode.
#[derive(Default)]
struct Groups {
    groups: Vec<(Option<String>, ClusterQueue)>,
    named: HashMap<String, usize>,
    unnamed: Option<usize>,
    /// Puts the groups in the order of Picard's map.
    order: StringValueMap<usize>,
    /// Whether the last cluster belonged to a known group.
    repeated: bool,
}
impl Groups {
    // Equivalence: EQP-BARCODE-GROUPS
    fn position(&mut self, barcode: Option<&str>) -> usize {
        let known = barcode.map_or(self.unnamed, |key| self.named.get(key).copied());
        self.repeated = known.is_some();
        known.unwrap_or_else(|| {
            let i = self.groups.len();
            match barcode {
                Some(key) => drop(self.named.insert(key.to_owned(), i)),
                None => self.unnamed = Some(i),
            }
            self.order.compute_if_absent(barcode.map(JStr::from), |_| i);
            self.groups
                .push((barcode.map(str::to_owned), ClusterQueue::default()));
            i
        })
    }
    // Equivalence: EQP-BARCODE-GROUPS
    /// Picard calls `computeIfAbsent` for every cluster, `position` only for the
    /// first one of a group. A call for a known key after the newest one can
    /// change the order. More such calls do not change it again.
    fn ordered(mut self) -> Vec<(Option<String>, ClusterQueue)> {
        if self.repeated {
            let newest = self.groups.last().and_then(|group| group.0.as_deref());
            self.order
                .compute_if_absent(newest.map(JStr::from), |_| unreachable!("a known group"));
        }
        let mut ordered = Vec::with_capacity(self.groups.len());
        self.order
            .for_each_value_mut(|&mut i| ordered.push(std::mem::take(&mut self.groups[i])));
        ordered
    }
}

/// The tile that is being written, and Picard's executor for its failures.
struct TileWriter {
    pool: Executor,
    writes: Vec<PendingWrite>,
}

impl<O: Send + 'static> UnsortedBasecallsConverter<O> {
    // Equivalence: EQP-TILE-WRITERS
    pub fn new(base: BasecallsConverter<O>, numThreads: i32, maxReadsInRamPerThread: i32) -> Self {
        let inline = base.barcodeExtractor.as_deref().map(InlineMatching::new);
        let threads = numThreads.max(1) as usize;
        let writers_per_thread = base.barcodeRecordWriterMap.len().div_ceil(threads);
        // One thread never has to wait, and neither does a task that starts after the end of the
        // one before. Then each record is written at once, as Java does.
        let records = if threads == 1 || base.barcodeRecordWriterMap.is_one_by_one() {
            0
        } else {
            maxReadsInRamPerThread.max(0)
        };
        let keep = records as usize / writers_per_thread.max(1);
        Self {
            base,
            numThreads,
            inline,
            progress: progress(),
            keep,
        }
    }

    // Equivalence: EQP-BARCODE-GROUPS
    fn read_tile(
        base: &BasecallsConverter<O>,
        inline: &mut Option<InlineMatching>,
        factory: &Factory,
        tile: i32,
    ) -> Outcome<Groups> {
        let structure = factory.getOutputReadStructure();
        let mut provider = factory.makeDataProviderForTile(Some(tile))?;
        let mut groups = Groups::default();
        while provider.hasNext()? {
            let mut cluster = provider.next()?;
            if base.accepts(&cluster)? {
                let barcode = base.maybeDemultiplex(&mut cluster, inline.as_mut(), structure)?;
                let i = groups.position(barcode);
                groups.groups[i].1.push(cluster);
            }
        }
        provider.close()?;
        Ok(groups)
    }

    // Equivalence: EQP-TILE-WRITERS
    /// Queue the clusters of each barcode for its writer. The error is that of
    /// a barcode without a writer. Picard has then submitted the ones before.
    fn submit(
        &self,
        groups: Groups,
        order: &Arc<ConversionOrder>,
        tasks: &mut usize,
    ) -> JResult<TileWriter> {
        let mut tile = TileWriter {
            pool: Executor::new(self.numThreads)?,
            writes: Vec::new(),
        };
        let writers = &self.base.barcodeRecordWriterMap;
        let mut result = Ok(());
        let mut converted = Vec::new();
        for (barcode, clusters) in groups.ordered() {
            if let Some(i) = writers.position(barcode.as_deref()) {
                let converter=self.base.converter.clone().ok_or_else(||exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "picard.illumina.BasecallsConverter$ClusterDataConverter.convertClusterToOutputRecord(picard.illumina.parser.ClusterData)" because "this.this$0.converter" is null"#))?;
                let turn = Turn::new(order, *tasks);
                let progress = &self.progress;
                let pump =
                    TileRecordToWriterPump::new(clusters, converter, turn, progress, self.keep);
                *tasks += 1;
                converted.push(pump.submit(writers.writer(i)));
            } else if !self.base.ignoreUnexpectedBarcodes {
                result = Err(unexpected_barcode(barcode.as_deref()));
                break;
            }
        }
        tile.writes.extend(converted.into_iter().map(|rest| rest()));
        if let Err(e) = result {
            tile.writes.into_iter().for_each(|write| drop(write.wait()));
            return Err(e);
        }
        Ok(tile)
    }

    // Equivalence: EQP-TILE-WRITERS
    fn awaitTileWriting(&self, tile: Option<TileWriter>) -> JResult<()> {
        let Some(TileWriter { pool, writes }) = tile else {
            return Ok(());
        };
        for write in writes {
            if let Err(e) = write.wait() {
                pool.failed(&e);
            }
        }
        if pool.hasError() {
            return Err(self.base.interruptAndShutdownExecutors(&pool));
        }
        Ok(())
    }
}
impl<O: Send + 'static> TileProcessor for UnsortedBasecallsConverter<O> {
    // Equivalence: EQP-TILE-WRITERS
    /// Picard reads a tile, and then writes it with one thread per barcode.
    /// With more than one processor, this reads the next tile at the same time.
    fn processTilesAndWritePerSampleOutputs(&mut self) -> Outcome {
        let order = Arc::new(ConversionOrder::default());
        let mut tasks = 0;
        let mut inline = self.inline.take();
        let mut writing = None;
        for factory in &self.base.laneFactories {
            for &tile in &self.base.tiles {
                if !factory.getAvailableTiles().contains(&Some(tile)) {
                    continue;
                }
                if self.numThreads < 2 {
                    self.awaitTileWriting(writing.take())?;
                }
                // What this prints comes behind the lines of the tile that is being written.
                let held = writing.is_some().then(held_messages::hold);
                let groups = Self::read_tile(&self.base, &mut inline, factory, tile);
                let messages = held.map(|held| held.take());
                self.awaitTileWriting(writing.take())?;
                let messages = messages.into_iter().flatten();
                messages.for_each(HeldMessage::print);
                writing = Some(self.submit(groups?, &order, &mut tasks)?);
            }
        }
        self.awaitTileWriting(writing)?;
        self.base.updateMetrics(inline.as_ref());
        self.base.closeWriters()
    }
}

#[cfg(test)]
mod tests {
    use super::{
        super::{
            basecalls_converter::{
                self, ClusterDataConverter, ConvertedClusterDataWriter, OpenWriter, WriterThreads,
            },
            cluster_data_to_sam_converter::tests::{converter, tile},
            illumina_basecalls_to_sam::{SAMFileWriterWrapper, SAMRecordsForCluster},
        },
        *,
    };
    use crate::helpers::written_reads::tests::{Slices, Tags, tag};
    use ruhtsjdk::htsjdk::io::WriterError;
    use std::{
        path::PathBuf,
        sync::{Mutex, OnceLock, mpsc},
    };

    const TILES: usize = 6;
    const OUTPUTS: usize = 3;
    type Task = (usize, Vec<ClusterData>);

    /// The clusters of each output in each tile, in the order of the conversion.
    fn tasks(share: [usize; 2]) -> Vec<Task> {
        let tasks = (0..TILES).flat_map(|i| {
            let mut groups: Vec<Task> = (0..OUTPUTS).map(|output| (output, Vec::new())).collect();
            for (i, cluster) in tile(1101 + i as i32, share).into_iter().enumerate() {
                groups[i * i % 7 % OUTPUTS].1.push(cluster);
            }
            groups
        });
        tasks.collect()
    }
    /// The XT tags in each output if the marker and the writers have the same records,
    /// and one thread converts and writes them. A slice has `size` records.
    fn with_one_thread(share: [usize; 2], size: usize) -> Vec<Vec<Option<i32>>> {
        let converter = converter();
        let order = Arc::new(ConversionOrder::default());
        let mut files = vec![(Vec::new(), Vec::new()); OUTPUTS];
        let convert = |(slice, tags): &mut (Vec<SAMRecordsForCluster>, Vec<_>)| {
            tags.extend(slice.drain(..).map(|records| {
                let read = records.records[0].as_ref().unwrap().lock().unwrap();
                tag(&read.borrow())
            }));
        };
        for (i, (output, clusters)) in tasks(share).into_iter().enumerate() {
            let turn = Turn::new(&order, i);
            for cluster in clusters {
                let record = converter.convertClusterToOutputRecord(cluster, &turn, &mut || Ok(()));
                if files[output].0.len() == size {
                    convert(&mut files[output]);
                }
                files[output].0.push(record.unwrap());
            }
        }
        files.iter_mut().for_each(convert);
        files.into_iter().map(|file| file.1).collect()
    }
    /// The same with the pumps and `threads` threads.
    fn with_pumps(
        share: [usize; 2],
        size: usize,
        threads: i32,
        keep: usize,
    ) -> Vec<Vec<Option<i32>>> {
        let converter: SharedConverter<SAMRecordsForCluster> = Arc::new(converter());
        let order = Arc::new(ConversionOrder::default());
        let tags: Vec<_> = (0..OUTPUTS).map(|_| Tags::default()).collect();
        let mut writer_threads = WriterThreads::new(threads);
        let open = |tags: &Tags| {
            let tags = tags.clone();
            let open = move || {
                let pending = Vec::new();
                let slices = Box::new(Slices {
                    size,
                    pending,
                    tags,
                });
                Ok(Box::new(SAMFileWriterWrapper::new(slices, PathBuf::new())) as _)
            };
            writer_threads
                .open(OpenWriter::new(Vec::new(), open))
                .unwrap()
        };
        let writers: Vec<_> = tags.iter().map(open).collect();
        let mut tasks = tasks(share).into_iter().enumerate();
        for _ in 0..TILES {
            let submit = |(i, (output, clusters)): (usize, Task)| {
                let mut queue = ClusterQueue::default();
                clusters.into_iter().for_each(|cluster| queue.push(cluster));
                let (turn, converter) = (Turn::new(&order, i), converter.clone());
                TileRecordToWriterPump::new(queue, converter, turn, &progress(), keep)
                    .submit(&writers[output])
            };
            let converted: Vec<_> = tasks.by_ref().take(OUTPUTS).map(submit).collect();
            let writes: Vec<_> = converted.into_iter().map(|rest| rest()).collect();
            writes.into_iter().for_each(|write| write.wait().unwrap());
        }
        for writer in &writers {
            writer.submit(|w| w.close().map_err(thrown)).wait().unwrap();
        }
        tags.iter()
            .map(|tags| tags.lock().unwrap().clone())
            .collect()
    }

    #[test]
    fn a_slice_has_the_changes_of_all_earlier_tasks() {
        let mut sizes_matter = Vec::new();
        for share in [[5, 10], [0, 8], [2, 13]] {
            let one_slice = with_one_thread(share, usize::MAX);
            for size in [7, 60, 250, usize::MAX] {
                let expected = with_one_thread(share, size);
                assert_eq!(expected.iter().map(Vec::len).sum::<usize>(), 300 * TILES);
                for (threads, keep) in [(1, 0), (2, 0), (3, 0), (2, 20), (3, 20), (3, 1000)] {
                    let actual = with_pumps(share, size, threads, keep);
                    assert!(actual == expected, "{share:?} {size} {threads} {keep}");
                }
                sizes_matter.push(expected != one_slice);
            }
        }
        assert!(
            sizes_matter.iter().filter(|&&matters| matters).count() > 3,
            "slices are complete before the threshold: {sizes_matter:?}"
        );
    }

    /// Clusters with the X coordinates from 0.
    fn queue(clusters: i32) -> ClusterQueue {
        let mut queue = ClusterQueue::default();
        for x in 0..clusters {
            let mut cluster = ClusterData::from_reads(Vec::new());
            cluster.set_x(x);
            queue.push(cluster);
        }
        queue
    }
    /// Returns the X coordinate. The first task waits for the end of the second one, and
    /// the task `chooses` makes the choice.
    struct Choice {
        chooses: Option<usize>,
        chosen: OnceLock<usize>,
        second: Mutex<mpsc::Receiver<()>>,
    }
    impl ClusterDataConverter<i32> for Choice {
        fn convertClusterToOutputRecord(
            &self,
            cluster: ClusterData,
            turn: &Turn,
            _: &mut dyn FnMut() -> Outcome,
        ) -> Outcome<i32> {
            if turn.task == 0 {
                self.second.lock().unwrap().recv().unwrap();
            }
            if self.chooses == Some(turn.task) {
                self.chosen.set(turn.task).unwrap();
                turn.announce();
            }
            Ok(cluster.get_x())
        }
        fn settled_by(&self) -> Option<usize> {
            self.chosen.get().copied()
        }
    }
    /// A file with a record that can change. It logs what it gets, and whether it is frozen.
    #[derive(Clone, Default)]
    struct Changing(Arc<Mutex<Vec<(i32, bool)>>>, bool);
    impl Writer<i32> for Changing {
        fn write(&mut self, record: i32) -> Result<(), WriterError> {
            self.0.lock().unwrap().push((record, self.1));
            Ok(())
        }
        fn close(&mut self) -> Result<(), WriterError> {
            Ok(())
        }
    }
    impl ConvertedClusterDataWriter<i32> for Changing {
        fn files(&self) -> &[PathBuf] {
            &[]
        }
        fn can_change(&mut self) -> bool {
            true
        }
        fn freeze(&mut self, frozen: bool) {
            self.1 = frozen;
        }
    }

    /// Counts an adapter in the second cluster, and looks at the file at the third one.
    struct Counting(Changing);
    impl ClusterDataConverter<i32> for Counting {
        fn convertClusterToOutputRecord(
            &self,
            cluster: ClusterData,
            _: &Turn,
            settle: &mut dyn FnMut() -> Outcome,
        ) -> Outcome<i32> {
            let written = self.0.0.lock().unwrap().len();
            let x = cluster.get_x();
            assert_eq!(written, [0, 0, 2, 2][x as usize], "{x}");
            if x == 1 {
                settle()?;
                assert_eq!(self.0.0.lock().unwrap().len(), 1);
            }
            Ok(x)
        }
        fn settled_by(&self) -> Option<usize> {
            None
        }
    }

    #[test]
    fn a_counted_record_is_not_kept() {
        let file = Changing::default();
        let (converter, output) = (Counting(file.clone()), file.clone());
        let mut threads = WriterThreads::new(1);
        let open = move || Ok(Box::new(output) as Box<Output<i32>>);
        let writer = threads.open(OpenWriter::new(Vec::new(), open)).unwrap();
        let turn = Turn::new(&Arc::new(ConversionOrder::default()), 0);
        let pump = TileRecordToWriterPump::new(queue(4), Arc::new(converter), turn, &progress(), 9);
        pump.submit(&writer)().wait().unwrap();
        assert_eq!(*file.0.lock().unwrap(), [0, 1, 2, 3].map(|x| (x, x > 1)));
    }

    #[test]
    fn a_kept_record_is_on_the_right_side_of_the_choice() {
        for (chooses, frozen) in [(None, true), (Some(0), false), (Some(2), true)] {
            let (ended, second) = mpsc::channel();
            let converter: SharedConverter<i32> = Arc::new(Choice {
                chooses,
                chosen: OnceLock::new(),
                second: Mutex::new(second),
            });
            // The first and the third file share a thread.
            let mut threads = WriterThreads::new(2);
            let files = [(); 3].map(|()| Changing::default());
            let writers = files.clone().map(|file| {
                let open = move || Ok(Box::new(file) as Box<Output<i32>>);
                threads.open(OpenWriter::new(Vec::new(), open)).unwrap()
            });
            let order = Arc::new(ConversionOrder::default());
            let mut converted = Vec::new();
            for (i, writer) in writers.iter().enumerate() {
                let queue = queue(if i == 1 { 4 } else { 1 });
                let (turn, converter) = (Turn::new(&order, i), converter.clone());
                let pump = TileRecordToWriterPump::new(queue, converter, turn, &progress(), 9);
                converted.push(pump.submit(writer));
            }
            let log = files[1].0.clone();
            let end = writers[1].submit(move |_| {
                assert!(log.lock().unwrap().is_empty(), "nothing is written yet");
                ended.send(()).unwrap();
                Ok(())
            });
            let rests: Vec<_> = converted.into_iter().map(|rest| rest()).collect();
            end.wait().unwrap();
            rests.into_iter().for_each(|rest| rest.wait().unwrap());
            let expected = [0, 1, 2, 3].map(|x| (x, frozen));
            assert_eq!(*files[1].0.lock().unwrap(), expected, "{chooses:?}");
        }
    }

    #[test]
    fn the_queue_returns_the_clusters_unchanged() {
        let cluster = |i: i32| {
            // The second read is absent, and one cluster has a longer first read.
            let mut first = ReadData::with_type(Some(ReadType::T));
            let length = if i == 1500 { 4 } else { 3 };
            first.set_bases(Some(vec![i as u8; length]));
            first.set_qualities(Some(vec![7; length]));
            let mut third = ReadData::with_type(Some(ReadType::B));
            third.set_bases(Some(vec![b'A', i as u8]));
            let empty = ReadData::with_type(None);
            let mut cluster = ClusterData::from_reads(vec![first, empty, third]);
            cluster.set_x(i);
            cluster.set_matched_barcode((i < 2000).then(|| "ACGT".to_owned()));
            cluster
        };
        let mut queue = ClusterQueue::default();
        (0..3000)
            .map(cluster)
            .for_each(|cluster| queue.push(cluster));
        assert_eq!(queue.blocks.len(), 5);
        let mut returned = 0;
        for (expected, actual) in (0..).map(cluster).zip(queue.into_clusters()) {
            assert_eq!(format!("{expected:?}"), format!("{actual:?}"));
            returned += 1;
        }
        assert_eq!(returned, 3000);
    }

    /// The clusters without a barcode, and 4^8 different barcodes.
    fn barcode(i: usize) -> Option<String> {
        let base = |j: usize| char::from(b"ACGT"[(i * 40503) >> (2 * j) & 3]);
        (i > 0).then(|| (0..8).map(base).collect())
    }
    fn order(clusters: impl Iterator<Item = usize>) -> Vec<Option<String>> {
        let mut groups = Groups::default();
        for i in clusters {
            groups.position(barcode(i).as_deref());
        }
        groups.ordered().into_iter().map(|group| group.0).collect()
    }

    #[test]
    fn a_repeated_barcode_can_change_the_order_of_the_groups() {
        // The orders come from a HashMap of Java 17.
        let small = [0, 8, 4, 3, 11, 2, 6, 1, 12, 9, 10, 7, 5];
        let grown = [0, 11, 12, 9, 10, 7, 8, 4, 3, 2, 6, 1, 5];
        assert_eq!(order(0..13), small.map(barcode));
        assert_eq!(order((0..13).chain([1])), grown.map(barcode));
        assert_eq!(order((0..13).chain([12, 0])), grown.map(barcode));
    }

    #[test]
    fn the_groups_have_the_order_of_a_map_that_is_asked_for_every_cluster() {
        for groups in (1..60).chain([96, 97, 98, 192, 193, 194, 384, 385, 386]) {
            let once = (0..groups).collect::<Vec<_>>();
            let twice = (0..groups).flat_map(|i| [i, i / 2]).collect();
            let again = (0..groups).chain([groups / 2]).collect();
            for clusters in [once, twice, again] {
                let mut map = StringValueMap::default();
                for &i in &clusters {
                    let key = barcode(i);
                    map.compute_if_absent(key.as_deref().map(JStr::from), |_| key.clone());
                }
                let expected: Vec<_> = map.values().cloned().collect();
                assert_eq!(order(clusters.into_iter()), expected);
            }
        }
    }

    /// The second task has more records than it may keep back.
    #[test]
    fn two_writers_with_one_file_get_the_records_in_the_order_of_the_tasks() {
        let name = format!("unsorted-{}", std::process::id());
        let path = std::env::temp_dir().join(name);
        for shared in [true, false] {
            let (mut base, _) = basecalls_converter::tests::converter(0, 2, false);
            let (ended, second) = mpsc::channel();
            // The first task has two records.
            (0..2).for_each(|_| ended.send(()).unwrap());
            base.converter = Some(Arc::new(Choice {
                chooses: None,
                chosen: OnceLock::new(),
                second: Mutex::new(second),
            }));
            let log = Changing::default();
            let mut threads = WriterThreads::new(2);
            for barcode in ["0", "1"] {
                let (path, output) = (path.clone(), log.clone());
                let files = if shared {
                    vec![path.clone()]
                } else {
                    Vec::new()
                };
                let open = move || {
                    std::fs::write(path, "")?;
                    Ok(Box::new(output) as Box<Output<i32>>)
                };
                let writer = threads.open(OpenWriter::new(files, open)).unwrap();
                base.barcodeRecordWriterMap
                    .push(Some(barcode.into()), writer);
            }
            let unsorted = UnsortedBasecallsConverter::new(base, 2, 4);
            assert_eq!(unsorted.keep, if shared { 0 } else { 4 });
            let mut groups = Groups::default();
            for (barcode, clusters) in [("0", 2), ("1", 9)] {
                let i = groups.position(Some(barcode));
                groups.groups[i].1 = queue(clusters);
            }
            let tile = unsorted.submit(groups, &Arc::default(), &mut 0).unwrap();
            unsorted.awaitTileWriting(Some(tile)).unwrap();
            let records: Vec<_> = log.0.lock().unwrap().iter().map(|&(x, _)| x).collect();
            if shared {
                assert_eq!(records, [0, 1, 0, 1, 2, 3, 4, 5, 6, 7, 8]);
            }
            assert_eq!(records.len(), 11);
        }
        std::fs::remove_file(&path).unwrap();
    }
}
