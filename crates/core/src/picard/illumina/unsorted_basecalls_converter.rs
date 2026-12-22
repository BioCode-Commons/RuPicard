//! Port of picard/illumina/UnsortedBasecallsConverter.java.
#![allow(non_snake_case)]

use super::{
    barcode_extractor::{BarcodeExtractor, MetricMap, MetricRef},
    basecalls_converter::{
        BasecallsConverter, SharedConverter, SharedPool, SharedWriter, TileProcessor, WriterMap,
    },
    parser::{
        cluster_data::ClusterData,
        read_structure::ReadStructure,
        readers::{
            bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
            cbcl_reader::CbclFailure,
        },
    },
};
use crate::picard::util::{
    thread_pool_executor_util::ThreadPoolExecutorUtil,
    thread_pool_executor_with_exceptions::{
        TaskResult, ThreadPoolExecutorWithExceptions as Executor, Thrown,
    },
};
use rupicard_jdk::java::{
    lang::{
        j_str::JStr,
        throwable::{JResult, JavaException},
    },
    util::hash_map::StringValueMap,
};
use std::{
    cell::RefCell,
    collections::VecDeque,
    ops::{Deref, DerefMut},
    path::Path,
    rc::Rc,
    sync::{Arc, mpsc},
    time::Duration,
};

fn error(class: &'static str, text: impl Into<JStr>) -> JavaException {
    JavaException {
        class,
        message: Some(text.into()),
    }
}
fn null(text: &str) -> JavaException {
    error("java.lang.NullPointerException", text)
}
fn provider_error(e: CbclFailure) -> JavaException {
    match e {
        CbclFailure::Java(e) => e,
        CbclFailure::Unsupported(e) => {
            error("java.lang.UnsupportedOperationException", e.to_string())
        }
    }
}

pub struct UnsortedBasecallsConverter<O> {
    pub base: BasecallsConverter<O>,
    numThreads: Option<i32>,
    metrics: Option<MetricMap>,
    noMatch: Option<MetricRef>,
    processed: u64,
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
type Queue = VecDeque<ClusterData>;
struct TileRecordToWriterPump<O> {
    clusterDataQueue: Queue,
    writer: SharedWriter<O>,
}
impl<O> TileRecordToWriterPump<O> {
    fn new(clusterDataQueue: Queue, writer: SharedWriter<O>) -> Self {
        Self {
            clusterDataQueue,
            writer,
        }
    }
    fn run(
        &mut self,
        converter: Option<&SharedConverter<O>>,
        processed: &mut u64,
    ) -> TaskResult<()> {
        while let Some(mut cluster) = self.clusterDataQueue.pop_front() {
            let converter=converter.ok_or_else(||Thrown::new("java.lang.NullPointerException",Some(
                r#"Cannot invoke "picard.illumina.BasecallsConverter$ClusterDataConverter.convertClusterToOutputRecord(picard.illumina.parser.ClusterData)" because "this.this$0.converter" is null"#)))?;
            let record = converter
                .borrow_mut()
                .convertClusterToOutputRecord(&mut cluster)
                .map_err(Thrown::from_java)?;
            self.writer
                .borrow_mut()
                .write(record)
                .map_err(|e| Thrown::new(e.className(), e.getMessage()))?;
            *processed = processed.wrapping_add(1);
        }
        Ok(())
    }
}
struct Group {
    key: Option<String>,
    reads: Queue,
}
struct Request {
    index: usize,
    done: mpsc::SyncSender<TaskResult<()>>,
}
impl<O> UnsortedBasecallsConverter<O> {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        basecallsDir: Option<&Path>,
        barcodesDir: Option<&Path>,
        lanes: Option<&[i32]>,
        readStructure: Option<&ReadStructure>,
        barcodeRecordWriterMap: Option<WriterMap<O>>,
        demultiplex: bool,
        firstTile: Option<i32>,
        tileLimit: Option<i32>,
        strategy: Option<Arc<Strategy>>,
        ignoreUnexpectedBarcodes: bool,
        applyEamssFiltering: bool,
        includeNonPfReads: bool,
        writerPool: Option<SharedPool>,
        barcodeExtractor: Option<Rc<BarcodeExtractor>>,
        numThreads: Option<i32>,
    ) -> JResult<Self> {
        let base = BasecallsConverter::new(
            basecallsDir,
            barcodesDir,
            lanes,
            readStructure,
            barcodeRecordWriterMap,
            demultiplex,
            firstTile,
            tileLimit,
            strategy,
            ignoreUnexpectedBarcodes,
            applyEamssFiltering,
            includeNonPfReads,
            writerPool,
            barcodeExtractor,
        )?;
        let (metrics, noMatch) = if let Some(extractor) = &base.barcodeExtractor {
            let mut copies = MetricMap::new();
            for (key, m) in extractor.getMetrics().borrow().entrySet() {
                let m=m.ok_or_else(||null(r#"Cannot invoke "picard.illumina.BarcodeMetric.copy()" because the return value of "java.util.Map.get(Object)" is null"#))?;
                copies.put(key, Some(Rc::new(RefCell::new(m.borrow().copy()))));
            }
            let nm = Rc::new(RefCell::new(extractor.getNoMatchMetric().borrow().copy()));
            (Some(copies), Some(nm))
        } else {
            (None, None)
        };
        Ok(Self {
            base,
            numThreads,
            metrics,
            noMatch,
            processed: 0,
        })
    }

    /// Queue one job per key. The converter and writer may share Rc-backed
    /// buffers, so perform their callbacks on the owning thread. Return the
    /// result to the submitting worker for the executor's exception handling.
    fn dispatch(&mut self, executor: &Executor, groups: &mut StringValueMap<Group>) -> JResult<()> {
        let (tx, rx) = mpsc::channel::<Request>();
        let mut pumps = Vec::with_capacity(groups.len());
        let mut scheduling = Ok(());
        groups.for_each_value_mut(|group|{
            if scheduling.is_err(){return;}
            let Some(map)=&self.base.barcodeRecordWriterMap else{
                scheduling=Err(null(r#"Cannot invoke "java.util.Map.get(Object)" because "this.barcodeRecordWriterMap" is null"#));
                return;
            };
            let writer=map.borrow().iter().find(|(key,_)|*key==group.key).and_then(|(_,writer)|writer.clone());
            if let Some(writer)=writer{
                let index=pumps.len();
                pumps.push(TileRecordToWriterPump::new(std::mem::take(&mut group.reads),writer));
                let tx=tx.clone();
                scheduling=executor.submit(Some(Box::new(move||{
                    let (done,reply)=mpsc::sync_channel(1);
                    let disconnected=||Thrown::new("java.lang.InterruptedException",None);
                    tx.send(Request{index,done}).map_err(|_|disconnected())?;
                    drop(tx);
                    reply.recv().map_err(|_|disconnected())?
                }))).map(|_|());
            }else if !self.base.ignoreUnexpectedBarcodes{
                let value=group.key.as_deref().unwrap_or("null");
                scheduling=Err(error("picard.PicardException",format!(
                    "Read records with barcode {value}, but this barcode was not expected.  (Is it referenced in the parameters file?)")));
            }
        });
        drop(tx);
        for request in rx {
            let reply = pumps[request.index].run(self.base.converter.as_ref(), &mut self.processed);
            let _ = request.done.send(reply);
        }
        scheduling
    }

    fn awaitTileWriting(&self, worker: Option<&Executor>) -> JResult<()> {
        if let Some(tileWriter) = worker {
            tileWriter.shutdown();
            ThreadPoolExecutorUtil::awaitThreadPoolTermination(
                Some("Writing executor"),
                Some(tileWriter),
                Some(Duration::from_secs(300)),
            )?;
            if tileWriter.hasError() {
                self.base
                    .interruptAndShutdownExecutors(Some(&[Some(tileWriter)]))?;
            }
            tileWriter.cleanUp();
        }
        Ok(())
    }
}
impl<O> TileProcessor for UnsortedBasecallsConverter<O> {
    fn processTilesAndWritePerSampleOutputs(
        &mut self,
        _barcodes: Option<&[Option<String>]>,
    ) -> JResult<()> {
        for lane in 0..self.base.laneFactories.len() {
            let mut writer = None;
            for idx in 0..self.base.tiles.len() {
                self.awaitTileWriting(writer.as_ref())?;
                let tile = Some(self.base.tiles[idx]);
                let f = &self.base.laneFactories[lane];
                if !f.getAvailableTiles().contains(&tile) {
                    continue;
                }
                let mut data = f.makeDataProviderForTile(&tile).map_err(provider_error)?;
                let mut reads = Queue::new();
                while data.hasNext().map_err(provider_error)? {
                    let cluster = data.next().map_err(provider_error)?.ok_or(JavaException {
                        class: "java.lang.NullPointerException",
                        message: None,
                    })?;
                    if self.base.includeNonPfReads || cluster.is_pf().ok_or_else(||null(r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#))?{
                        reads.push_back(cluster);
                    }
                }
                data.close()?;
                drop(data);
                let mut groups = StringValueMap::default();
                // forEachOrdered observes encounter order for all mutations.
                for mut cluster in reads {
                    let key = self.base.maybeDemultiplex(
                        Some(&mut cluster),
                        self.metrics.as_ref(),
                        self.noMatch.as_ref(),
                        Some(f.getOutputReadStructure()),
                    )?;
                    let jkey = key.as_deref().map(JStr::from);
                    groups
                        .compute_if_absent(jkey, |_| Group {
                            key,
                            reads: Queue::new(),
                        })
                        .reads
                        .push_back(cluster);
                }
                let threads=self.numThreads.ok_or_else(||null(r#"Cannot invoke "java.lang.Integer.intValue()" because "this.numThreads" is null"#))?;
                let pool = Executor::new(threads)?;
                self.dispatch(&pool, &mut groups)?;
                writer = Some(pool);
            }
            self.awaitTileWriting(writer.as_ref())?;
        }
        self.base
            .updateMetrics(self.metrics.as_ref(), self.noMatch.as_ref())?;
        self.base.closeWriters().map_err(|e| JavaException {
            class: e.className(),
            message: e.getMessage().map(JStr::from),
        })
    }
}
