//! Native PF-failure summary and optional per-read metrics for one Illumina lane.
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    illumina::parser::{
        illumina_data_provider_factory::{IlluminaDataProviderFactory, Provider},
        illumina_data_type::IlluminaDataType as Data,
        read_data::{ReadData, SharedBytes},
        read_structure::ReadStructure,
        readers::{
            bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
            cbcl_reader::CbclFailure,
        },
    },
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricField, MetricsFile},
    util::{FormatValue as Value, IOUtil},
};
use rupicard_jdk::java::{
    io::file::file_name,
    lang::throwable::{JResult, JavaException},
    util::random::Random,
};
use std::{
    path::Path,
    sync::{
        Arc,
        atomic::{AtomicI64, Ordering},
    },
    time::{SystemTime, UNIX_EPOCH},
};

fn error(class: &'static str, msg: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(msg.into().into()),
    }
}
fn npe(s: &str) -> JavaException {
    error("java.lang.NullPointerException", s)
}
fn cbcl(e: CbclFailure) -> JavaException {
    match e {
        CbclFailure::Java(e) => e,
        CbclFailure::Unsupported(e) => {
            error("java.lang.UnsupportedOperationException", e.to_string())
        }
    }
}
// JDK 17 Random() combines a per-construction seed uniquifier with the clock.
// There is a separate generator for every extractor, including P=0 and P=1.
fn random() -> Random {
    static SEED: AtomicI64 = AtomicI64::new(8682522807148012);
    let mut old = SEED.load(Ordering::Relaxed);
    loop {
        let next = old.wrapping_mul(1181783497276652981);
        match SEED.compare_exchange_weak(old, next, Ordering::Relaxed, Ordering::Relaxed) {
            Ok(_) => {
                return Random::new(
                    next ^ (SystemTime::now()
                        .duration_since(UNIX_EPOCH)
                        .unwrap_or_default()
                        .as_nanos() as i64),
                );
            }
            Err(value) => old = value,
        }
    }
}

pub struct CollectHiSeqXPfFailMetrics {
    pub BASECALLS_DIR: String,
    pub OUTPUT: String,
    pub PROB_EXPLICIT_READS: f64,
    pub LANE: Option<i32>,
    pub NUM_PROCESSORS: i32,
    pub N_CYCLES: i32,
    pub headers: MetricsFile<i32>,
    tiles: Vec<(PFFailSummaryMetric, Vec<PFFailDetailedMetric>)>,
}
impl Default for CollectHiSeqXPfFailMetrics {
    fn default() -> Self {
        Self {
            BASECALLS_DIR: String::new(),
            OUTPUT: String::new(),
            PROB_EXPLICIT_READS: 0.0,
            LANE: None,
            NUM_PROCESSORS: 1,
            N_CYCLES: 24,
            headers: MetricsFile::new(),
            tiles: Vec::new(),
        }
    }
}
impl CollectHiSeqXPfFailMetrics {
    pub const detailedMetricsExtension: &'static str = ".pffail_detailed_metrics";
    pub const summaryMetricsExtension: &'static str = ".pffail_summary_metrics";
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let mut errors = Vec::new();
        if self.N_CYCLES < 0 {
            errors.push("Number of Cycles to look at must be greater than 0".to_owned());
        }
        // Keep the Java comparisons. Both are false for NaN.
        if self.PROB_EXPLICIT_READS > 1.0 || self.PROB_EXPLICIT_READS < 0.0 {
            errors.push(
                "PROB_EXPLICIT_READS must be a probability, i.e., 0 <= PROB_EXPLICIT_READS <= 1"
                    .to_owned(),
            )
        }
        (!errors.is_empty()).then_some(errors)
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        // READ_STRUCTURE is initialized before argument parsing in the original.
        let read = ReadStructure::parse(Some("24T"))?;
        let lane = self.LANE.ok_or_else(|| {
            npe(r#"Cannot invoke "java.lang.Integer.intValue()" because "this.LANE" is null"#)
        })?;
        let requests = [
            Some(Data::BaseCalls),
            Some(Data::PF),
            Some(Data::QualityScores),
            Some(Data::Position),
        ];
        let factory = IlluminaDataProviderFactory::new(
            Some(Path::new(&file_name(&self.BASECALLS_DIR))),
            lane,
            Some(&read),
            Some(Arc::new(Strategy::new(
                Strategy::ILLUMINA_ALLEGED_MINIMUM_QUALITY,
            ))),
            Some(&requests),
        )?;
        // File(String) normalizes separators before Picard appends the suffix.
        let output = file_name(&self.OUTPUT);
        let summary = format!("{output}{}", Self::summaryMetricsExtension);
        let detailed = format!("{output}{}", Self::detailedMetricsExtension);
        IOUtil::assertFileIsWritable(&summary).map_err(|e| error(e.className(), e.getMessage()))?;
        if self.PROB_EXPLICIT_READS != 0.0 {
            IOUtil::assertFileIsWritable(&detailed)
                .map_err(|e| error(e.className(), e.getMessage()))?;
        }
        let count = if self.NUM_PROCESSORS > 0 {
            self.NUM_PROCESSORS
        } else {
            (std::thread::available_parallelism().map_or(1, usize::from) as i32)
                .wrapping_add(self.NUM_PROCESSORS)
        };
        if count <= 0 {
            return Err(JavaException {
                class: "java.lang.IllegalArgumentException",
                message: None,
            }
            .into());
        }
        let mut slots: Vec<_> = factory
            .getAvailableTiles()
            .iter()
            .map(|t| {
                (
                    PFFailSummaryMetric::new(t.map(|n| n.to_string())),
                    Vec::new(),
                )
            })
            .collect();
        // Java inserts a tile into both maps before constructing its extractor.
        // If construction fails, a subsequent doWork still sees that empty tile
        // and the previously initialized prefix in their original positions.
        let mut initialized = 0;
        let outcome = (|| -> NativeResult<i32> {
            let mut jobs = Vec::with_capacity(slots.len());
            for (tile, (s, d)) in factory.getAvailableTiles().iter().zip(&mut slots) {
                initialized += 1;
                jobs.push(PerTilePFMetricsExtractor::new(
                    tile,
                    s,
                    d,
                    &factory,
                    self.PROB_EXPLICIT_READS,
                )?);
            }
            for group in jobs.chunks_mut(count as usize) {
                if group.len() == 1 {
                    group[0].run()
                } else if PerTilePFMetricsExtractor::run_group(group).is_err() {
                    return Ok(2);
                }
            }
            let mut failed = false;
            for job in &jobs {
                if let Some(e) = job.getException() {
                    eprintln!("{e}");
                    failed = true;
                }
            }
            Ok(if failed { 4 } else { 0 })
        })();
        // LinkedHashMap replaces an existing tile without moving its first slot.
        for pair in slots.into_iter().take(initialized) {
            if let Some(old) = self.tiles.iter_mut().find(|p| p.0.TILE == pair.0.TILE) {
                *old = pair
            } else {
                self.tiles.push(pair)
            }
        }
        let status = outcome?;
        if status != 0 {
            return Ok(status);
        }
        let metrics = || {
            let mut out = MetricsFile::<i32>::new();
            for h in self.headers.getHeaders() {
                out.addHeader(h.clone());
            }
            out
        };
        let mut details = metrics();
        for (_, rows) in &self.tiles {
            for row in rows {
                details.addMetric(row.row());
            }
        }
        if self.PROB_EXPLICIT_READS > 0.0 {
            details.writeFile(&detailed)?
        }
        let mut total = PFFailSummaryMetric::new(Some("All".into()));
        for (s, _) in &self.tiles {
            total.merge(s)
        }
        total.calculateDerivedFields();
        let mut report = metrics();
        report.addMetric(total.row());
        for (s, _) in &mut self.tiles {
            s.calculateDerivedFields();
            report.addMetric(s.row());
        }
        report.writeFile(&summary)?;
        Ok(0)
    }
    pub fn countEquals(array: Option<&[u8]>, toCount: i8) -> JResult<i32> {
        Ok(array
            .ok_or_else(|| npe(r#"Cannot read the array length because "<local3>" is null"#))?
            .iter()
            .filter(|&&x| x as i8 == toCount)
            .count() as i32)
    }
    pub fn countGreaterThan(array: Option<&[u8]>, threshold: i8) -> JResult<i32> {
        Ok(array
            .ok_or_else(|| npe(r#"Cannot read the array length because "<local3>" is null"#))?
            .iter()
            .filter(|&&x| x as i8 > threshold)
            .count() as i32)
    }
}

pub struct PerTilePFMetricsExtractor<'a> {
    tile: i32,
    summaryMetric: &'a mut PFFailSummaryMetric,
    detailedMetrics: &'a mut Vec<PFFailDetailedMetric>,
    exception: Option<JavaException>,
    provider: Provider<'a>,
    pWriteDetailed: f64,
    random: Random,
}
impl<'a> PerTilePFMetricsExtractor<'a> {
    pub fn new(
        tile: &'a Option<i32>,
        summaryMetric: &'a mut PFFailSummaryMetric,
        detailedMetrics: &'a mut Vec<PFFailDetailedMetric>,
        factory: &'a IlluminaDataProviderFactory,
        pWriteDetailed: f64,
    ) -> JResult<Self> {
        let random = random();
        let provider = factory.makeDataProviderForTile(tile).map_err(cbcl)?;
        Ok(Self {
            tile: tile.ok_or_else(|| npe("tile"))?,
            summaryMetric,
            detailedMetrics,
            exception: None,
            provider,
            pWriteDetailed,
            random,
        })
    }
    pub fn getException(&self) -> Option<&JavaException> {
        self.exception.as_ref()
    }
    pub fn run(&mut self) {
        let mut totals = PFFailSummaryMetric::empty();
        let details = &mut *self.detailedMetrics;
        let tile = self.tile;
        let mut random = self.random.clone();
        let probability = self.pWriteDetailed;
        let result = Self::read(&mut self.provider, &mut totals, |x, y, b, q| {
            let c = ReadClassifier::from_arrays(b, q);
            Some(tally(
                details,
                tile,
                x,
                y,
                c,
                random.nextDouble() < probability,
            ))
        });
        self.random = random;
        self.summaryMetric.merge(&totals);
        if let Err(e) = result {
            self.exception = Some(e)
        }
        let _ = self.provider.close();
    }

    // The provider keeps non-Send handles to the factory's shared parser state.
    // Keep these handles on their creating thread. Only owned copies of the failed
    // records cross the bounded queue, with one RNG and one result list per tile.
    fn run_group(group: &mut [Self]) -> std::io::Result<()> {
        use std::sync::mpsc::sync_channel;
        std::thread::scope(|scope| {
            let mut workers = Vec::with_capacity(group.len());
            for job in group.iter() {
                let (tx, rx) = sync_channel::<Vec<FailedRead>>(2);
                let tile = job.tile;
                let probability = job.pWriteDetailed;
                let mut random = job.random.clone();
                let task = std::thread::Builder::new().spawn_scoped(scope, move || {
                    let mut details = Vec::new();
                    let mut summary = PFFailSummaryMetric::empty();
                    for block in rx {
                        for r in block {
                            let c = ReadClassifier::from_arrays(&r.bases, &r.qualities);
                            let class = tally(
                                &mut details,
                                tile,
                                r.x,
                                r.y,
                                c,
                                random.nextDouble() < probability,
                            );
                            increment(&mut summary, class);
                        }
                    }
                    (summary, details, random)
                })?;
                workers.push((tx, task));
            }
            for (job, (tx, _)) in group.iter_mut().zip(&workers) {
                let mut block = Vec::with_capacity(256);
                let result = Self::read(&mut job.provider, job.summaryMetric, |x, y, b, q| {
                    block.push(FailedRead {
                        x,
                        y,
                        bases: b.to_vec(),
                        qualities: q.to_vec(),
                    });
                    if block.len() == 256 {
                        let _ = tx.send(std::mem::replace(&mut block, Vec::with_capacity(256)));
                    }
                    None
                });
                if !block.is_empty() {
                    let _ = tx.send(block);
                }
                if let Err(e) = result {
                    job.exception = Some(e)
                }
                let _ = job.provider.close();
            }
            for (job, (tx, task)) in group.iter_mut().zip(workers) {
                drop(tx);
                if let Ok((summary, mut rows, random)) = task.join() {
                    job.summaryMetric.merge(&summary);
                    job.detailedMetrics.append(&mut rows);
                    job.random = random;
                }
            }
            Ok(())
        })
    }
    fn read(
        provider: &mut Provider<'_>,
        m: &mut PFFailSummaryMetric,
        mut classify: impl FnMut(i32, i32, &[u8], &[u8]) -> Option<PfFailReason>,
    ) -> JResult<()> {
        while provider.hasNext().map_err(cbcl)? {
            let c = provider.next().map_err(cbcl)?;
            m.READS = m.READS.wrapping_add(1);
            let c=c.ok_or_else(||npe(r#"Cannot invoke "picard.illumina.parser.ClusterData.isPf()" because "cluster" is null"#))?;
            let pf=c.is_pf().ok_or_else(||npe(r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#))?;
            if !pf {
                m.PF_FAIL_READS = m.PF_FAIL_READS.wrapping_add(1);
                let read = c.get_read(0)?;
                let (bases, qualities) =
                    ReadClassifier::arrays(read.as_ref().map(|x| x.borrow()).as_deref())?;
                if let Some(reason) =
                    classify(c.get_x(), c.get_y(), bases.borrow(), qualities.borrow())
                {
                    increment(m, reason);
                }
            }
        }
        Ok(())
    }
}
struct FailedRead {
    x: i32,
    y: i32,
    bases: Vec<u8>,
    qualities: Vec<u8>,
}
fn tally(
    rows: &mut Vec<PFFailDetailedMetric>,
    tile: i32,
    x: i32,
    y: i32,
    c: ReadClassifier,
    write: bool,
) -> PfFailReason {
    if write {
        rows.push(PFFailDetailedMetric::new(
            Some(tile),
            x,
            y,
            c.numNs,
            c.numQGtTwo,
            Some(c.failClass),
        ))
    }
    c.failClass
}
fn increment(m: &mut PFFailSummaryMetric, class: PfFailReason) {
    let count = match class {
        PfFailReason::EMPTY => &mut m.PF_FAIL_EMPTY,
        PfFailReason::MISALIGNED => &mut m.PF_FAIL_MISALIGNED,
        PfFailReason::POLYCLONAL => &mut m.PF_FAIL_POLYCLONAL,
        PfFailReason::UNKNOWN => &mut m.PF_FAIL_UNKNOWN,
    };
    *count = count.wrapping_add(1)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PfFailReason {
    EMPTY,
    POLYCLONAL,
    MISALIGNED,
    UNKNOWN,
}
#[derive(Debug, Clone, Copy)]
pub struct ReadClassifier {
    pub numNs: i32,
    pub numQGtTwo: i32,
    pub failClass: PfFailReason,
}
impl ReadClassifier {
    pub fn new(read: Option<&ReadData>) -> JResult<Self> {
        let (bases, qualities) = Self::arrays(read)?;
        Ok(Self::from_arrays(bases.borrow(), qualities.borrow()))
    }
    fn arrays(read: Option<&ReadData>) -> JResult<(SharedBytes, SharedBytes)> {
        let read=read.ok_or_else(||npe(r#"Cannot invoke "picard.illumina.parser.ReadData.getBases()" because "read" is null"#))?;
        let bases=read.get_bases().ok_or_else(||npe(r#"Cannot read the array length because the return value of "picard.illumina.parser.ReadData.getBases()" is null"#))?;
        let qualities = read
            .get_qualities()
            .ok_or_else(|| npe(r#"Cannot read the array length because "<local3>" is null"#))?;
        Ok((bases, qualities))
    }
    fn from_arrays(bases: &[u8], qualities: &[u8]) -> Self {
        let length = bases.len() as i32;
        let numNs = CollectHiSeqXPfFailMetrics::countEquals(Some(bases), b'.' as i8)
            .expect("present bases");
        let numQGtTwo = CollectHiSeqXPfFailMetrics::countGreaterThan(Some(qualities), 2)
            .expect("present qualities");
        let failClass = if numNs >= length - 1 {
            PfFailReason::MISALIGNED
        } else if numNs <= 1 && numQGtTwo <= length / 3 {
            PfFailReason::EMPTY
        } else if numNs <= 1 && numQGtTwo >= length / 2 {
            PfFailReason::POLYCLONAL
        } else {
            PfFailReason::UNKNOWN
        };
        Self {
            numNs,
            numQGtTwo,
            failClass,
        }
    }
}
#[derive(Default, Debug, Clone)]
pub struct PFFailDetailedMetric {
    pub TILE: Option<i32>,
    pub X: i32,
    pub Y: i32,
    pub NUM_N: i32,
    pub NUM_Q_GT_TWO: i32,
    pub CLASSIFICATION: Option<PfFailReason>,
}
impl PFFailDetailedMetric {
    pub fn new(
        TILE: Option<i32>,
        x: i32,
        y: i32,
        NUM_N: i32,
        NUM_Q_GT_TWO: i32,
        CLASSIFICATION: Option<PfFailReason>,
    ) -> Self {
        Self {
            TILE,
            X: x,
            Y: y,
            NUM_N,
            NUM_Q_GT_TWO,
            CLASSIFICATION,
        }
    }
    pub fn empty() -> Self {
        Self::default()
    }
    fn row(&self) -> MetricBase {
        MetricBase::withFields(
            "picard.illumina.quality.CollectHiSeqXPfFailMetrics$PFFailDetailedMetric",
            [
                MetricField::new("TILE", self.TILE.map_or(Value::Null, Value::Int)),
                MetricField::new("X", Value::Int(self.X)),
                MetricField::new("Y", Value::Int(self.Y)),
                MetricField::new("NUM_N", Value::Int(self.NUM_N)),
                MetricField::new("NUM_Q_GT_TWO", Value::Int(self.NUM_Q_GT_TWO)),
                MetricField::new(
                    "CLASSIFICATION",
                    self.CLASSIFICATION
                        .map_or(Value::Null, |v| Value::Enum(format!("{v:?}"))),
                ),
            ],
        )
    }
}
#[derive(Default, Debug, Clone)]
pub struct PFFailSummaryMetric {
    pub TILE: Option<String>,
    pub READS: i32,
    pub PF_FAIL_READS: i32,
    pub PCT_PF_FAIL_READS: f64,
    pub PF_FAIL_EMPTY: i32,
    pub PCT_PF_FAIL_EMPTY: f64,
    pub PF_FAIL_POLYCLONAL: i32,
    pub PCT_PF_FAIL_POLYCLONAL: f64,
    pub PF_FAIL_MISALIGNED: i32,
    pub PCT_PF_FAIL_MISALIGNED: f64,
    pub PF_FAIL_UNKNOWN: i32,
    pub PCT_PF_FAIL_UNKNOWN: f64,
}
impl PFFailSummaryMetric {
    pub fn new(tile: Option<String>) -> Self {
        Self {
            TILE: tile,
            ..Self::default()
        }
    }
    pub fn empty() -> Self {
        Self::default()
    }
    pub fn merge(&mut self, metric: &Self) {
        self.READS = self.READS.wrapping_add(metric.READS);
        self.PF_FAIL_READS = self.PF_FAIL_READS.wrapping_add(metric.PF_FAIL_READS);
        self.PF_FAIL_EMPTY = self.PF_FAIL_EMPTY.wrapping_add(metric.PF_FAIL_EMPTY);
        self.PF_FAIL_MISALIGNED = self
            .PF_FAIL_MISALIGNED
            .wrapping_add(metric.PF_FAIL_MISALIGNED);
        self.PF_FAIL_POLYCLONAL = self
            .PF_FAIL_POLYCLONAL
            .wrapping_add(metric.PF_FAIL_POLYCLONAL);
        self.PF_FAIL_UNKNOWN = self.PF_FAIL_UNKNOWN.wrapping_add(metric.PF_FAIL_UNKNOWN);
    }
    pub fn calculateDerivedFields(&mut self) {
        if self.READS != 0 {
            let denom = self.READS as f64;
            self.PCT_PF_FAIL_READS = self.PF_FAIL_READS as f64 / denom;
            self.PCT_PF_FAIL_EMPTY = self.PF_FAIL_EMPTY as f64 / denom;
            self.PCT_PF_FAIL_MISALIGNED = self.PF_FAIL_MISALIGNED as f64 / denom;
            self.PCT_PF_FAIL_POLYCLONAL = self.PF_FAIL_POLYCLONAL as f64 / denom;
            self.PCT_PF_FAIL_UNKNOWN = self.PF_FAIL_UNKNOWN as f64 / denom;
        }
    }
    fn row(&self) -> MetricBase {
        MetricBase::withFields(
            "picard.illumina.quality.CollectHiSeqXPfFailMetrics$PFFailSummaryMetric",
            [
                MetricField::new("TILE", self.TILE.clone().map_or(Value::Null, Value::String)),
                MetricField::new("READS", Value::Int(self.READS)),
                MetricField::new("PF_FAIL_READS", Value::Int(self.PF_FAIL_READS)),
                MetricField::new("PCT_PF_FAIL_READS", Value::Double(self.PCT_PF_FAIL_READS)),
                MetricField::new("PF_FAIL_EMPTY", Value::Int(self.PF_FAIL_EMPTY)),
                MetricField::new("PCT_PF_FAIL_EMPTY", Value::Double(self.PCT_PF_FAIL_EMPTY)),
                MetricField::new("PF_FAIL_POLYCLONAL", Value::Int(self.PF_FAIL_POLYCLONAL)),
                MetricField::new(
                    "PCT_PF_FAIL_POLYCLONAL",
                    Value::Double(self.PCT_PF_FAIL_POLYCLONAL),
                ),
                MetricField::new("PF_FAIL_MISALIGNED", Value::Int(self.PF_FAIL_MISALIGNED)),
                MetricField::new(
                    "PCT_PF_FAIL_MISALIGNED",
                    Value::Double(self.PCT_PF_FAIL_MISALIGNED),
                ),
                MetricField::new("PF_FAIL_UNKNOWN", Value::Int(self.PF_FAIL_UNKNOWN)),
                MetricField::new(
                    "PCT_PF_FAIL_UNKNOWN",
                    Value::Double(self.PCT_PF_FAIL_UNKNOWN),
                ),
            ],
        )
    }
}
