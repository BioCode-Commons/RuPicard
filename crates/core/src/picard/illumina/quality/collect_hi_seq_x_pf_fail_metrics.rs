//! Native PF-failure summary and optional per-read metrics for one Illumina lane.
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case, non_upper_case_globals)]
use crate::helpers::{
    exceptions::{self, Outcome, error, null},
    lifecycle, open_files,
    uncaught::describe,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    illumina::{
        extract_illumina_barcodes::for_each_tile,
        parser::{
            illumina_data_provider_factory::IlluminaDataProviderFactory,
            illumina_data_type::IlluminaDataType as Data, read_data::ReadData,
            read_structure::ReadStructure,
            readers::bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy as Strategy,
        },
    },
};
use ruhtsjdk::htsjdk::samtools::util::parallelism::java_processors;
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricField, MetricsFile},
    util::{FormatValue as Value, IOUtil, Log},
};
use rupicard_jdk::java::{
    lang::throwable::{JResult, ThrowableRef},
    util::random::Random,
};
use std::{
    hash::{BuildHasher, RandomState},
    path::Path,
    sync::Arc,
    time::SystemTime,
};

/// `new Random()`, which has another seed in each run and for each extractor.
fn random() -> Random {
    let seed = RandomState::new().hash_one((SystemTime::now(), std::process::id()));
    Random::new(seed as i64)
}

fn log() -> Log {
    lifecycle::log("CollectHiSeqXPfFailMetrics")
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
    // Equivalence: EQP-TILE-JOBS
    pub fn doWork(&mut self) -> NativeResult<i32> {
        // READ_STRUCTURE is initialized before argument parsing in the original.
        let read = ReadStructure::parse(Some("24T"))?;
        let lane = self.LANE.ok_or_else(|| {
            null(r#"Cannot invoke "java.lang.Integer.intValue()" because "this.LANE" is null"#)
        })?;
        let requests = [
            Some(Data::BaseCalls),
            Some(Data::PF),
            Some(Data::QualityScores),
            Some(Data::Position),
        ];
        let factory = IlluminaDataProviderFactory::new(
            Some(Path::new(&self.BASECALLS_DIR)),
            lane,
            Some(&read),
            Some(Arc::new(Strategy::new(
                Strategy::ILLUMINA_ALLEGED_MINIMUM_QUALITY,
            ))),
            Some(&requests),
        )?;
        let summary = format!("{}{}", self.OUTPUT, Self::summaryMetricsExtension);
        let detailed = format!("{}{}", self.OUTPUT, Self::detailedMetricsExtension);
        IOUtil::assertFileIsWritable(&summary).map_err(|e| error(e.className(), e.getMessage()))?;
        if self.PROB_EXPLICIT_READS != 0.0 {
            IOUtil::assertFileIsWritable(&detailed)
                .map_err(|e| error(e.className(), e.getMessage()))?;
        }
        let count = if self.NUM_PROCESSORS > 0 {
            self.NUM_PROCESSORS
        } else {
            (java_processors() as i32).wrapping_add(self.NUM_PROCESSORS)
        };
        log().info([format!(
            "Processing with {count} PerTilePFMetricsExtractor(s)."
        )]);
        if count <= 0 {
            return Err(exceptions::without_message("java.lang.IllegalArgumentException").into());
        }
        let empty = |tile: Option<i32>| {
            (
                PFFailSummaryMetric::new(tile.map(|n| n.to_string())),
                Vec::new(),
            )
        };
        let mut slots: Vec<_> = factory
            .getAvailableTiles()
            .iter()
            .copied()
            .map(empty)
            .collect();
        let tiles = factory.getAvailableTiles().iter();
        let mut jobs: Vec<_> = tiles
            .zip(&mut slots)
            .map(|(&tile, (summary, details))| {
                let p = self.PROB_EXPLICIT_READS;
                PerTilePFMetricsExtractor::new(tile, summary, details, &factory, p)
            })
            .collect::<JResult<_>>()?;
        let workers = open_files::workers(count as usize, factory.openFiles()?);
        let results = for_each_tile(&mut jobs, workers, |job| {
            job.run();
            Ok(())
        });
        for (job, result) in jobs.iter_mut().zip(results) {
            if let Err(e) = result {
                job.fail(e);
            }
        }
        let unopened = jobs
            .iter_mut()
            .enumerate()
            .find_map(|(i, job)| job.unopened.take().map(|error| (i, error)));
        let failed = jobs.iter().any(|job| job.exception.is_some());
        drop(jobs);
        // Picard installs empty entries through the failing tile before it
        // starts any worker. A reused command still sees those entries.
        if let Some((i, _)) = unopened {
            slots.truncate(i + 1);
            for (slot, &tile) in slots.iter_mut().zip(factory.getAvailableTiles()) {
                *slot = empty(tile);
            }
        }
        // LinkedHashMap replaces an existing tile without moving its first slot.
        for pair in slots {
            if let Some(old) = self.tiles.iter_mut().find(|p| p.0.TILE == pair.0.TILE) {
                *old = pair
            } else {
                self.tiles.push(pair)
            }
        }
        if let Some((_, error)) = unopened {
            return Err(error.into());
        }
        log().info([format!(
            "Processed {} tiles.",
            factory.getAvailableTiles().len()
        )]);
        if failed {
            log().error(["Abandoning metrics calculation because one or more PerTilePFMetricsExtractors failed."]);
            return Ok(4);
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
            details
                .writeFile(&detailed)
                .map_err(|e| exceptions::metrics_file(&detailed, e))?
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
        report
            .writeFile(&summary)
            .map_err(|e| exceptions::metrics_file(&summary, e))?;
        Ok(0)
    }
    pub fn countEquals(array: Option<&[u8]>, toCount: i8) -> JResult<i32> {
        Ok(array
            .ok_or_else(|| null(r#"Cannot read the array length because "<local3>" is null"#))?
            .iter()
            .filter(|&&x| x as i8 == toCount)
            .count() as i32)
    }
    pub fn countGreaterThan(array: Option<&[u8]>, threshold: i8) -> JResult<i32> {
        Ok(array
            .ok_or_else(|| null(r#"Cannot read the array length because "<local3>" is null"#))?
            .iter()
            .filter(|&&x| x as i8 > threshold)
            .count() as i32)
    }
}

pub struct PerTilePFMetricsExtractor<'a> {
    tile: i32,
    summaryMetric: &'a mut PFFailSummaryMetric,
    detailedMetrics: &'a mut Vec<PFFailDetailedMetric>,
    factory: &'a IlluminaDataProviderFactory,
    exception: Option<ThrowableRef>,
    /// The failure to open the tile's files.
    unopened: Option<ThrowableRef>,
    pWriteDetailed: f64,
    random: Random,
}
impl<'a> PerTilePFMetricsExtractor<'a> {
    pub fn new(
        tile: Option<i32>,
        summaryMetric: &'a mut PFFailSummaryMetric,
        detailedMetrics: &'a mut Vec<PFFailDetailedMetric>,
        factory: &'a IlluminaDataProviderFactory,
        pWriteDetailed: f64,
    ) -> JResult<Self> {
        Ok(Self {
            tile: tile.ok_or_else(|| null("tile"))?,
            summaryMetric,
            detailedMetrics,
            factory,
            exception: None,
            unopened: None,
            pWriteDetailed,
            random: random(),
        })
    }
    pub fn getException(&self) -> Option<&ThrowableRef> {
        self.exception.as_ref()
    }
    // The provider holds readers that cannot change threads, so each worker
    // opens the tiles that it processes.
    pub fn run(&mut self) {
        let mut provider = match self.factory.makeDataProviderForTile(Some(self.tile)) {
            Ok(provider) => provider,
            Err(e) => {
                self.unopened = Some(e);
                return;
            }
        };
        log().info([format!("Extracting PF metrics for tile {}", self.tile)]);
        let result = (|| -> Outcome {
            let summary = &mut *self.summaryMetric;
            while provider.hasNext()? {
                let c = provider.next()?;
                summary.READS = summary.READS.wrapping_add(1);
                let pf=c.is_pf().ok_or_else(||null(r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#))?;
                if !pf {
                    summary.PF_FAIL_READS = summary.PF_FAIL_READS.wrapping_add(1);
                    let class = ReadClassifier::new(c.get_read(0)?)?;
                    if self.random.nextDouble() < self.pWriteDetailed {
                        self.detailedMetrics.push(PFFailDetailedMetric::new(
                            Some(self.tile),
                            c.get_x(),
                            c.get_y(),
                            class.numNs,
                            class.numQGtTwo,
                            Some(class.failClass),
                        ));
                    }
                    increment(summary, class.failClass);
                }
            }
            Ok(())
        })();
        if let Err(e) = result {
            self.fail(e);
        }
        let _ = provider.close();
    }
    /// The catch clause of `run`. An `Error` is no `Exception`: it stays in a `Future` that Picard
    /// never asks, so the command ends as if the tile were complete.
    fn fail(&mut self, e: ThrowableRef) {
        if exceptions::is_instance(&e, "java.lang.Error") {
            log().warn([format!("Tile {} could not be read to its end: {}. As in Picard, the metrics are written without the rest of it.", self.tile, describe(&e))]);
            return;
        }
        log().errorWithThrowable(
            &describe(&e),
            [format!("Error processing tile {}", self.tile)],
        );
        self.exception = Some(e);
    }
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
    pub fn new(read: &ReadData) -> JResult<Self> {
        let bases=read.get_bases().ok_or_else(||null(r#"Cannot read the array length because the return value of "picard.illumina.parser.ReadData.getBases()" is null"#))?;
        let qualities = read
            .get_qualities()
            .ok_or_else(|| null(r#"Cannot read the array length because "<local3>" is null"#))?;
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
        Ok(Self {
            numNs,
            numQGtTwo,
            failClass,
        })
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

#[test]
fn failed_open_leaves_empty_entries_through_the_failing_tile() {
    use std::fs;
    let root = std::env::temp_dir().join(format!("pf-tiles-{}", std::process::id()));
    let base = root.join("BaseCalls");
    let lane = base.join("L001");
    fs::create_dir_all(root.join("L001")).unwrap();
    for cycle in 1..=24 {
        let dir = lane.join(format!("C{cycle}.1"));
        fs::create_dir_all(&dir).unwrap();
        for tile in [1101, 1102, 1103] {
            fs::write(dir.join(format!("s_1_{tile}.bcl")), [1, 0, 0, 0, 40]).unwrap();
        }
    }
    for tile in [1101, 1102, 1103] {
        fs::write(
            lane.join(format!("s_1_{tile}.filter")),
            [0, 0, 0, 0, 3, 0, 0, 0, 1, 0, 0, 0, 0],
        )
        .unwrap();
        fs::write(
            root.join(format!("L001/s_1_{tile}.locs")),
            [
                1, 0, 0, 0, 0, 0, 128, 63, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            ],
        )
        .unwrap();
    }
    let mut command = CollectHiSeqXPfFailMetrics {
        BASECALLS_DIR: base.display().to_string(),
        OUTPUT: root.join("counts").display().to_string(),
        LANE: Some(1),
        NUM_PROCESSORS: 2,
        PROB_EXPLICIT_READS: 1.0,
        ..Default::default()
    };
    let damaged = lane.join("C2.1/s_1_1102.bcl");
    fs::write(&damaged, [1, 0, 0]).unwrap();
    assert!(
        command
            .doWork()
            .unwrap_err()
            .to_string()
            .contains("invalid header")
    );
    let rows = |cmd: &CollectHiSeqXPfFailMetrics| {
        cmd.tiles
            .iter()
            .map(|(s, d)| (s.TILE.clone().unwrap(), s.READS, d.len()))
            .collect::<Vec<_>>()
    };
    assert_eq!(
        rows(&command),
        [("1101".into(), 0, 0), ("1102".into(), 0, 0)]
    );
    fs::write(&damaged, [1, 0, 0, 0, 40]).unwrap();
    assert_eq!(command.doWork().unwrap(), 0);
    assert_eq!(
        rows(&command),
        [
            ("1101".into(), 1, 1),
            ("1102".into(), 1, 1),
            ("1103".into(), 1, 1)
        ]
    );
    fs::write(&damaged, [1, 0, 0]).unwrap();
    assert!(command.doWork().is_err());
    assert_eq!(
        rows(&command),
        [
            ("1101".into(), 0, 0),
            ("1102".into(), 0, 0),
            ("1103".into(), 1, 1)
        ]
    );
    fs::remove_dir_all(root).unwrap();
}
