//! Port of `picard/illumina/ExtractIlluminaBarcodes.java` (owner: T33C).

use super::{
    barcode_extractor::{BarcodeExtractor, WorkerMetrics, locked},
    barcode_metric::BarcodeMetric,
    extract_barcodes_program::{ExtractBarcodesProgram, put, row},
    parser::{
        illumina_data_provider_factory::IlluminaDataProviderFactory,
        illumina_data_type::IlluminaDataType, read_structure::ReadStructure, read_type::ReadType,
    },
};
use crate::helpers::{
    exceptions::{self, Outcome},
    lifecycle, open_files,
    uncaught::describe,
};
use crate::picard::cmdline::command_line_program::{NativeResult, OutputFiles, writable_directory};
use ruhtsjdk::htsjdk::samtools::util::parallelism::{java_processors, threads};
use ruhtsjdk::htsjdk::samtools::util::{IOUtil, Log, StringUtil};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException, ThrowableRef},
};
use std::{
    collections::HashSet,
    error::Error,
    io::Write,
    panic::{AssertUnwindSafe, catch_unwind},
    path::{Path, PathBuf},
    sync::{Mutex, PoisonError},
};

/// Both basecalls exporters unbox these arguments at different stages.
pub(super) fn unboxed(argument: &str) -> JavaException {
    let method = match argument {
        "SORT" | "MATCH_BARCODES_INLINE" => "java.lang.Boolean.booleanValue()",
        _ => "java.lang.Integer.intValue()",
    };
    exceptions::null(format!(
        r#"Cannot invoke "{method}" because "this.{argument}" is null"#
    ))
}

pub(super) fn missing_params() -> JavaException {
    exceptions::null(r#"Cannot invoke "java.nio.file.Path.getFileName()" because "path" is null"#)
}

/// The number of workers for a NUM_PROCESSORS option: 0 stands for all
/// processors that this process may use, and -n for all but n of them.
pub fn processors(option: i32) -> i32 {
    if option > 0 {
        return option;
    }
    (java_processors() as i32).wrapping_add(option)
}

// Equivalence: EQP-TILE-JOBS
/// Run each job on the next free one of at most `workers` threads, which include
/// this one, and on no more than the limit of this program. If the system refuses a thread, the others
/// do its work. The results are in the order of the jobs. A job that panics has an exception as its
/// result, and the other jobs still run, as the tasks of a Java executor do.
pub fn for_each_tile<T: Send>(
    jobs: &mut [T],
    workers: usize,
    run: impl Fn(&mut T) -> Outcome + Sync,
) -> Vec<Outcome> {
    let workers = workers.min(jobs.len()).min(threads());
    let mut results: Vec<_> = jobs.iter().map(|_| Ok(())).collect();
    let queue = Mutex::new(jobs.iter_mut().zip(&mut results));
    let next = || queue.lock().unwrap_or_else(PoisonError::into_inner).next();
    let work = || {
        while let Some((job, result)) = next() {
            *result = catch_unwind(AssertUnwindSafe(|| run(job))).unwrap_or_else(|payload| {
                let text = payload.downcast_ref::<String>().map(String::as_str);
                let text = text.or_else(|| payload.downcast_ref::<&str>().copied());
                let class = "java.lang.RuntimeException";
                let failure = text.map_or_else(
                    || exceptions::without_message(class),
                    |text| exceptions::error(class, text),
                );
                Err(failure.into())
            });
        }
    };
    std::thread::scope(|scope| {
        for _ in 1..workers {
            let thread = std::thread::Builder::new();
            if thread.spawn_scoped(scope, work).is_err() {
                break;
            }
        }
        work();
    });
    results
}

fn log() -> Log {
    lifecycle::log("ExtractIlluminaBarcodes")
}

#[allow(non_snake_case)]
pub struct ExtractIlluminaBarcodes {
    pub base: ExtractBarcodesProgram,
    pub BARCODE_FILE: Option<String>,
    pub BARCODE: Vec<String>,
    pub NUM_PROCESSORS: i32,
    pub OUTPUT_DIR: Option<String>,
}

impl Default for ExtractIlluminaBarcodes {
    fn default() -> Self {
        Self::new()
    }
}
#[allow(non_snake_case)]
impl ExtractIlluminaBarcodes {
    pub fn new() -> Self {
        Self {
            base: ExtractBarcodesProgram::default(),
            BARCODE_FILE: None,
            BARCODE: Vec::new(),
            NUM_PROCESSORS: 1,
            OUTPUT_DIR: None,
        }
    }
    pub fn customCommandLineValidation(&mut self) -> NativeResult<Option<Vec<String>>> {
        let mut messages = Vec::new();
        self.base.INPUT_PARAMS_FILE = self.BARCODE_FILE.clone();
        let text=self.base.READ_STRUCTURE.as_deref().ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "String.replaceAll(String, String)" because "this.READ_STRUCTURE" is null"#))?;
        let modified = text.replace(['T', 'M'], "S");
        self.base.inputReadStructure = Some(ReadStructure::parse(Some(&modified))?);
        if self.base.INPUT_PARAMS_FILE.is_none() {
            let structure = self.base.inputReadStructure.as_ref().unwrap();
            let mut seen = HashSet::new();
            for barcode in &self.BARCODE {
                if !seen.insert(barcode) {
                    messages.push(format!("Barcode {barcode} specified more than once."));
                }
                let value = JStr::from(barcode.as_str());
                let mut parts = Vec::new();
                let mut pos = 0i32;
                for d in structure.descriptors().iter().flatten() {
                    if d.read_type != Some(ReadType::Barcode) {
                        continue;
                    }
                    let end = pos.wrapping_add(d.length);
                    parts.push(value.substring_range(pos, end)?);
                    pos = end;
                }
                put(
                    &mut self.base.barcodeToMetrics,
                    value,
                    row(None, None, &parts),
                );
            }
        }
        // The parent reparses the original structure, including the template reads.
        let common = self.base.customCommandLineValidation()?;
        if (self.base.INPUT_PARAMS_FILE.is_some() || !self.BARCODE.is_empty())
            && self.base.barcodeToMetrics.is_empty()
        {
            messages.push("No barcodes have been specified.".to_owned());
        }
        Ok(self.base.collectErrorMessages(&mut messages, Some(&common)))
    }

    pub fn getBarcodeFile(&self, lane: i32, tile: i32) -> PathBuf {
        let prefix = if tile < 0 { "-" } else { "" };
        let suffix = if self.base.COMPRESS_OUTPUTS {
            ".gz"
        } else {
            ""
        };
        let name = format!(
            "s_{lane}_{prefix}{:04}_barcode.txt{suffix}",
            tile.unsigned_abs()
        );
        self.OUTPUT_DIR
            .as_ref()
            .map_or_else(|| PathBuf::from(&name), |d| Path::new(d).join(&name))
    }

    // Equivalence: EQP-TILE-JOBS, EQP-WORKER-COUNTS
    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsWritableNullable(self.base.METRICS_FILE.as_deref().map(Path::new))?;
        if self.OUTPUT_DIR.is_none() {
            self.OUTPUT_DIR = self.base.BASECALLS_DIR.clone();
        }
        match self.OUTPUT_DIR.as_deref() {
            Some(dir) => self.OUTPUT_DIR = Some(writable_directory(dir)?.into()),
            None => IOUtil::assertDirectoryIsWritableNullable(None)?,
        }
        let workers = processors(self.NUM_PROCESSORS);
        log().info([format!(
            "Processing with {workers} PerTileBarcodeExtractor(s)."
        )]);
        if workers <= 0 {
            return Err(exceptions::without_message("java.lang.IllegalArgumentException").into());
        }
        let extractor = self.base.createBarcodeExtractor()?;
        let mut types = vec![
            Some(IlluminaDataType::BaseCalls),
            Some(IlluminaDataType::PF),
        ];
        if self.base.MINIMUM_BASE_QUALITY > 0 {
            types.push(Some(IlluminaDataType::QualityScores));
        }
        let mut lanes: Vec<Vec<TileResult>> = Vec::new();
        let qualities = self.base.bclQualityEvaluationStrategy.clone();
        let mut repeated = Vec::new();
        for &lane in self.base.lanes_for_iteration()? {
            // Picard's thread pool is already running when a later lane is
            // missing. The exception ends its main thread, but the idle pool
            // threads keep the JVM alive, so stock Picard never exits. Here the
            // tiles of the earlier lanes are written as well, and then the
            // error ends the program.
            let mut factory = IlluminaDataProviderFactory::new(
                self.base.BASECALLS_DIR.as_deref().map(Path::new),
                lane,
                self.base.inputReadStructure.as_ref(),
                Some(self.base.bclQualityEvaluationStrategy.clone()),
                Some(&types),
            )?;
            // This structure still has the templates, see customCommandLineValidation.
            factory.decodeOnly(ReadType::Barcode)?;
            let mut jobs = Vec::new();
            let mut files = OutputFiles::default();
            for &tile in factory.getAvailableTiles() {
                let tile = tile.ok_or("java.lang.NullPointerException")?;
                let file = self.getBarcodeFile(lane, tile);
                files.add(&file);
                jobs.push(PerTileBarcodeExtractor::new(
                    tile, file, &factory, &extractor,
                ));
            }
            // Picard submits all previous extractors again before the new ones.
            // Their counts are merged below without rereading the files.
            for prior in lanes.iter().flatten() {
                log_tile(prior.tile);
                if let Some(error) = &prior.exception {
                    log_failure(prior.tile, error);
                }
            }
            repeated.push(qualities.getPoorQualityFrequencies());
            // One more for the barcodes of the tile.
            let mut workers = open_files::workers(workers as usize, factory.openFiles()? + 1);
            if files.is_shared() {
                // Two tiles can have one file if an earlier one is a link. The last tile remains.
                workers = 1;
            }
            let results = for_each_tile(&mut jobs, workers, |job| {
                job.run();
                Ok(())
            });
            for (job, result) in jobs.iter_mut().zip(results) {
                if let Err(e) = result {
                    job.fail(&e);
                }
            }
            lanes.push(jobs.into_iter().map(TileResult::from).collect::<Vec<_>>());
        }
        // With every lane, Picard also submits the tiles of all earlier lanes
        // again. That writes the same files and repeats the same counts, so it
        // is enough to add the counts once more.
        for (quality, n) in repeated.iter().flatten() {
            qualities.logQuality(*quality, *n);
        }
        // Like the pool, which keeps the last one until every tile is done.
        if let Some(e) = lanes
            .iter()
            .flatten()
            .rev()
            .find_map(|tile| tile.uncaught.as_ref())
        {
            let mut message = JStr::from(
                "Exceptions in tile processing. There were 0 tasks that were still running or queued and have been cancelled. Errors: ",
            );
            message.push_jstr(&e.toString());
            return Err(exceptions::picard_error(message).into());
        }
        let tiles: usize = lanes.iter().map(Vec::len).sum();
        log().info([format!("Processed {tiles} tiles.")]);
        let no_match = self.base.noMatchMetric.as_ref().unwrap();
        let count = lanes.len();
        for (i, tile) in lanes
            .iter()
            .enumerate()
            .flat_map(|(i, tiles)| tiles.iter().map(move |tile| (i, tile)))
        {
            for _ in i..count {
                for (key, value) in &self.base.barcodeToMetrics {
                    let position = extractor.getMetrics().position(key);
                    let metric = position.map(|i| &tile.metrics.barcodes[i]).ok_or_else(|| {
                        exceptions::error(
                            "java.lang.NullPointerException",
                            r#"Cannot read field "READS" because "metric" is null"#,
                        )
                    })?;
                    locked(value).merge(metric);
                }
                locked(no_match).merge(&tile.metrics.no_match);
            }
            if tile.exception.is_some() {
                log().error(["Abandoning metrics calculation because one or more PerTileBarcodeExtractors failed."]);
                return Ok(4);
            }
        }
        ExtractBarcodesProgram::finalizeMetrics(&self.base.barcodeToMetrics, no_match);
        for (quality, count) in qualities.getPoorQualityFrequencies().iter() {
            log().warn([format!("Observed low quality of {quality} {count} times.")]);
        }
        qualities.assertMinimumQualities()?;
        self.base.outputMetrics()?;
        Ok(0)
    }
}

/// What remains of a tile's extractor when its lane is finished.
struct TileResult {
    tile: i32,
    metrics: WorkerMetrics,
    exception: Option<String>,
    uncaught: Option<ThrowableRef>,
}
impl From<PerTileBarcodeExtractor<'_>> for TileResult {
    fn from(job: PerTileBarcodeExtractor<'_>) -> Self {
        Self {
            tile: job.tile,
            metrics: job.metrics,
            exception: job.exception,
            uncaught: job.uncaught,
        }
    }
}

fn log_tile(tile: i32) {
    log().info([format!("Extracting barcodes for tile {tile}")]);
}

fn log_failure(tile: i32, error: &str) {
    log().errorWithThrowable(&error, [format!("Error processing tile {tile}")]);
}

pub struct PerTileBarcodeExtractor<'a> {
    tile: i32,
    barcode_file: PathBuf,
    factory: &'a IlluminaDataProviderFactory,
    extractor: &'a BarcodeExtractor,
    using_quality_scores: bool,
    metrics: WorkerMetrics,
    exception: Option<String>,
    /// A Java `Error`, which `run` does not catch, as the thread pool wraps it.
    uncaught: Option<ThrowableRef>,
}

#[allow(non_snake_case)]
impl<'a> PerTileBarcodeExtractor<'a> {
    pub fn new(
        tile: i32,
        barcode_file: PathBuf,
        factory: &'a IlluminaDataProviderFactory,
        extractor: &'a BarcodeExtractor,
    ) -> Self {
        Self {
            tile,
            barcode_file,
            factory,
            extractor,
            using_quality_scores: extractor.getMinimumBaseQuality() > 0,
            metrics: extractor.worker_metrics(),
            exception: None,
            uncaught: None,
        }
    }
    pub fn getMetrics(&self) -> &[BarcodeMetric] {
        &self.metrics.barcodes
    }
    pub fn getNoMatchMetric(&self) -> &BarcodeMetric {
        &self.metrics.no_match
    }
    pub fn getException(&self) -> Option<&str> {
        self.exception.as_deref()
    }

    /// The catch clause of `run`, and what the thread pool does with an `Error`.
    fn fail(&mut self, e: &(dyn Error + 'static)) {
        if exceptions::is_instance(e, "java.lang.Error") {
            let e = exceptions::of(e);
            let wrapped = exceptions::caused(
                JavaException {
                    class: "picard.PicardException",
                    message: e.getMessage().map(|text| (*text).clone()),
                },
                e.clone(),
            );
            for thrown in [&e, &wrapped] {
                Log::getInstance("ThreadPoolExecutorWithExceptions")
                    .errorWithThrowable(&describe(thrown), ["A thread failed:"]);
            }
            self.uncaught = Some(wrapped);
            return;
        }
        let error = describe(e);
        log_failure(self.tile, &error);
        self.exception = Some(error);
    }

    pub fn run(&mut self) {
        log_tile(self.tile);
        let mut provider = None;
        let mut output = None;
        let result = (|| -> NativeResult<()> {
            let provider = provider.insert(self.factory.makeDataProviderForTile(Some(self.tile))?);
            let structure = self.factory.getOutputReadStructure();
            let indices = structure.sample_barcodes.get_indices();
            let writer = output.insert(IOUtil::openFileForWriting(&self.barcode_file)?);
            let mut lookup = self.extractor.worker_lookup();
            // Barcode text is ASCII. Each full character buffer reaches the encoder, which retains
            // its last 8 KiB until more text or close (stream_buffering.md, O2 and O3).
            const BLOCK: usize = IOUtil::STANDARD_BUFFER_SIZE as usize;
            const HELD: usize = 8192;
            let mut pending = Vec::with_capacity(BLOCK + HELD);
            let mut ready = BLOCK - HELD;
            while provider.hasNext()? {
                let cluster = provider.next()?;
                let reads = indices
                    .iter()
                    .map(|&i| cluster.get_read(i))
                    .collect::<JResult<Vec<_>>>()?;
                let bases = reads
                    .iter()
                    .map(|read| read.get_bases())
                    .collect::<Option<Vec<_>>>()
                    .ok_or("java.lang.NullPointerException")?;
                let scores = self
                    .using_quality_scores
                    .then(|| reads.iter().map(|read| read.get_qualities()).collect())
                    .map(|scores: Option<Vec<_>>| scores.ok_or("java.lang.NullPointerException"))
                    .transpose()?;
                let pf=cluster.is_pf().ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#))?;
                let hit = self.extractor.findBestBarcode(
                    &mut lookup,
                    &bases,
                    scores.as_deref(),
                    false,
                )?;
                BarcodeExtractor::updateMetrics(&hit, pf, &mut self.metrics)?;
                for bases in bases {
                    if bases.is_ascii() {
                        pending.extend_from_slice(bases);
                    } else {
                        pending.extend_from_slice(StringUtil::bytesToString(bases).as_bytes());
                    }
                }
                writeln!(
                    pending,
                    "\t{}\t{}\t{}\t{}",
                    if hit.isMatched() { "Y" } else { "N" },
                    hit.getBarcode(),
                    hit.getMismatches(),
                    hit.getMismatchesToSecondBest()
                )?;
                while pending.len() >= ready + HELD {
                    writer.write_all(&pending[..ready])?;
                    pending.drain(..ready);
                    ready = BLOCK;
                }
            }
            writer.write_all(&pending)?;
            writer.close()?;
            Ok(())
        })();
        if let Err(e) = result {
            // Picard leaves the stream open. Dropping a gzip encoder would add a trailer.
            if let Some(mut writer) = output {
                writer.abort();
            }
            self.fail(&*e);
        }
        if let Some(mut provider) = provider {
            let _ = provider.close();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The exception of a command that must have no cause.
    fn failure(command: &mut ExtractIlluminaBarcodes) -> ThrowableRef {
        let error = exceptions::of(&*command.doWork().unwrap_err());
        assert!(error.getCause().is_none());
        error
    }

    /// Observed with Picard, like the next two.
    #[test]
    fn metrics_check_precedes_output_and_lane_checks() {
        let mut command = ExtractIlluminaBarcodes::new();
        command.base.LANE = Some(vec![-1]);
        command.base.BASECALLS_DIR = Some(".".into());
        let error = failure(&mut command);
        assert_eq!(error.class(), "java.lang.IllegalArgumentException");
        assert!(command.OUTPUT_DIR.is_none());
    }

    #[test]
    fn directory_as_metrics_preserves_sam_exception() {
        let mut command = ExtractIlluminaBarcodes::new();
        command.base.METRICS_FILE = Some(".".into());
        assert_eq!(
            failure(&mut command).class(),
            "htsjdk.samtools.SAMException"
        );
    }

    #[test]
    fn lanes_that_were_never_assigned_end_the_work_after_the_checks_of_the_outputs() {
        let dir = std::env::temp_dir().join(format!("rupicard-no-lanes-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let mut command = ExtractIlluminaBarcodes::new();
        command.base.BASECALLS_DIR = Some(dir.display().to_string());
        command.base.METRICS_FILE = Some(dir.join("metrics").display().to_string());
        command.base.READ_STRUCTURE = Some("4T4B".into());
        assert_eq!(command.customCommandLineValidation().unwrap(), None);
        let text = r#"java.lang.NullPointerException: Cannot invoke "java.util.List.iterator()" because "this.LANE" is null"#;
        assert_eq!(failure(&mut command).toString().to_string_lossy(), text);
        command.base.LANE = Some(Vec::new());
        assert_eq!(command.doWork().unwrap(), 0);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn repeated_lane_counts_and_failed_gzip_output() {
        use std::fs;
        let root = std::env::temp_dir().join(format!("barcode-gzip-{}", std::process::id()));
        let lane = root.join("L001");
        fs::create_dir_all(lane.join("C1.1")).unwrap();
        fs::write(lane.join("C1.1/s_1_1101.bcl"), [1, 0, 0, 0, 40]).unwrap();
        let filter = lane.join("s_1_1101.filter");
        fs::write(&filter, [0, 0, 0, 0, 3, 0, 0, 0, 1, 0, 0, 0, 1]).unwrap();
        let mut command = ExtractIlluminaBarcodes::new();
        command.base.BASECALLS_DIR = Some(root.display().to_string());
        command.base.METRICS_FILE = Some(root.join("counts").display().to_string());
        command.base.LANE = Some(vec![1, 1]);
        command.base.READ_STRUCTURE = Some("1B".into());
        command.BARCODE = vec!["A".into()];
        command.base.COMPRESS_OUTPUTS = true;
        assert_eq!(command.customCommandLineValidation().unwrap(), None);
        assert_eq!(command.doWork().unwrap(), 0);
        // One submission, then both extractors run for the second lane.
        assert_eq!(locked(&command.base.barcodeToMetrics[0].1).READS, 3);
        fs::write(&filter, [0, 0, 0]).unwrap();
        assert_eq!(command.doWork().unwrap(), 4);
        assert_eq!(
            fs::read(command.getBarcodeFile(1, 1101)).unwrap(),
            [31, 139, 8, 0, 0, 0, 0, 0, 0, 255]
        );
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn failed_tile_keeps_a_partial_line_and_repeats_the_error() {
        use std::fs;
        const PROBE: &str = "BARCODE_FAILURE_PROBE";
        if std::env::var_os(PROBE).is_none() {
            let child = std::process::Command::new(std::env::current_exe().unwrap())
                .args(["failed_tile_keeps_a_partial_line", "--nocapture"])
                .env(PROBE, "1")
                .output()
                .unwrap();
            let log = String::from_utf8(child.stderr).unwrap();
            assert!(child.status.success(), "{log}");
            assert_eq!(
                log.matches("Error processing tile 1101").count(),
                3,
                "{log}"
            );
            assert_eq!(log.matches("Didn't recognize PF Byte").count(), 3, "{log}");
            return;
        }
        let root = std::env::temp_dir().join(format!("barcode-prefix-{}", std::process::id()));
        let lane = root.join("L001");
        fs::create_dir_all(lane.join("C1.1")).unwrap();
        let count = 30_001u32.to_le_bytes();
        let mut bcl = count.to_vec();
        bcl.resize(30_005, 40);
        fs::write(lane.join("C1.1/s_1_1101.bcl"), bcl).unwrap();
        let mut filter = vec![0, 0, 0, 0, 3, 0, 0, 0];
        filter.extend(count);
        filter.resize(30_012, 1);
        filter.push(2);
        fs::write(lane.join("s_1_1101.filter"), filter).unwrap();
        let mut command = ExtractIlluminaBarcodes::new();
        command.base.BASECALLS_DIR = Some(root.display().to_string());
        command.base.METRICS_FILE = Some(root.join("counts").display().to_string());
        command.base.LANE = Some(vec![1, 1]);
        command.base.READ_STRUCTURE = Some("1B".into());
        command.BARCODE = vec!["A".into()];
        command.base.COMPRESS_OUTPUTS = false;
        assert_eq!(command.customCommandLineValidation().unwrap(), None);
        assert_eq!(command.doWork().unwrap(), 4);
        let output = fs::read(command.getBarcodeFile(1, 1101)).unwrap();
        assert_eq!(output.len(), 253_952);
        assert_eq!(output, &b"A\tY\tA\t0\t2\n".repeat(30_000)[..253_952]);
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn every_job_runs_once_and_a_panic_is_its_own_failure() {
        for workers in [0, 1, 3, 100] {
            let mut jobs: Vec<_> = (0..20).map(|i| (i, 0)).collect();
            let results = for_each_tile(&mut jobs, workers, |(i, runs)| {
                *runs += 1;
                match *i {
                    4 => panic!("tile {i}"),
                    7 => Err(exceptions::without_message("java.io.IOException").into()),
                    _ => Ok(()),
                }
            });
            assert!(jobs.iter().all(|&(_, runs)| runs == 1));
            for (i, result) in results.into_iter().enumerate() {
                match i {
                    4 => assert_eq!(
                        result.unwrap_err().to_string(),
                        "java.lang.RuntimeException: tile 4"
                    ),
                    7 => assert_eq!(result.unwrap_err().class(), "java.io.IOException"),
                    _ => assert!(result.is_ok()),
                }
            }
        }
    }
}
