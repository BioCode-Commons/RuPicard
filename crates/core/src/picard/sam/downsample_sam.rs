//! Deterministic template downsampling with Picard seed history and metrics.
use crate::helpers::{
    arguments::Late,
    exceptions,
    hts_fingerprint::path_uri,
    hts_records::AlignmentIo,
    lifecycle::log,
    progress::{RecordForms, progress_logger},
};
use crate::picard::analysis::collect_quality_yield_metrics::{
    QualityYieldMetricsCollector, metrics_file,
};
use crate::picard::cmdline::command_line_program::{NativeCommandLine, NativeResult, local_path};
use ruhtsjdk::htsjdk::samtools::{
    DownsamplingIteratorFactory, DownsamplingStrategy, SAMFileHeader, SamReader, util::IOUtil,
};
use rupicard_jdk::java::{
    lang::throwable::ThrowableRef,
    text::decimal_format::{self, with_pattern},
    util::random::Random,
};
use std::{
    collections::HashSet,
    io::{self, Read},
    path::{Path, PathBuf},
    time::SystemTime,
};

pub struct DownsampleSam<'a> {
    /// Null fails only after the output has been opened.
    pub strategy: Late<&'a str>,
    pub seed: Option<i32>,
    pub probability: f64,
    pub accuracy: f64,
    /// A path of another file system fails only after the output is complete.
    pub metrics: Option<Late<&'a str>>,
    pub program: NativeCommandLine<'a>,
    pub started: SystemTime,
}
pub struct DownsampleReference<'a>(Option<&'a str>);
#[allow(non_snake_case)]
impl<'a> DownsampleReference<'a> {
    pub fn getReferenceFile(&self) -> NativeResult<Option<PathBuf>> {
        self.getHtsPath().map(local_path).transpose()
    }
    pub fn getHtsPath(&self) -> Option<&'a str> {
        self.0
    }
}

fn draw_seed() -> NativeResult<i32> {
    let mut b = [0; 4];
    std::fs::File::open("/dev/urandom")?.read_exact(&mut b)?;
    let seed = i32::from_ne_bytes(b);
    log("DownsampleSam").warnLazy(|| {
        format!(
            "Drawing a random seed because RANDOM_SEED was not set. Set RANDOM_SEED to {seed} to reproduce these results in the future."
        )
    });
    Ok(seed)
}

fn next_seed(
    header: &SAMFileHeader,
    strategy: Option<&DownsamplingStrategy>,
    user_seed: i32,
) -> NativeResult<i32> {
    let mut seed = user_seed;
    if !matches!(
        strategy,
        Some(DownsamplingStrategy::ConstantMemory | DownsamplingStrategy::Chained)
    ) {
        return Ok(seed);
    }
    let log = log("DownsampleSam");
    let mut used = HashSet::new();
    for pg in header
        .getProgramRecords()
        .iter()
        .filter(|pg| pg.getProgramName() == Some("DownsampleSam"))
    {
        if let Some(text) = pg.getAttribute("rs") {
            used.insert(text.parse::<i32>().map_err(|_| {
                exceptions::error(
                    "java.lang.NumberFormatException",
                    format!("For input string: {text:?}"),
                )
            })?);
        } else {
            // This uses the program record's contents, independent of object identity.
            seed = Random::new(i64::from(pg.hashCode())).nextInt();
            log.warn(["DownsampleSam has been run before on this data, but the previous seed was not recorded.  The used seed will be changed to minimize the chance of using the same seed as in a previous run."]);
        }
    }
    let mut rng = Random::new(i64::from(seed));
    while used.contains(&seed) {
        seed = rng.nextInt();
        log.warnLazy(|| {
            format!(
                "DownsampleSam has been run before on this data with the seed {seed}.  The random seed will be changed to avoid using the same seed as previously."
            )
        });
    }
    if user_seed != seed {
        log.warnLazy(|| format!("RANDOM_SEED has been changed to {seed}."));
    }
    Ok(seed)
}
fn open_error(path: &Path, error: io::Error) -> ThrowableRef {
    let uri = path_uri(path).unwrap_or_else(|_| path.to_string_lossy().into());
    let message = format!("Encountered an error while writing the metrics file: {uri}");
    let path = IOUtil::absolutePath(path).unwrap_or_else(|_| path.into());
    exceptions::caused(
        exceptions::picard_error(message),
        exceptions::nio_file(&path.to_string_lossy(), &error),
    )
}

#[allow(non_snake_case)]
impl DownsampleSam<'_> {
    pub fn makeReferenceArgumentCollection(path: Option<&str>) -> DownsampleReference<'_> {
        DownsampleReference(path)
    }
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        // The separate comparisons preserve Picard's handling of NaN.
        if self.probability < 0.0 || self.probability > 1.0 {
            return Some(vec![format!(
                "Downsampling requires 0<=PROBABILITY<=1. Found invalid value: {}",
                rupicard_jdk::java::lang::double::toString(self.probability)
            )]);
        }
        None
    }
    pub fn doWork(&self, input: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        let strategy = match &self.strategy {
            Ok(name) => Ok(DownsamplingStrategy::valueOf(name)?),
            Err(null) => Err(null.clone()),
        };
        io.check(input, output)?;
        let log = log("DownsampleSam");
        if self.probability == 1.0 {
            log.warn(["Running DownsampleSam with PROBABILITY=1! This will likely just recreate the input file."]);
        }
        if self.probability == 0.0 {
            log.warn(["Running DownsampleSam with PROBABILITY=0! This will create an empty file."]);
        }
        let seed = self.seed.map_or_else(draw_seed, Ok)?;
        io.assert_local_reference()?;
        // `PicardHtsPath.toPath` is absolute, and errors in the records name the file.
        let mut reader = io.reader(IOUtil::absolutePath(input)?)?;
        let mut header = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .tryClone()?;
        let seed = next_seed(&header, strategy.as_ref().ok(), seed)?;
        let mut pg = self.program.getPGRecord(&header);
        pg.setAttribute("rs", Some(&seed.to_string()));
        header.addProgramRecord(pg)?;
        let mut writer = io.writer(header, true, output)?;
        let mut collector = QualityYieldMetricsCollector::new(true, false, false);
        let mut progress = progress_logger("DownsampleSam", 10_000_000, "Wrote", "records");
        let (accepted, seen, fraction) = {
            let mut sampler = DownsamplingIteratorFactory::makeReader(
                &mut reader,
                strategy?,
                self.probability,
                self.accuracy,
                seed,
            )?;
            // HighAccuracy and Chained populate their first record in hasNext.
            while sampler.tryHasNext()? {
                let record = sampler
                    .nextRecord()?
                    .ok_or("Sampler ended after hasNext returned true")?;
                if self.metrics.is_some() {
                    collector.acceptRecord(&record, None)?;
                }
                progress.addAndRecord(record, |record| writer.addAlignment(record))?;
            }
            (
                sampler.getAcceptedCount(),
                sampler.getSeenCount(),
                sampler.getAcceptedFraction(),
            )
        };
        writer.close()?;
        drop(reader);
        log.info(["Finished downsampling."]);
        log.infoLazy(|| {
            let pct = decimal_format::format(&with_pattern("0.00%"), fraction);
            format!("Kept {accepted} out of {seen} reads ({pct}).")
        });
        if let Some(metrics) = &self.metrics {
            let metrics = metrics.clone()?;
            let mut file = metrics_file(self.program.command, self.started)?;
            collector.finish();
            collector.addMetricsToFile(&mut file);
            // Not MetricsFile.write(File): Picard opens the file itself here.
            let output =
                std::fs::File::create(metrics).map_err(|e| open_error(Path::new(metrics), e))?;
            file.write(output)
                .map_err(|e| exceptions::metrics_file(metrics, e))?;
        }
        Ok(())
    }
}
