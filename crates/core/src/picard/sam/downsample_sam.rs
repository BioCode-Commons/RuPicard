//! Deterministic template downsampling with Picard seed history and metrics.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::analysis::collect_quality_yield_metrics::{
    QualityYieldMetricsCollector, metrics_file,
};
use crate::picard::cmdline::command_line_program::{
    NativeCommandLine, NativeResult, check_files, local_path,
};
use ruhtsjdk::htsjdk::samtools::{
    DownsamplingIteratorFactory, DownsamplingStrategy, SAMFileHeader, SamReader,
};
use rupicard_jdk::java::util::random::Random;
use std::{collections::HashSet, io::Read, path::PathBuf, time::SystemTime};

pub struct DownsampleSam<'a> {
    pub strategy: &'a str,
    pub seed: Option<i32>,
    pub probability: f64,
    pub accuracy: f64,
    pub metrics: Option<&'a str>,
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

fn next_seed(
    header: &SAMFileHeader,
    strategy: DownsamplingStrategy,
    user: Option<i32>,
) -> NativeResult<i32> {
    let mut seed = if let Some(v) = user {
        v
    } else {
        let mut b = [0; 4];
        std::fs::File::open("/dev/urandom")?.read_exact(&mut b)?;
        i32::from_ne_bytes(b)
    };
    if strategy == DownsamplingStrategy::HighAccuracy {
        return Ok(seed);
    }
    let mut used = HashSet::new();
    for pg in header
        .getProgramRecords()
        .iter()
        .filter(|pg| pg.getProgramName() == Some("DownsampleSam"))
    {
        if let Some(text) = pg.getAttribute("rs") {
            used.insert(
                text.parse::<i32>()
                    .map_err(|_| format!("For input string: {text:?}"))?,
            );
        } else {
            // This uses the program record's contents, independent of object identity.
            seed = Random::new(i64::from(pg.hashCode())).nextInt();
        }
    }
    let mut rng = Random::new(i64::from(seed));
    while used.contains(&seed) {
        seed = rng.nextInt();
    }
    Ok(seed)
}
#[allow(non_snake_case)]
impl DownsampleSam<'_> {
    pub fn makeReferenceArgumentCollection(path: Option<&str>) -> DownsampleReference<'_> {
        DownsampleReference(path)
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<()> {
        // The separate comparisons preserve Picard's handling of NaN.
        if self.probability < 0.0 || self.probability > 1.0 {
            return Err(format!(
                "Downsampling requires 0<=PROBABILITY<=1. Found invalid value: {}",
                self.probability
            )
            .into());
        }
        Ok(())
    }
    pub fn doWork(&self, input: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        let strategy = DownsamplingStrategy::valueOf(self.strategy)?;
        self.customCommandLineValidation()?;
        io.check_conversion(input, output)?;
        let mut reader = io.reader(input)?;
        let mut header = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .tryClone()?;
        let seed = next_seed(&header, strategy, self.seed)?;
        let mut pg = self.program.getPGRecord(&header);
        pg.setAttribute("rs", Some(&seed.to_string()));
        header.addProgramRecord(pg)?;
        let mut writer = io.writer(header, true, output)?;
        let mut collector = QualityYieldMetricsCollector::new(true, false, false);
        {
            let mut sampler = DownsamplingIteratorFactory::makeReader(
                &mut reader,
                strategy,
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
                writer.addAlignment(record)?;
            }
        }
        writer.close()?;
        drop(reader);
        if let Some(metrics) = self.metrics {
            check_files(&[input, output], Some(metrics))?;
            let mut file = metrics_file(self.program.command, self.started)?;
            collector.finish();
            collector.addMetricsToFile(&mut file);
            file.writeFile(metrics)?;
        }
        Ok(())
    }
}
