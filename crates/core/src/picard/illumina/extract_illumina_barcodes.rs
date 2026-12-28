//! Port of `picard/illumina/ExtractIlluminaBarcodes.java` (owner: T33C).

use ruhtsjdk::htsjdk::samtools::util::{IOUtil, IOUtilError};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::{io::Write, path::Path};

use super::{
    barcode_extractor::Extractor,
    barcode_metric::{self, Metric},
};
use crate::helpers::{
    hts_fastq,
    hts_illumina::{EXTRACT, Lane, info, read, text},
    hts_records::{field, file},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.illumina.ExtractIlluminaBarcodes";

use super::{
    barcode_extractor::{BarcodeExtractor, MetricMap, MetricRef},
    extract_barcodes_program::{ExtractBarcodesProgram, put, row},
    parser::{
        illumina_data_provider_factory::IlluminaDataProviderFactory,
        illumina_data_type::IlluminaDataType, read_structure::ReadStructure, read_type::ReadType,
        readers::cbcl_reader::CbclFailure,
    },
};
use crate::picard::{
    cmdline::command_line_program::NativeResult, util::barcode_edit_distance_query::SharedRows,
};
use ruhtsjdk::htsjdk::samtools::util::StringUtil;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JavaException};
use std::{cell::RefCell, collections::HashSet, path::PathBuf, rc::Rc};

fn output_error(e: IOUtilError) -> JavaException {
    JavaException {
        class: e.className(),
        message: Some(e.getMessage().into()),
    }
}

fn provider_error(e: CbclFailure) -> Box<dyn std::error::Error> {
    match e {
        CbclFailure::Java(e) => e.into(),
        CbclFailure::Unsupported(e) => e.into(),
    }
}

#[allow(non_snake_case)]
pub struct ExtractIlluminaBarcodes {
    metrics: Vec<Metric>,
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
            metrics: Vec::new(),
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
        let text=self.base.READ_STRUCTURE.as_deref().ok_or(r#"java.lang.NullPointerException: Cannot invoke "String.replaceAll(String, String)" because "this.READ_STRUCTURE" is null"#)?;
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
                    parts.push(Some(value.substring_range(pos, end)?));
                    pos = end;
                }
                put(
                    &mut self.base.barcodeToMetrics,
                    value,
                    row(None, None, &parts)?,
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

    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsWritableNullable(self.base.METRICS_FILE.as_deref().map(Path::new))
            .map_err(output_error)?;
        if self.OUTPUT_DIR.is_none() {
            self.OUTPUT_DIR = self.base.BASECALLS_DIR.clone();
        }
        IOUtil::assertDirectoryIsWritableNullable(self.OUTPUT_DIR.as_deref().map(Path::new))
            .map_err(output_error)?;
        let processors = if self.NUM_PROCESSORS > 0 {
            self.NUM_PROCESSORS
        } else {
            (std::thread::available_parallelism().map_or(1, usize::from) as i32)
                .wrapping_add(self.NUM_PROCESSORS)
        };
        if processors <= 0 {
            return Err(JavaException {
                class: "java.lang.IllegalArgumentException",
                message: None,
            }
            .into());
        }
        let extractor = Rc::new(self.base.createBarcodeExtractor()?);
        let mut types = vec![
            Some(IlluminaDataType::BaseCalls),
            Some(IlluminaDataType::PF),
        ];
        if self.base.MINIMUM_BASE_QUALITY > 0 {
            types.push(Some(IlluminaDataType::QualityScores));
        }
        let mut jobs = Vec::new();
        for &lane in self.base.lanes_for_iteration()? {
            let factory = Rc::new(IlluminaDataProviderFactory::new(
                self.base.BASECALLS_DIR.as_deref().map(Path::new),
                lane,
                self.base.inputReadStructure.as_ref(),
                Some(self.base.bclQualityEvaluationStrategy.clone()),
                Some(&types),
            )?);
            for &tile in factory.getAvailableTiles() {
                let tile = tile.ok_or("java.lang.NullPointerException")?;
                jobs.push(PerTileBarcodeExtractor::new(
                    tile,
                    self.getBarcodeFile(lane, tile),
                    factory.clone(),
                    extractor.clone(),
                ));
            }
            // Picard resubmits the cumulative list after every lane. Earlier tile counters survive.
            for batch in jobs.chunks_mut(processors as usize) {
                if batch.len() == 1 {
                    batch[0].run();
                } else {
                    PerTileBarcodeExtractor::run_group(batch);
                }
            }
        }
        let no_match = self.base.noMatchMetric.as_ref().unwrap();
        for job in &jobs {
            for (key, value) in &self.base.barcodeToMetrics {
                let per_tile = job.getMetrics().get(Some(key));
                let borrowed = per_tile.as_ref().map(|v| v.borrow());
                value.borrow_mut().merge(borrowed.as_deref())?;
            }
            no_match
                .borrow_mut()
                .merge(Some(&job.getNoMatchMetric().borrow()))?;
            if let Some(e) = job.getException() {
                eprintln!("{e}");
                return Ok(4);
            }
        }
        ExtractBarcodesProgram::finalizeMetrics(&self.base.barcodeToMetrics, no_match);
        self.base
            .bclQualityEvaluationStrategy
            .assertMinimumQualities()?;
        self.base.outputMetrics()?;
        Ok(0)
    }
}

pub struct PerTileBarcodeExtractor {
    tile: i32,
    barcode_file: PathBuf,
    factory: Rc<IlluminaDataProviderFactory>,
    extractor: Rc<BarcodeExtractor>,
    output_read_structure: ReadStructure,
    using_quality_scores: bool,
    metrics: MetricMap,
    no_match: MetricRef,
    exception: Option<Box<dyn std::error::Error>>,
}

#[allow(non_snake_case)]
impl PerTileBarcodeExtractor {
    pub fn new(
        tile: i32,
        barcode_file: PathBuf,
        factory: Rc<IlluminaDataProviderFactory>,
        extractor: Rc<BarcodeExtractor>,
    ) -> Self {
        let using_quality_scores = extractor.getMinimumBaseQuality() > 0;
        let mut metrics = MetricMap::new();
        for (key, value) in extractor.getMetrics().borrow().entrySet() {
            metrics.put(key, value.map(|v| Rc::new(RefCell::new(v.borrow().copy()))));
        }
        let no_match = Rc::new(RefCell::new(extractor.getNoMatchMetric().borrow().copy()));
        let output_read_structure = factory.getOutputReadStructure().clone();
        Self {
            tile,
            barcode_file,
            factory,
            extractor,
            output_read_structure,
            using_quality_scores,
            metrics,
            no_match,
            exception: None,
        }
    }
    pub fn getMetrics(&self) -> &MetricMap {
        &self.metrics
    }
    pub fn getNoMatchMetric(&self) -> MetricRef {
        self.no_match.clone()
    }
    pub fn getException(&self) -> Option<&dyn std::error::Error> {
        self.exception.as_deref()
    }

    pub fn run(&mut self) {
        let result = self.process(|path| Ok(Box::new(TileWriter::open(path)?)));
        if let Err(e) = result {
            self.exception = Some(e);
        }
    }

    fn process(
        &self,
        open: impl FnOnce(&Path) -> NativeResult<Box<dyn Write>>,
    ) -> NativeResult<()> {
        let tile = Some(self.tile);
        let mut provider = self
            .factory
            .makeDataProviderForTile(&tile)
            .map_err(provider_error)?;
        let result = (|| -> NativeResult<()> {
            let indices = self.output_read_structure.sample_barcodes.get_indices();
            let indices = indices.borrow();
            let mut writer = open(&self.barcode_file)?;
            let bases: SharedRows = Rc::new(RefCell::new(vec![None; indices.len()]));
            let scores: Option<SharedRows> = self
                .using_quality_scores
                .then(|| Rc::new(RefCell::new(vec![None; indices.len()])));
            while provider.hasNext().map_err(provider_error)? {
                let record = provider
                    .next()
                    .map_err(provider_error)?
                    .ok_or("java.lang.NullPointerException")?;
                for (i, &idx) in indices.iter().enumerate() {
                    let data = record
                        .get_read(idx)?
                        .ok_or("java.lang.NullPointerException")?;
                    bases.borrow_mut()[i] = data.borrow().get_bases();
                    if let Some(q) = &scores {
                        q.borrow_mut()[i] = data.borrow().get_qualities();
                    }
                }
                let pf=record.is_pf().ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#)?;
                let hit = self
                    .extractor
                    .findBestBarcode(Some(&bases), scores.as_ref(), false)?;
                BarcodeExtractor::updateMetrics(
                    Some(&hit),
                    pf,
                    Some(&self.metrics),
                    Some(&self.no_match),
                )?;
                for bc in bases.borrow().iter() {
                    let data = bc
                        .as_ref()
                        .ok_or("java.lang.NullPointerException")?
                        .borrow();
                    if data.is_ascii() {
                        writer.write_all(&data)?;
                    } else {
                        writer.write_all(StringUtil::bytesToString(&data).as_bytes())?;
                    }
                }
                writeln!(
                    writer,
                    "\t{}\t{}\t{}\t{}",
                    if hit.isMatched() { "Y" } else { "N" },
                    hit.getBarcode().unwrap_or("null"),
                    hit.getMismatches(),
                    hit.getMismatchesToSecondBest()
                )?;
            }
            writer.flush()?;
            Ok(())
        })();
        let _ = provider.close();
        result
    }

    // Reader and extractor handles contain Rc. Only owned encoded blocks cross
    // the queue so the native gzip writers can overlap on independent files.
    fn run_group(jobs: &mut [Self]) {
        std::thread::scope(|scope| {
            let mut pending = Vec::new();
            for job in jobs.iter_mut() {
                let path = job.barcode_file.clone();
                let (tx, rx) = std::sync::mpsc::sync_channel::<Option<Vec<u8>>>(2);
                let (ready, start) = std::sync::mpsc::sync_channel(1);
                let worker = scope.spawn(move || -> Result<(), String> {
                    let Ok(Some(first)) = rx.recv() else {
                        return Ok(());
                    };
                    let mut w = match TileWriter::open(&path) {
                        Ok(w) => w,
                        Err(e) => {
                            let _ = ready.send(Err(e.to_string()));
                            return Err(e.to_string());
                        }
                    };
                    let _ = ready.send(Ok(()));
                    w.write_all(&first).map_err(|e| e.to_string())?;
                    while let Ok(block) = rx.recv() {
                        match block {
                            Some(v) => w.write_all(&v).map_err(|e| e.to_string())?,
                            None => return w.flush().map_err(|e| e.to_string()),
                        }
                    }
                    Ok(())
                });
                let result = job.process(|_| {
                    tx.send(Some(vec![]))?;
                    start.recv()??;
                    Ok(Box::new(std::io::BufWriter::with_capacity(
                        32768,
                        BlockWriter(tx),
                    )))
                });
                if let Err(e) = result {
                    job.exception = Some(e);
                }
                pending.push(worker);
            }
            for (job, worker) in jobs.iter_mut().zip(pending) {
                if let Err(e) = worker
                    .join()
                    .unwrap_or_else(|_| Err("writer thread failed".into()))
                {
                    job.exception = Some(e.into());
                }
            }
        });
    }
}

struct BlockWriter(std::sync::mpsc::SyncSender<Option<Vec<u8>>>);
impl Write for BlockWriter {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0
            .send(Some(buf.to_vec()))
            .map_err(|_| std::io::Error::from(std::io::ErrorKind::BrokenPipe))?;
        Ok(buf.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.0
            .send(None)
            .map_err(|_| std::io::Error::from(std::io::ErrorKind::BrokenPipe))
    }
}

// Java closes the buffered writer only on a successful tile. Avoid publishing
// the final partial buffer from Rust's automatic BufWriter drop on failure.
struct TileWriter(Option<std::io::BufWriter<ruhtsjdk::htsjdk::samtools::util::IOUtilOutput>>);
impl Drop for TileWriter {
    fn drop(&mut self) {
        if let Some(writer) = self.0.take() {
            let _ = writer.into_parts();
        }
    }
}
impl TileWriter {
    fn open(path: &Path) -> NativeResult<Self> {
        Ok(Self(Some(
            IOUtil::openFileForBufferedWriting(path)
                .map_err(|e| format!("{}: {}", e.className(), e.getMessage()))?,
        )))
    }
}
impl Write for TileWriter {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.0.as_mut().unwrap().write(bytes)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        let writer = self.0.as_mut().unwrap();
        writer.flush()?;
        writer.get_mut().close()
    }
}

pub(super) fn sheet<T: Transport>(
    clp: &mut Clp<'_, T>,
    path: &JavaString,
) -> Result<Vec<Metric>, Fault> {
    // Preflight bounds this to the three-column, single-index TSV.
    let data = read(clp.ch, Path::new(&path.to_string_lossy()))?;
    let data = std::str::from_utf8(&data).map_err(|e| Fault::Internal(e.to_string()))?;
    let mut rows = Vec::new();
    for line in data.lines().skip(1) {
        let fields: Vec<_> = line.split('\t').collect();
        let [sequence, name, library] = fields.as_slice() else {
            return Err(Fault::Internal("barcode sheet changed".into()));
        };
        if !sequence.bytes().all(|b| b == b'N') {
            rows.push(Metric {
                sequence: sequence.to_string(),
                name: name.to_string(),
                library: library.to_string(),
                ..Metric::default()
            });
        }
    }
    Ok(rows)
}

impl<T: Transport> Program<T> for ExtractIlluminaBarcodes {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let mut errors = Vec::new();
        if let Value::File(path) = field(clp, CLASS, "BARCODE_FILE")? {
            self.metrics = sheet(clp, &path)?;
        } else if let Value::List(list) = field(clp, CLASS, "BARCODE")? {
            for item in list {
                let Value::Str(s) = item else {
                    return Err(Fault::Internal("non-string barcode".into()));
                };
                let sequence = s.to_string_lossy();
                if self.metrics.iter().any(|m| m.sequence == sequence) {
                    errors.push(Some(JavaString::of(&format!(
                        "Barcode {sequence} specified more than once."
                    ))));
                } else {
                    self.metrics.push(Metric {
                        sequence,
                        ..Metric::default()
                    });
                }
            }
        }
        Ok((!errors.is_empty()).then_some(errors))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let metrics_file = JavaString::of(&file(clp, EXTRACT, "METRICS_FILE")?);
        bytes::assert_file_is_writable(clp.ch, &metrics_file)?;
        let out = match field(clp, CLASS, "OUTPUT_DIR")? {
            Value::File(path) => path.to_string_lossy(),
            Value::Null => file(clp, EXTRACT, "BASECALLS_DIR")?,
            _ => return Err(Fault::Internal("invalid OUTPUT_DIR".into())),
        };
        bytes::assert_directory_is_writable(clp.ch, &JavaString::of(&out))?;
        info(
            clp.ch,
            CLASS,
            "Processing with 1 PerTileBarcodeExtractor(s).",
        )?;
        let matcher = Extractor::new(clp, &self.metrics)?;
        let dual =
            hts_fastq::text(clp, EXTRACT, "READ_STRUCTURE")?.as_deref() == Some("25T8B8B25T");
        let len = if dual { 16 } else { 8 };
        let unmatched = self.metrics.len();
        self.metrics.push(Metric {
            sequence: "N".repeat(len),
            ..Metric::default()
        });
        let lane = Lane::new(&file(clp, EXTRACT, "BASECALLS_DIR")?)?;
        let mut failed = false;
        for &tile in &lane.tiles {
            let name = runtime::format(clp.ch, "s_1_%04d_barcode.txt", &[Value::Int(tile as i32)])?;
            let path = Path::new(&out).join(name.to_string_lossy());
            info(
                clp.ch,
                CLASS,
                &format!("Extracting barcodes for tile {tile}"),
            )?;
            let pf = lane.filter(clp.ch, tile)?;
            let calls = lane.cycles(clp.ch, tile, 26..=25 + len, pf.len())?;
            let mut writer = match IOUtil::openFileForBufferedWriting(&path) {
                Ok(w) => w,
                Err(_) => {
                    let fault = bytes::failed_io_util_open(
                        clp.ch,
                        &JavaString::of(&path.to_string_lossy()),
                        true,
                    );
                    let Fault::Thrown(token) = fault else {
                        return Err(fault);
                    };
                    runtime::log(
                        clp.ch,
                        CLASS,
                        runtime::Level::Error,
                        Some(token.id),
                        &[text(&format!("Error processing tile {tile}"))],
                    )?;
                    clp.ch.flush()?;
                    runtime::token_release(clp.ch, token.id)?;
                    failed = true;
                    continue;
                }
            };
            let io = |e: std::io::Error| Fault::Internal(format!("barcode writer: {e}"));
            for (index, pass) in pf.into_iter().enumerate() {
                let (bases, mut q) = calls.cluster(index);
                for (b, qualities) in bases
                    .as_chunks::<8>()
                    .0
                    .iter()
                    .zip(q.as_chunks_mut::<8>().0)
                {
                    crate::helpers::hts_illumina::eamss(b, qualities);
                }
                let hit = matcher.find(&self.metrics, &bases, &q);
                self.metrics[hit.index.unwrap_or(unmatched)]
                    .count(pass == 1, hit.index.map(|_| hit.distance));
                let flag = if hit.index.is_some() { "Y" } else { "N" };
                writer.write_all(&bases).map_err(io)?;
                writeln!(
                    writer,
                    "\t{flag}\t{}\t{}\t{}",
                    hit.label, hit.distance, hit.second
                )
                .map_err(io)?;
            }
            writer.flush().map_err(io)?;
            writer.get_mut().close().map_err(io)?;
        }
        info(
            clp.ch,
            CLASS,
            &format!("Processed {} tiles.", lane.tiles.len()),
        )?;
        if failed {
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Error,
                None,
                &[text(
                    "Abandoning metrics calculation because one or more PerTileBarcodeExtractors failed.",
                )],
            )?;
            return Ok(4);
        }
        barcode_metric::report(&self.metrics, dual).write(
            clp,
            &metrics_file,
            "picard.illumina.BarcodeMetric",
            barcode_metric::COLUMNS,
            "",
        )?;
        Ok(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn metrics_check_precedes_output_and_lane_checks() {
        let mut command = ExtractIlluminaBarcodes::new();
        command.base.LANE = Some(vec![-1]);
        command.base.BASECALLS_DIR = Some(".".into());
        let error = command.doWork().unwrap_err();
        let exception = error.downcast_ref::<JavaException>().unwrap();
        assert_eq!(exception.class, "java.lang.IllegalArgumentException");
        assert!(error.source().is_none());
        assert!(command.OUTPUT_DIR.is_none());
    }

    #[test]
    fn directory_as_metrics_preserves_sam_exception() {
        let mut command = ExtractIlluminaBarcodes::new();
        command.base.METRICS_FILE = Some(".".into());
        let error = command.doWork().unwrap_err();
        let exception = error.downcast_ref::<JavaException>().unwrap();
        assert_eq!(exception.class, "htsjdk.samtools.SAMException");
        assert!(error.source().is_none());
    }
}
