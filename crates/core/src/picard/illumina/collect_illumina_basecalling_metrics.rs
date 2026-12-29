//! Port of `picard/illumina/CollectIlluminaBasecallingMetrics.java` (owner: T33B).
// See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    illumina_basecalling_metrics::IlluminaBasecallingMetrics,
    parser::{
        cluster_data::ClusterData,
        illumina_data_provider_factory::{IlluminaDataProviderFactory, Provider},
        illumina_data_type::IlluminaDataType,
        read_structure::ReadStructure,
        readers::{
            bcl_quality_evaluation_strategy::BclQualityEvaluationStrategy, cbcl_reader::CbclFailure,
        },
    },
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    metrics::multilevel_metrics::MetricBean,
    util::tabbed_text_file_with_header_parser::{HeaderError, TabbedTextFileWithHeaderParser},
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::MetricsFile,
    util::{Histogram, IOUtil},
};
use std::{collections::BTreeMap, path::Path, sync::Arc};
const BARCODE_NAME_COLUMN: &str = "barcode_name";
const BARCODE_SEQUENCE_COLUMN_NAME_STUB: &str = "barcode_sequence_";
fn reader_error(e: CbclFailure) -> Box<dyn std::error::Error> {
    match e {
        CbclFailure::Java(e) => e.into(),
        CbclFailure::Unsupported(e) => e.into(),
    }
}
fn sheet_error(e: HeaderError) -> Box<dyn std::error::Error> {
    if let HeaderError::Parser(crate::picard::util::abstract_input_parser::ParseError::Wide {
        width,
        ..
    }) = &e
    {
        return format!("picard.PicardException: {e}\nCaused by: java.lang.ArrayIndexOutOfBoundsException: Index {width} out of bounds for length {width}").into();
    }
    let class = match e {
        HeaderError::Parser(_) | HeaderError::PicardException(_) => "picard.PicardException",
        HeaderError::NoSuchElementException(_) => "java.util.NoSuchElementException",
        HeaderError::NullPointerException => "java.lang.NullPointerException",
        HeaderError::ArrayIndexOutOfBoundsException { .. } => {
            "java.lang.ArrayIndexOutOfBoundsException"
        }
        HeaderError::NumberFormatException(_) => "java.lang.NumberFormatException",
        HeaderError::UnsupportedOperationException => "java.lang.UnsupportedOperationException",
        HeaderError::ConcurrentModificationException => "java.util.ConcurrentModificationException",
    };
    format!("{class}: {e}").into()
}
#[derive(Default)]
pub struct CollectIlluminaBasecallingMetrics {
    pub basecalls_dir: Option<String>,
    pub barcodes_dir: Option<String>,
    pub lane: Option<i32>,
    pub input: Option<String>,
    pub read_structure: Option<String>,
    pub output: Option<String>,
    pub headers: MetricsFile<i32>,
    barcode_length: usize,
    unmatched_barcode: String,
    barcode_to_metric_counts: BTreeMap<String, IlluminaMetricCounts>,
}
impl CollectIlluminaBasecallingMetrics {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let base = self.basecalls_dir.as_deref().map(Path::new);
        IOUtil::assertDirectoryIsReadableNullable(base)
            .map_err(|e| format!("{}: {}", e.className(), e.getMessage()))?;
        let base = base
            .ok_or("java.lang.IllegalArgumentException: Cannot check readability of null file.")?;
        let lane = || {
            self.lane.ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Integer.intValue()" because "this.LANE" is null"#)
        };
        let output = self.output.get_or_insert_with(|| {
            base.join(format!(
                "LANE{}_basecalling_metrics",
                self.lane
                    .map_or_else(|| "null".to_owned(), |v| v.to_string())
            ))
            .to_string_lossy()
            .into_owned()
        });
        IOUtil::assertFileIsWritable(output.as_str())
            .map_err(|e| format!("{}: {}", e.className(), e.getMessage()))?;
        let read = ReadStructure::parse(self.read_structure.as_deref())?;
        let strategy = Arc::new(BclQualityEvaluationStrategy::new(
            BclQualityEvaluationStrategy::ILLUMINA_ALLEGED_MINIMUM_QUALITY,
        ));
        let mut requested = vec![Some(IlluminaDataType::Position), Some(IlluminaDataType::PF)];
        let factory = if let Some(input) = self.input.as_deref() {
            IOUtil::assertFileIsReadable(input)
                .map_err(|e| format!("{}: {}", e.className(), e.getMessage()))?;
            let parser = TabbedTextFileWithHeaderParser::file(input).map_err(sheet_error)?;
            let iter = parser.iterator().map_err(sheet_error)?;
            while iter.hasNext().map_err(sheet_error)? {
                let row = iter.next().map_err(sheet_error)?;
                let name = row.getField(BARCODE_NAME_COLUMN).map_err(sheet_error)?;
                let mut barcode = String::new();
                for i in 1..=read.sample_barcodes.length() {
                    let label = format!("{BARCODE_SEQUENCE_COLUMN_NAME_STUB}{i}");
                    barcode.push_str(
                        row.getField(label.as_str())
                            .map_err(sheet_error)?
                            .unwrap_or("null"),
                    );
                    // Picard records the first non-empty prefix even when a second index follows.
                    if self.barcode_length == 0 {
                        self.barcode_length = barcode.encode_utf16().count();
                    }
                }
                if !barcode.is_empty() {
                    let value=self.lane.ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Integer.intValue()" because "laneNumber" is null"#)?;
                    let counts = IlluminaMetricCounts::new(Some(&barcode), name, value);
                    self.barcode_to_metric_counts.insert(barcode, counts);
                }
            }
            if !self.barcode_to_metric_counts.is_empty() {
                requested.push(Some(IlluminaDataType::Barcodes));
            }
            IlluminaDataProviderFactory::with_barcodes(
                Some(base),
                self.barcodes_dir.as_deref().map(Path::new),
                lane()?,
                Some(&read),
                Some(strategy),
                Some(&requested),
            )?
        } else {
            IlluminaDataProviderFactory::new(
                Some(base),
                lane()?,
                Some(&read),
                Some(strategy),
                Some(&requested),
            )?
        };
        self.unmatched_barcode = "N".repeat(self.barcode_length);
        self.setupDataProvider(&factory)?;
        self.onComplete()?;
        Ok(0)
    }
    fn setupDataProvider(&mut self, factory: &IlluminaDataProviderFactory) -> NativeResult<()> {
        for tile in factory.getAvailableTiles() {
            let mut provider = factory
                .makeDataProviderForTile(tile)
                .map_err(reader_error)?;
            while provider.hasNext().map_err(reader_error)? {
                let cluster = match &mut provider {
                    Provider::Standard(reader) => Some(reader.next_for_metrics()?),
                    Provider::Cbcl(reader) => reader.next().map_err(reader_error)?,
                };
                self.addCluster(cluster.as_ref())?;
            }
            provider.close()?;
        }
        Ok(())
    }
    fn addCluster(&mut self, cluster: Option<&ClusterData>) -> NativeResult<()> {
        let cluster=cluster.ok_or(r#"java.lang.NullPointerException: Cannot invoke "picard.illumina.parser.ClusterData.getMatchedBarcode()" because "cluster" is null"#)?;
        let barcode = cluster
            .get_matched_barcode()
            .unwrap_or(&self.unmatched_barcode);
        let value=self.lane.ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Integer.intValue()" because "laneNumber" is null"#)?;
        let map = &mut self.barcode_to_metric_counts;
        let counts = match map.get_mut(barcode) {
            Some(v) => v,
            None => map
                .entry(barcode.to_owned())
                .or_insert_with(|| IlluminaMetricCounts::new(Some(barcode), None, value)),
        };
        let pf=cluster.is_pf().ok_or(r#"java.lang.NullPointerException: Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#)?;
        counts.incrementClusterCount(cluster.get_tile(), pf);
        Ok(())
    }
    fn onComplete(&mut self) -> NativeResult<()> {
        let output = self
            .output
            .as_deref()
            .ok_or("java.lang.NullPointerException")?;
        let result = (|| -> NativeResult<()> {
            let mut file = MetricsFile::<i32>::new();
            for header in self.headers.getHeaders() {
                file.addHeader(header.clone());
            }
            let mut lane = IlluminaMetricCounts::new(
                None,
                None,
                self.lane.ok_or("java.lang.NullPointerException")?,
            );
            let structure = self
                .read_structure
                .as_deref()
                .ok_or("java.lang.NullPointerException")?;
            // Java TreeMap compares UTF-16 code units.
            let mut entries: Vec<_> = self.barcode_to_metric_counts.iter_mut().collect();
            if entries.iter().any(|(k, _)| !k.is_ascii()) {
                entries.sort_unstable_by(|(a, _), (b, _)| a.encode_utf16().cmp(b.encode_utf16()));
            }
            for (_, counts) in entries {
                counts.addMetricsToFile(&mut file, structure)?;
                lane.addIlluminaMetricCounts(counts);
            }
            if !self.barcode_to_metric_counts.contains_key("") {
                lane.addMetricsToFile(&mut file, structure)?;
            }
            file.writeFile(output)?;
            Ok(())
        })();
        result.map_err(|e| {
            format!("picard.PicardException: Error writing output file {output}\nCaused by: {e}")
                .into()
        })
    }
}
struct IlluminaMetricCounts {
    all: Histogram<i32>,
    pf: Histogram<i32>,
    metrics: IlluminaBasecallingMetrics,
}
impl IlluminaMetricCounts {
    fn new(barcode: Option<&str>, barcode_name: Option<&str>, lane: i32) -> Self {
        Self {
            all: Histogram::new(),
            pf: Histogram::new(),
            metrics: IlluminaBasecallingMetrics {
                MOLECULAR_BARCODE_SEQUENCE_1: barcode.map(str::to_owned),
                MOLECULAR_BARCODE_NAME: barcode_name.map(str::to_owned),
                LANE: Some(lane.to_string()),
                ..Default::default()
            },
        }
    }
    fn incrementClusterCount(&mut self, tile: i32, pf: bool) {
        self.incrementClusterCountBy(tile, 1., pf);
    }
    fn incrementClusterCountBy(&mut self, tile: i32, amount: f64, pf: bool) {
        self.incrementClusterCounts(tile, amount, if pf { 1. } else { 0. });
    }
    fn incrementClusterCounts(&mut self, tile: i32, amount: f64, pf: f64) {
        self.all.incrementBy(tile, amount);
        self.pf.incrementBy(tile, pf);
    }
    fn onComplete(&mut self, read_structure: &str) -> NativeResult<()> {
        fn round(x: f64) -> f64 {
            let lo = x.floor();
            ((if x - lo >= 0.5 { lo + 1. } else { lo }) as i64) as f64
        }
        fn percent(x: f64) -> NativeResult<f64> {
            // DecimalFormat("#.##") rounds to nearest even, followed by Double.valueOf.
            Ok(format!("{:.2}", x * 100.).parse::<f64>()?)
        }
        let m = &mut self.metrics;
        let mean = self.all.getMeanBinSize();
        m.MEAN_CLUSTERS_PER_TILE = round(mean);
        m.SD_CLUSTERS_PER_TILE = round(self.all.getStandardDeviationBinSize(mean));
        let mean = self.pf.getMeanBinSize();
        m.MEAN_PF_CLUSTERS_PER_TILE = round(mean);
        m.SD_PF_CLUSTERS_PER_TILE = round(self.pf.getStandardDeviationBinSize(mean));
        let rates = self.pf.divideByHistogram(&self.all)?;
        let mean = rates.getMeanBinSize();
        m.MEAN_PCT_PF_CLUSTERS_PER_TILE = if mean.is_nan() { 0. } else { percent(mean)? };
        m.SD_PCT_PF_CLUSTERS_PER_TILE = percent(rates.getStandardDeviationBinSize(mean))?;
        m.TOTAL_CLUSTERS = self.all.getSumOfValues() as i64;
        m.PF_CLUSTERS = self.pf.getSumOfValues() as i64;
        let structure = ReadStructure::parse(Some(read_structure))?;
        let reads = structure.templates.length();
        let mut bases = 0i32;
        for i in 0..reads {
            let descriptor = structure
                .templates
                .get(i)?
                .ok_or("java.lang.NullPointerException")?;
            bases = bases.wrapping_add(descriptor.length);
        }
        m.TOTAL_READS = m.TOTAL_CLUSTERS.wrapping_mul(i64::from(reads));
        m.PF_READS = m.PF_CLUSTERS.wrapping_mul(i64::from(reads));
        m.TOTAL_BASES = m.TOTAL_CLUSTERS.wrapping_mul(i64::from(bases));
        m.PF_BASES = m.PF_CLUSTERS.wrapping_mul(i64::from(bases));
        Ok(())
    }
    fn addMetricsToFile(
        &mut self,
        file: &mut MetricsFile<i32>,
        read_structure: &str,
    ) -> NativeResult<()> {
        self.onComplete(read_structure)?;
        file.addMetric(self.metrics.to_metric_base());
        Ok(())
    }
    fn addIlluminaMetricCounts(&mut self, other: &Self) {
        self.all.addHistogram(&other.all);
        self.pf.addHistogram(&other.pf);
    }
}
