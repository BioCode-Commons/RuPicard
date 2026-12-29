//! Port of picard/vcf/AccumulateVariantCallingMetrics.java (owner T27).
use super::collect_variant_calling_metrics::{
    VariantCallingDetailMetrics as Detail, VariantCallingSummaryMetrics as Summary, write_metrics,
};
use crate::helpers::exceptions;
use crate::{
    helpers::hts_batch::read_native_beans, picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        metrics::{MetricBase, MetricsFile},
        util::{FormatValue, IOUtil},
    },
};
use rupicard_jdk::java::util::hash_map::JavaHashMap;
use std::{collections::HashMap, io};

pub struct AccumulateVariantCallingMetrics<'a> {
    pub input: &'a [String],
    pub output: &'a str,
    pub headers: MetricsFile<i32>,
}

impl AccumulateVariantCallingMetrics<'_> {
    #[allow(non_snake_case)]
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let output = IOUtil::absolutePath(self.output)?;
        let output = output.to_str().ok_or("Non-UTF8 file name")?;
        let detail_path = format!("{output}.{}", Detail::getFileExtension());
        let summary_path = format!("{output}.{}", Summary::getFileExtension());
        IOUtil::assertFileIsWritable(&detail_path)?;
        IOUtil::assertFileIsWritable(&summary_path)?;

        let mut samples = SampleMap::new();
        let mut summary = Summary::default();
        // PicardHtsPath.toPaths resolves the entire argument list before
        // opening the first pair. A bad later URI must fail here.
        let inputs = self
            .input
            .iter()
            .map(|raw| -> NativeResult<_> {
                Ok(IOUtil::absolutePath(HtsPath::new(raw)?.toPath()?)?)
            })
            .collect::<NativeResult<Vec<_>>>()?;
        for path in inputs {
            let prefix = path.to_str().ok_or("Non-UTF8 file name")?;
            let mut total_het_depth = 0i64;
            for bean in read_rows(prefix, true)? {
                let mut detail = calling_metric(&bean, true)?;
                detail.calculateFromDerivedFields();
                total_het_depth = total_het_depth.wrapping_add(detail.TOTAL_HET_DEPTH);
                samples
                    .compute_if_absent(detail.SAMPLE_ALIAS.clone(), Detail::default)
                    .merge(&detail)?;
            }

            let rows = read_rows(prefix, false)?;
            if rows.len() != 1 {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!(
                        "Expected 1 row in the summary metrics file but saw {}",
                        rows.len()
                    ),
                )
                .into());
            }
            let mut shard = calling_metric(&rows[0], false)?.summary;
            shard.calculateFromDerivedFields(total_het_depth);
            summary.merge(&shard)?;
        }

        write_metrics(
            &self.headers,
            &detail_path,
            samples.into_values().map(|mut row| {
                row.calculateDerivedFields();
                row.as_metric()
            }),
        )?;
        summary.calculateDerivedFields();
        write_metrics(&self.headers, &summary_path, [summary.as_metric()])?;
        Ok(0)
    }
}

fn read_rows(prefix: &str, detail: bool) -> NativeResult<Vec<MetricBase>> {
    let extension = if detail {
        Detail::getFileExtension()
    } else {
        Summary::getFileExtension()
    };
    let path = format!("{prefix}.{extension}");
    IOUtil::assertFileIsReadable(&path)?;
    // Parse the complete file (including any histograms) before casting a
    // row. This also supplies defaults for columns absent in older files.
    match read_native_beans(&path) {
        Ok(rows) => Ok(rows),
        Err(e) if e.kind() != io::ErrorKind::InvalidData => Err(exceptions::error(
            "picard.PicardException",
            format!("Cannot read from metrics files with prefix {prefix}."),
        )
        .into()),
        Err(e) => Err(e.into()),
    }
}

const DETAIL_CLASS: &str = "picard.vcf.CollectVariantCallingMetrics$VariantCallingDetailMetrics";
const SUMMARY_CLASS: &str = "picard.vcf.CollectVariantCallingMetrics$VariantCallingSummaryMetrics";

// A detail instance is also a summary. The reverse cast is illegal.
fn calling_metric(bean: &MetricBase, detail: bool) -> NativeResult<Detail> {
    let name = bean.getClassName();
    if name != DETAIL_CLASS && (detail || name != SUMMARY_CLASS) {
        let target = if detail { DETAIL_CLASS } else { SUMMARY_CLASS };
        return Err(exceptions::error("java.lang.ClassCastException", format!("class {name} cannot be cast to class {target} ({name} and {target} are in unnamed module of loader 'app')")).into());
    }
    let mut row = Detail::default();
    for field in bean.fields() {
        match (field.name.as_str(), &field.value) {
            ("SAMPLE_ALIAS", FormatValue::Null) => (),
            ("SAMPLE_ALIAS", FormatValue::String(s)) => row.SAMPLE_ALIAS = Some(s.clone()),
            ("TOTAL_SNPS", FormatValue::Long(v)) => row.TOTAL_SNPS = *v,
            ("NUM_IN_DB_SNP", FormatValue::Long(v)) => row.NUM_IN_DB_SNP = *v,
            ("NOVEL_SNPS", FormatValue::Long(v)) => row.NOVEL_SNPS = *v,
            ("FILTERED_SNPS", FormatValue::Long(v)) => row.FILTERED_SNPS = *v,
            ("PCT_DBSNP", FormatValue::Float(v)) => row.PCT_DBSNP = *v,
            ("DBSNP_TITV", FormatValue::Double(v)) => row.DBSNP_TITV = *v,
            ("NOVEL_TITV", FormatValue::Double(v)) => row.NOVEL_TITV = *v,
            ("TOTAL_INDELS", FormatValue::Long(v)) => row.TOTAL_INDELS = *v,
            ("NOVEL_INDELS", FormatValue::Long(v)) => row.NOVEL_INDELS = *v,
            ("FILTERED_INDELS", FormatValue::Long(v)) => row.FILTERED_INDELS = *v,
            ("PCT_DBSNP_INDELS", FormatValue::Float(v)) => row.PCT_DBSNP_INDELS = *v,
            ("NUM_IN_DB_SNP_INDELS", FormatValue::Long(v)) => row.NUM_IN_DB_SNP_INDELS = *v,
            ("DBSNP_INS_DEL_RATIO", FormatValue::Double(v)) => row.DBSNP_INS_DEL_RATIO = *v,
            ("NOVEL_INS_DEL_RATIO", FormatValue::Double(v)) => row.NOVEL_INS_DEL_RATIO = *v,
            ("TOTAL_MULTIALLELIC_SNPS", FormatValue::Double(v)) => row.TOTAL_MULTIALLELIC_SNPS = *v,
            ("NUM_IN_DB_SNP_MULTIALLELIC", FormatValue::Double(v)) => {
                row.NUM_IN_DB_SNP_MULTIALLELIC = *v
            }
            ("TOTAL_COMPLEX_INDELS", FormatValue::Double(v)) => row.TOTAL_COMPLEX_INDELS = *v,
            ("NUM_IN_DB_SNP_COMPLEX_INDELS", FormatValue::Double(v)) => {
                row.NUM_IN_DB_SNP_COMPLEX_INDELS = *v
            }
            ("SNP_REFERENCE_BIAS", FormatValue::Double(v)) => row.SNP_REFERENCE_BIAS = *v,
            ("NUM_SINGLETONS", FormatValue::Long(v)) => row.NUM_SINGLETONS = *v,
            ("HET_HOMVAR_RATIO", FormatValue::Double(v)) => row.HET_HOMVAR_RATIO = *v,
            ("PCT_GQ0_VARIANTS", FormatValue::Double(v)) => row.PCT_GQ0_VARIANTS = *v,
            ("TOTAL_GQ0_VARIANTS", FormatValue::Long(v)) => row.TOTAL_GQ0_VARIANTS = *v,
            ("TOTAL_HET_DEPTH", FormatValue::Long(v)) => row.TOTAL_HET_DEPTH = *v,
            (column, _) => {
                return Err(exceptions::error(
                    "htsjdk.samtools.SAMException",
                    format!("Error setting field {column} on class of type {name}"),
                )
                .into());
            }
        }
    }
    Ok(row)
}

/// A `HashMap<String, T>` with a nullable key, in Java's iteration order.
pub(crate) struct SampleMap<T> {
    order: JavaHashMap<Option<String>, usize>,
    values: Vec<T>,
    /// The places of the names in `values`, for lookups of borrowed names.
    places: HashMap<String, usize>,
}

impl<T> SampleMap<T> {
    pub(crate) fn new() -> Self {
        Self::in_map(JavaHashMap::new())
    }

    pub(crate) fn with_capacity(n: usize) -> Self {
        let n = i32::try_from(n).unwrap_or(i32::MAX);
        Self::in_map(JavaHashMap::with_initial_capacity(n).unwrap_or_default())
    }

    fn in_map(order: JavaHashMap<Option<String>, usize>) -> Self {
        Self {
            order,
            values: Vec::new(),
            places: HashMap::new(),
        }
    }

    /// `computeIfAbsent`, and `Collectors.groupingBy`.
    pub(crate) fn compute_if_absent(
        &mut self,
        key: Option<String>,
        new: impl FnOnce() -> T,
    ) -> &mut T {
        let place = *self.order.compute_if_absent(key, |key| {
            if let Some(name) = key {
                self.places.insert(name.clone(), self.values.len());
            }
            self.values.push(new());
            self.values.len() - 1
        });
        &mut self.values[place]
    }

    /// `get`, and `put` if there is no value.
    pub(crate) fn get_or_insert(&mut self, key: Option<String>, new: impl FnOnce() -> T) -> &mut T {
        let place = match self.order.get(&key) {
            Some(&place) => place,
            None => {
                let place = self.values.len();
                self.values.push(new());
                if let Some(name) = &key {
                    self.places.insert(name.clone(), place);
                }
                self.order.put(key, place);
                place
            }
        };
        &mut self.values[place]
    }

    pub(crate) fn get_or_insert_str(&mut self, key: &str, new: impl FnOnce() -> T) -> &mut T {
        match self.places.get(key) {
            Some(&place) => &mut self.values[place],
            None => self.get_or_insert(Some(key.to_owned()), new),
        }
    }

    pub(crate) fn values(&self) -> impl Iterator<Item = &T> {
        self.order.iter().map(|(_, &place)| &self.values[place])
    }

    pub(crate) fn into_values(self) -> impl Iterator<Item = T> {
        let mut values: Vec<_> = self.values.into_iter().map(Some).collect();
        self.order
            .into_iter()
            .filter_map(move |(_, place)| values[place].take())
    }
}
