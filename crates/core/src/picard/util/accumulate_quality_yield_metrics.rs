//! Port of `picard/util/AccumulateQualityYieldMetrics.java` (owner: T10).

use ruhtsjdk::htsjdk::samtools::util::FormatValue;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

use crate::helpers::hts_metrics2::{open_metrics, write_metrics};
use crate::helpers::hts_records::{exception, field, file};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::samtools::metrics::{
    MetricBase, MetricColumn, MetricHistogramKey, MetricSchema, MetricsFile,
};
use ruhtsjdk::htsjdk::samtools::util::{FormatType, IOUtil};
use rupicard_boundary::channel::Channel;
use std::io::Read;

const CLASS: &str = "picard.util.AccumulateQualityYieldMetrics";

#[derive(Default)]
pub struct AccumulateQualityYieldMetrics;

impl<T: Transport> Program<T> for AccumulateQualityYieldMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let output = JavaString::of(&file(clp, CLASS, "OUTPUT")?);
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let Value::List(inputs) = field(clp, CLASS, "INPUT")? else {
            return Err(Fault::Internal("missing INPUT".into()));
        };
        let mut sums = [0i64; 11];
        for input in inputs {
            let Value::File(path) = input else {
                return Err(Fault::Internal("non-file INPUT".into()));
            };
            let row = read_first(clp.ch, &path)?;
            match row.getClassName() {
                QUALITY => (),
                FLOW | VARIANT => {
                    return Err(picard_exception(
                        clp.ch,
                        &JavaString::of("Only objects of the same type can be merged"),
                    ));
                }
                name => {
                    return Err(exception(
                        clp.ch,
                        "java.lang.ClassCastException",
                        Some(format!(
                            "class {name} cannot be cast to class picard.analysis.MergeableMetricBase ({name} and picard.analysis.MergeableMetricBase are in unnamed module of loader 'app')"
                        )),
                    ));
                }
            }
            // Schema order, including fields omitted in this file. The one
            // int is derived, so the per-file value never contributes.
            for (sum, field) in sums.iter_mut().zip(row.fields()) {
                if let FormatValue::Long(value) = field.value {
                    *sum = sum.wrapping_add(value);
                }
            }
        }
        sums[2] = if sums[0] == 0 {
            0
        } else {
            i64::from(sums[3].wrapping_div(sums[0]) as i32)
        };
        let output_file = open_metrics(clp.ch, &output)?;
        let row = runtime::format(
            clp.ch,
            "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d",
            &sums.map(Value::Long),
        )?;
        // Stock constructs a fresh MetricsFile without command headers.
        write_metrics(
            output_file,
            &format!("\n## METRICS CLASS\t{QUALITY}\n{COLUMNS}\n{row}\n\n\n"),
        )?;
        Ok(0)
    }
}

// MetricsFile.readBeans must parse the histogram even though only row zero is merged.
const QUALITY: &str = "picard.analysis.CollectQualityYieldMetrics$QualityYieldMetrics";
const COLUMNS: &str = concat!(
    "TOTAL_READS\tPF_READS\tREAD_LENGTH\tTOTAL_BASES\tPF_BASES\t",
    "Q20_BASES\tPF_Q20_BASES\tQ30_BASES\tPF_Q30_BASES\t",
    "Q20_EQUIVALENT_YIELD\tPF_Q20_EQUIVALENT_YIELD"
);
const FLOW: &str = "picard.analysis.CollectQualityYieldMetricsFlow$QualityYieldMetricsFlow";
const VARIANT: &str = "picard.vcf.CollectVariantCallingMetrics$VariantCallingSummaryMetrics";
const GC: &str = "picard.analysis.GcBiasSummaryMetrics";
const SAM: &str = "htsjdk.samtools.SAMException";

fn register<K: MetricHistogramKey>(file: &mut MetricsFile<K>) {
    use FormatType::*;
    file.registerSchema(MetricSchema::new(
        QUALITY,
        COLUMNS
            .split('\t')
            .map(|n| MetricColumn::new(n, if n == "READ_LENGTH" { Int } else { Long })),
    ));
    for (class, groups) in [
        (
            FLOW,
            &[
                (
                    Long,
                    "TOTAL_READS PF_READS PF_FLOWS PF_Q20_FLOWS PF_Q30_FLOWS PF_Q20_EQUIVALENT_YIELD",
                ),
                (Int, "MEAN_PF_READ_NUMBER_OF_FLOWS"),
                (Double, "PCT_PF_Q20_FLOWS PCT_PF_Q30_FLOWS"),
            ][..],
        ),
        (
            VARIANT,
            &[
                (
                    Long,
                    "TOTAL_SNPS NUM_IN_DB_SNP NOVEL_SNPS FILTERED_SNPS TOTAL_INDELS NOVEL_INDELS FILTERED_INDELS NUM_IN_DB_SNP_INDELS NUM_SINGLETONS",
                ),
                (
                    Double,
                    "DBSNP_TITV NOVEL_TITV DBSNP_INS_DEL_RATIO NOVEL_INS_DEL_RATIO TOTAL_MULTIALLELIC_SNPS NUM_IN_DB_SNP_MULTIALLELIC TOTAL_COMPLEX_INDELS NUM_IN_DB_SNP_COMPLEX_INDELS SNP_REFERENCE_BIAS",
                ),
            ][..],
        ),
        (
            GC,
            &[
                (
                    String,
                    "ACCUMULATION_LEVEL READS_USED SAMPLE LIBRARY READ_GROUP",
                ),
                (Int, "WINDOW_SIZE"),
                (Long, "TOTAL_CLUSTERS ALIGNED_READS"),
                (
                    Double,
                    "AT_DROPOUT GC_DROPOUT GC_NC_0_19 GC_NC_20_39 GC_NC_40_59 GC_NC_60_79 GC_NC_80_100",
                ),
            ][..],
        ),
    ] {
        file.registerSchema(MetricSchema::new(
            class,
            groups.iter().flat_map(|&(kind, names)| {
                names
                    .split_ascii_whitespace()
                    .map(move |name| MetricColumn::new(name, kind))
            }),
        ));
    }
}

fn read_fault<T: Transport>(ch: &mut Channel<T>, msg: String) -> Fault {
    let cause = if let Some(name) = msg.strip_prefix("Could not locate class with name ") {
        if !name.contains('.') {
            let n = rupicard_boundary::value::Value::Int(name.encode_utf16().count() as i32);
            return match runtime::format(ch, "begin -1, end %d, length %d", &[n.clone(), n]) {
                Ok(text) => throwable(
                    ch,
                    "java.lang.StringIndexOutOfBoundsException",
                    Some(&text),
                    None,
                ),
                Err(e) => e,
            };
        }
        Some(exception(
            ch,
            "java.lang.ClassNotFoundException",
            Some(name.into()),
        ))
    } else if let Some((field, class)) = msg
        .strip_prefix("Error setting field ")
        .and_then(|m| m.split_once(" on class of type "))
    {
        let kind = match field {
            "READ_LENGTH" | "WINDOW_SIZE" | "MEAN_PF_READ_NUMBER_OF_FLOWS" => "int",
            _ => "long",
        };
        Some(exception(
            ch,
            "java.lang.IllegalArgumentException",
            Some(format!(
                "Can not set {kind} field {class}.{field} to null value"
            )),
        ))
    } else {
        None
    };
    if let Some(cause) = cause {
        return match cause {
            Fault::Thrown(token) => throwable(ch, SAM, Some(&JavaString::of(&msg)), Some(&token)),
            e => e,
        };
    }
    let class = if msg.starts_with("For input string:") {
        "java.lang.NumberFormatException"
    } else if msg.starts_with("Index ") {
        "java.lang.ArrayIndexOutOfBoundsException"
    } else if msg.starts_with("Consecutive header") || msg.starts_with("Header class must") {
        "java.lang.IllegalStateException"
    } else {
        SAM
    };
    exception(ch, class, Some(msg))
}

fn first<K: MetricHistogramKey>(data: &[u8]) -> Result<Option<MetricBase>, std::io::Error> {
    let mut file = MetricsFile::<K>::new();
    register(&mut file);
    file.read(data)?;
    Ok(file.getMetrics().first().cloned())
}

fn read_first<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<MetricBase, Fault> {
    let mut data = Vec::new();
    IOUtil::openFileForBufferedReading(path.to_string_lossy())
        .map_err(|e| Fault::Internal(format!("metrics input after preflight: {e}")))?
        .read_to_end(&mut data)
        .map_err(|e| Fault::Internal(format!("reading metrics: {e}")))?;
    let text = String::from_utf8_lossy(&data);
    let key = text
        .split(['\n', '\r'])
        .find_map(|l| l.trim().strip_prefix("## HISTOGRAM\t"))
        .map(str::trim);
    match key {
        Some("java.lang.Double") => first::<f64>(&data),
        Some("java.lang.Float") => first::<f32>(&data),
        Some("java.lang.Long") => first::<i64>(&data),
        Some("java.lang.Short") => first::<i16>(&data),
        Some("java.lang.String") => first::<String>(&data),
        Some("java.lang.Character") => first::<char>(&data),
        Some("java.lang.Boolean") => first::<bool>(&data),
        _ => first::<i32>(&data),
    }
    .map_err(|e| read_fault(ch, e.to_string()))?
    .ok_or_else(|| {
        exception(
            ch,
            "java.lang.IndexOutOfBoundsException",
            Some("Index 0 out of bounds for length 0".into()),
        )
    })
}
