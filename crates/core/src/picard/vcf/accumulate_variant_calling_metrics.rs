//! Port of `picard/vcf/AccumulateVariantCallingMetrics.java` (owner: T27).

use super::{calling_metric_accumulator::Counts, collect_variant_calling_metrics as collect};
use crate::helpers::{
    hts_metrics2::Report,
    hts_records::{field, file, order_caps},
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    nio::picard_hts_path::PicardHtsPath,
    picard_exception::picard_exception,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricColumn, MetricSchema, MetricsFile},
    util::{FormatType, FormatValue},
};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    functions::{self, History, Key},
    runtime,
};
use std::collections::BTreeMap;

const CLASS: &str = "picard.vcf.AccumulateVariantCallingMetrics";
const DETAIL: &str =
    "SAMPLE_ALIAS\tHET_HOMVAR_RATIO\tPCT_GQ0_VARIANTS\tTOTAL_GQ0_VARIANTS\tTOTAL_HET_DEPTH";
const OLD: &str = "SAMPLE_ALIAS\tHET_HOMVAR_RATIO\tTOTAL_HET_DEPTH";
const SUMMARY: &str = concat!(
    "TOTAL_SNPS\tNUM_IN_DB_SNP\tNOVEL_SNPS\tFILTERED_SNPS\tPCT_DBSNP\tDBSNP_TITV\tNOVEL_TITV",
    "\tTOTAL_INDELS\tNOVEL_INDELS\tFILTERED_INDELS\tPCT_DBSNP_INDELS\tNUM_IN_DB_SNP_INDELS",
    "\tDBSNP_INS_DEL_RATIO\tNOVEL_INS_DEL_RATIO\tTOTAL_MULTIALLELIC_SNPS\tNUM_IN_DB_SNP_MULTIALLELIC",
    "\tTOTAL_COMPLEX_INDELS\tNUM_IN_DB_SNP_COMPLEX_INDELS\tSNP_REFERENCE_BIAS\tNUM_SINGLETONS"
);

#[derive(Default)]
pub struct AccumulateVariantCallingMetrics;

pub fn suffix(detail: bool) -> &'static str {
    if detail {
        ".variant_calling_detail_metrics"
    } else {
        ".variant_calling_summary_metrics"
    }
}
fn bean(detail: bool) -> String {
    let kind = if detail { "Detail" } else { "Summary" };
    format!("{}$VariantCalling{kind}Metrics", collect::CLASS)
}
fn columns(detail: bool) -> String {
    if detail {
        format!("{DETAIL}\t{SUMMARY}")
    } else {
        SUMMARY.into()
    }
}

fn kind(name: &str) -> FormatType<'static> {
    use FormatType::*;
    match name {
        "SAMPLE_ALIAS" => String,
        "PCT_DBSNP" | "PCT_DBSNP_INDELS" => Float,
        "DBSNP_TITV"
        | "NOVEL_TITV"
        | "DBSNP_INS_DEL_RATIO"
        | "NOVEL_INS_DEL_RATIO"
        | "TOTAL_MULTIALLELIC_SNPS"
        | "NUM_IN_DB_SNP_MULTIALLELIC"
        | "TOTAL_COMPLEX_INDELS"
        | "NUM_IN_DB_SNP_COMPLEX_INDELS"
        | "SNP_REFERENCE_BIAS"
        | "HET_HOMVAR_RATIO"
        | "PCT_GQ0_VARIANTS" => Double,
        _ => Long,
    }
}

// Check the language before launch. The second accepted detail schema
// predates the two GQ0 fields. No arbitrary class names or histograms.
pub fn supports(data: &[u8], detail: bool) -> bool {
    let Ok(text) = std::str::from_utf8(data) else {
        return false;
    };
    if !text.is_ascii()
        || text
            .bytes()
            .any(|b| b.is_ascii_control() && !matches!(b, b'\n' | b'\t'))
    {
        return false;
    }
    let mut lines = text.trim_end_matches('\n').lines().peekable();
    while lines.peek() == Some(&"## htsjdk.samtools.metrics.StringHeader") {
        lines.next();
        if !lines
            .next()
            .is_some_and(|s| s.starts_with("# ") && s.len() > 2)
        {
            return false;
        }
    }
    while lines.peek() == Some(&"") {
        lines.next();
    }
    if lines.next() != Some(format!("## METRICS CLASS\t{}", bean(detail)).as_str()) {
        return false;
    }
    let Some(header) = lines.next() else {
        return false;
    };
    if header != columns(detail) && !(detail && header == format!("{OLD}\t{SUMMARY}")) {
        return false;
    }
    let fields: Vec<_> = header.split('\t').collect();
    for (i, line) in lines.enumerate() {
        if i >= 128 || line.split('\t').count() != fields.len() {
            return false;
        }
        for (&name, v) in fields.iter().zip(line.split('\t')) {
            let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
            let valid = match kind(name) {
                FormatType::String => {
                    !v.is_empty()
                        && v.len() <= 64
                        && v.bytes()
                            .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b))
                }
                FormatType::Long => digits(v) && v.len() <= 9,
                _ => {
                    v == "?"
                        || v == "NaN"
                        || v.len() <= 18
                            && (digits(v)
                                || v.split_once('.')
                                    .is_some_and(|(a, b)| digits(a) && digits(b)))
                            && v.parse::<f64>().is_ok_and(|x| {
                                x <= if name == "SNP_REFERENCE_BIAS" {
                                    1.
                                } else {
                                    1e9
                                }
                            })
                }
            };
            if !valid {
                return false;
            }
        }
    }
    true
}

fn load<T: Transport>(
    ch: &mut Channel<T>,
    prefix: &str,
    detail: bool,
) -> Result<Vec<MetricBase>, Fault> {
    let path = format!("{prefix}{}", suffix(detail));
    bytes::assert_file_is_readable(ch, &JavaString::of(&path))?;
    let data = std::fs::read(&path).map_err(|_| {
        picard_exception(
            ch,
            &JavaString::of(&format!(
                "Cannot read from metrics files with prefix {prefix}."
            )),
        )
    })?;
    let mut metrics = MetricsFile::<i32>::new();
    metrics.registerSchema(MetricSchema::new(
        bean(detail),
        columns(detail)
            .split('\t')
            .map(|s| MetricColumn::new(s, kind(s))),
    ));
    metrics
        .read(data.as_slice())
        .map_err(|e| Fault::Internal(format!("preflighted metrics changed: {e}")))?;
    Ok(metrics.getMetrics().to_vec())
}

// VariantCallingSummaryMetrics.calculateFromDerivedFields. Recover the
// integer observations for each shard before adding them to the totals.
fn merge<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    sum: &mut Counts,
    metric: &MetricBase,
    summary_depth: Option<i64>,
) -> Result<i64, Fault> {
    // RuHTSJDK returns schema order (DETAIL followed by SUMMARY, or
    // SUMMARY alone), filling in any missing primitive fields with zero.
    let fields = metric.fields();
    let detail = summary_depth.is_none();
    let first = if detail { 5 } else { 0 };
    let long = |i: usize| match fields[i].value {
        FormatValue::Long(n) => n,
        _ => 0,
    };
    let double = |i: usize| match fields[i].value {
        FormatValue::Double(n) => n,
        _ => 0.,
    };
    let n = |i: usize| long(first + i);
    let f = |i: usize| double(first + i);
    let depth = summary_depth.unwrap_or_else(|| long(4));
    let invert = |x: i64, r: f64| if r.is_nan() { 0. } else { x as f64 / (r + 1.) };
    let args = [
        invert(n(2), f(6)),
        invert(n(1), f(5)),
        invert(n(8), f(13)),
        invert(n(11), f(12)),
        if f(18).is_nan() {
            0.
        } else {
            depth as f64 * f(18)
        },
        if detail { invert(n(0), double(1)) } else { 0. },
    ];
    let values = functions::math(ch, caps, functions::Function::Round, &args)?;
    for i in 0..2 {
        let tv = values[i] as i64;
        let del = values[2 + i] as i64;
        sum.transversions[i] += tv;
        sum.transitions[i] += n([2, 1][i]) - tv;
        sum.deletions[i] += del;
        sum.insertions[i] += n([8, 11][i]) - del;
    }
    sum.snps += n(0);
    sum.db_snps += n(1);
    sum.filtered_snps += n(3);
    sum.indels += n(7);
    sum.filtered_indels += n(9);
    sum.db_indels += n(11);
    sum.multi += f(14);
    sum.db_multi += f(15);
    sum.complex += f(16);
    sum.db_complex += f(17);
    sum.singletons += n(19);
    sum.ref_obs += values[4] as i64;
    sum.alt_obs += depth - values[4] as i64;
    if detail {
        sum.hom_var += values[5] as i64;
        sum.het += n(0) - values[5] as i64;
        sum.gq0 += long(3);
    }
    Ok(depth)
}

fn finish<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    m: &Counts,
    name: Option<&str>,
) -> Result<Vec<Value>, Fault> {
    use Value::{Long, Str};
    let depth = m.ref_obs + m.alt_obs;
    let ratio = |x: i64, y: i64| (false, x as f64, y as f64);
    let guarded = |x, y| if y > 0 { ratio(x, y) } else { ratio(0, 1) };
    let numbers = [
        ratio(m.het, m.hom_var),
        ratio(m.gq0, m.het + m.hom_var),
        (true, m.db_snps as f64, m.snps as f64),
        guarded(m.transitions[1], m.transversions[1]),
        guarded(m.transitions[0], m.transversions[0]),
        (true, m.db_indels as f64, m.indels as f64),
        guarded(m.insertions[1], m.deletions[1]),
        guarded(m.insertions[0], m.deletions[0]),
        (false, m.multi, 1.),
        (false, m.db_multi, 1.),
        (false, m.complex, 1.),
        (false, m.db_complex, 1.),
        ratio(m.ref_obs, depth),
    ];
    let decimals = functions::metric_ratios(ch, caps, &numbers)?;
    let cells = |range: std::ops::Range<usize>| decimals[range].iter().cloned().map(Str);
    let mut row = Vec::new();
    if let Some(name) = name {
        row.push(Str(JavaString::of(name)));
        row.extend(cells(0..2));
        row.extend([Long(m.gq0), Long(depth)]);
    }
    row.extend([m.snps, m.db_snps, m.snps - m.db_snps, m.filtered_snps].map(Long));
    row.extend(cells(2..5));
    row.extend([m.indels, m.indels - m.db_indels, m.filtered_indels].map(Long));
    row.extend(cells(5..6));
    row.push(Long(m.db_indels));
    row.extend(cells(6..13));
    row.push(Long(m.singletons));
    Ok(row)
}

impl<T: Transport> Program<T> for AccumulateVariantCallingMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let output = JavaString::of(&file(clp, CLASS, "OUTPUT")?);
        let prefix = runtime::file_absolute_path(clp.ch, &output)?;
        let [detail_out, summary_out] =
            [true, false].map(|d| JavaString::of(&format!("{prefix}{}", suffix(d))));
        bytes::assert_file_is_writable(clp.ch, &detail_out)?;
        bytes::assert_file_is_writable(clp.ch, &summary_out)?;
        let Value::List(inputs) = field(clp, CLASS, "INPUT")? else {
            return Err(Fault::Internal("missing input".into()));
        };
        let paths = inputs
            .into_iter()
            .map(|v| {
                let Value::HtsPath { raw, .. } = v else {
                    return Err(Fault::Internal("invalid metrics prefix".into()));
                };
                let path = PicardHtsPath::new(raw).to_file(clp.ch)?;
                Ok(runtime::file_absolute_path(clp.ch, &path)?.to_string_lossy())
            })
            .collect::<Result<Vec<_>, Fault>>()?;
        let caps = order_caps(clp.ch)?;
        let mut h = History::new();
        let map = h.map(None);
        let mut names = Vec::new();
        let mut samples = BTreeMap::new();
        let mut total = Counts::default();
        for path in paths {
            let mut depth = 0;
            for row in load(clp.ch, &path, true)? {
                let FormatValue::String(name) = &row.fields()[0].value else {
                    return Err(Fault::Internal("missing sample".into()));
                };
                let key = h.key(Key::Value(Value::Str(JavaString::of(name))));
                h.compute_if_absent(map, key);
                names.push(name.clone());
                depth += merge(
                    clp.ch,
                    &caps,
                    samples.entry(name.clone()).or_default(),
                    &row,
                    None,
                )?;
            }
            let rows = load(clp.ch, &path, false)?;
            if rows.len() != 1 {
                return Err(picard_exception(
                    clp.ch,
                    &JavaString::of(&format!(
                        "Expected 1 row in the summary metrics file but saw {}",
                        rows.len()
                    )),
                ));
            }
            merge(clp.ch, &caps, &mut total, &rows[0], Some(depth))?;
        }
        h.ask(map);
        let mut detail = Report::default();
        for &i in &functions::orders(clp.ch, &caps, &[h])?[0][0] {
            let name = &names[i as usize];
            detail
                .rows
                .push(finish(clp.ch, &caps, &samples[name], Some(name))?);
        }
        detail.write(clp, &detail_out, &bean(true), &columns(true), "")?;
        let mut summary = Report::default();
        summary.rows.push(finish(clp.ch, &caps, &total, None)?);
        summary.write(clp, &summary_out, &bean(false), SUMMARY, "")?;
        Ok(0)
    }
}
