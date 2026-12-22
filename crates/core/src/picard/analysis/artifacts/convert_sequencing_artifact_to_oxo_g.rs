//! Port of picard/analysis/artifacts/ConvertSequencingArtifactToOxoG.java (owner: T13).
use super::{
    error_summary_metrics::ErrorSummaryMetrics,
    sequencing_artifact_metrics::{
        BaitBiasDetailMetrics as Bait, BaitBiasSummaryMetrics, PreAdapterDetailMetrics as Pre,
        PreAdapterSummaryMetrics, SequencingArtifactMetrics as Names,
    },
    transition::Transition,
};
use crate::picard::{
    analysis::collect_oxo_g_metrics::CpcgMetrics,
    cmdline::command_line_program::NativeResult,
    metrics::multilevel_metrics::{MetricBean, metric_view},
    util::graph_utils::map_order,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricsFile},
    util::{IOUtil, IOUtilError, SequenceUtil},
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{
    collections::{HashMap, HashSet},
    path::Path,
};

fn error(class: &'static str, message: &str) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}
fn io_error(e: IOUtilError) -> JavaException {
    error(e.className(), e.getMessage())
}
fn read(path: &Path) -> NativeResult<MetricsFile<i32>> {
    let stream = IOUtil::openFileForReading(path).map_err(io_error)?;
    let mut table = MetricsFile::new();
    for schema in [
        Pre::schema(),
        Bait::schema(),
        PreAdapterSummaryMetrics::schema(),
        BaitBiasSummaryMetrics::schema(),
        ErrorSummaryMetrics::schema(),
        CpcgMetrics::schema(),
    ] {
        table.registerSchema(schema);
    }
    table
        .read(stream)
        .map_err(|e| error("htsjdk.samtools.SAMException", &e.to_string()))?;
    Ok(table)
}
fn cast<T: MetricBean>(row: &MetricBase) -> NativeResult<T> {
    let actual = row.getClassName();
    if actual != T::CLASS {
        let expected = T::CLASS;
        return Err(error("java.lang.ClassCastException",&format!("class {actual} cannot be cast to class {expected} ({actual} and {expected} are in unnamed module of loader 'app')")).into());
    }
    Ok(T::from_metric_base(row)?)
}
#[derive(Default)]
pub struct ConvertSequencingArtifactToOxoG {
    pub input_base: Option<String>,
    pub pre_adapter_in: Option<String>,
    pub bait_bias_in: Option<String>,
    pub output_base: Option<String>,
    pub oxog_out: Option<String>,
    pub headers: MetricsFile<i32>,
}
#[allow(non_snake_case)]
impl ConvertSequencingArtifactToOxoG {
    pub const OXOG_METRICS_EXT: &'static str = ".oxog_metrics";
    pub fn customCommandLineValidation(&mut self) -> Option<Vec<String>> {
        let mut errors = Vec::new();
        if self.output_base.is_none() {
            self.output_base = self.input_base.clone()
        }
        if self.pre_adapter_in.is_none() {
            if self.input_base.is_none() {
                errors.push("Must specify either INPUT_BASE or PRE_ADAPTER_IN".into());
            }
            self.pre_adapter_in = Some(format!(
                "{}{}",
                self.input_base.as_deref().unwrap_or("null"),
                Names::PRE_ADAPTER_DETAILS_EXT
            ));
        }
        if self.bait_bias_in.is_none() {
            if self.input_base.is_none() {
                errors.push("Must specify either INPUT_BASE or BAIT_BIAS_IN".into());
            }
            self.bait_bias_in = Some(format!(
                "{}{}",
                self.input_base.as_deref().unwrap_or("null"),
                Names::BAIT_BIAS_DETAILS_EXT
            ));
        }
        if self.oxog_out.is_none() {
            if self.output_base.is_none() {
                errors.push("Must specify either OUTPUT_BASE or OXOG_OUT".into());
            }
            self.oxog_out = Some(format!(
                "{}{}",
                self.output_base.as_deref().unwrap_or("null"),
                Self::OXOG_METRICS_EXT
            ));
        }
        (!errors.is_empty()).then_some(errors)
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let pre = self.pre_adapter_in.as_deref().map(Path::new);
        let bait = self.bait_bias_in.as_deref().map(Path::new);
        let output = self.oxog_out.as_deref().map(Path::new);
        IOUtil::assertFileIsReadableNullable(pre).map_err(io_error)?;
        IOUtil::assertFileIsReadableNullable(bait).map_err(io_error)?;
        IOUtil::assertFileIsWritableNullable(output).map_err(io_error)?;
        let first = read(pre.unwrap())?;
        // Keep rows in input order, sharing repeated library/context keys.
        // The first sample and four counts are the only payload used below.
        // Neither decoding failures nor transition lookup may mask a failed
        // second read. In particular, transition lookup initializes shared state.
        struct Counts {
            pro_ref: i64,
            pro_alt: i64,
            con_ref: i64,
            con_alt: i64,
        }
        let mut sample = None;
        let mut keys = HashMap::new();
        let mut rows = Vec::with_capacity(first.getMetrics().len());
        let mut pending = None;
        for row in first.getMetrics() {
            let v = match cast::<Pre>(row) {
                Ok(v) => v,
                Err(err) => {
                    pending = Some(err);
                    break;
                }
            };
            if rows.is_empty() {
                sample = v.SAMPLE_ALIAS;
            }
            let next = keys.len();
            let key = *keys.entry((v.LIBRARY, v.CONTEXT)).or_insert(next);
            rows.push((
                key,
                v.REF_BASE,
                v.ALT_BASE,
                Counts {
                    pro_ref: v.PRO_REF_BASES,
                    pro_alt: v.PRO_ALT_BASES,
                    con_ref: v.CON_REF_BASES,
                    con_alt: v.CON_ALT_BASES,
                },
            ));
        }
        drop(first);
        let mut names = vec![(None, None); keys.len()];
        for (label, key) in keys {
            names[key] = label;
        }
        let second = read(bait.unwrap())?;
        if rows.is_empty() && pending.is_none() {
            return Err(error(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
            .into());
        }
        let mut libraries = Vec::new();
        let mut contexts = Vec::new();
        let mut library_seen = HashSet::new();
        let mut context_seen = HashSet::new();
        let mut pre_index = HashMap::new();
        for (key, reference, alternate, counts) in rows {
            let (library, context) = &names[key];
            if !library_seen.contains(library) {
                library_seen.insert(library.clone());
                libraries.push(library.clone());
            }
            if reference == 'C' && !context_seen.contains(context) {
                context_seen.insert(context.clone());
                contexts.push(context.clone());
            }
            if Self::isOxoG(Transition::transitionOf(reference, alternate)?) {
                pre_index.insert(names[key].clone(), counts);
            }
        }
        drop(names);
        if let Some(err) = pending {
            return Err(err);
        }
        let mut bias_index = HashMap::new();
        for row in second.getMetrics() {
            let v = cast::<Bait>(row)?;
            if Self::isOxoG(Transition::transitionOf(v.REF_BASE, v.ALT_BASE)?) {
                if !library_seen.contains(&v.LIBRARY) {
                    return Err(error("java.lang.NullPointerException",r#"Cannot invoke "java.util.Map.put(Object, Object)" because the return value of "java.util.Map.get(Object)" is null"#).into());
                }
                bias_index.insert((v.LIBRARY.clone(), v.CONTEXT.clone()), v);
            }
        }
        drop(second);
        let mut file = MetricsFile::<i32>::new();
        for h in self.headers.getHeaders() {
            file.addHeader(h.clone());
        }
        let context_order = map_order(&contexts);
        for li in map_order(&libraries) {
            let lib = &libraries[li];
            for &ci in &context_order {
                let context = &contexts[ci];
                let bases = context.as_deref().ok_or_else(|| {
                    error(
                        "java.lang.NullPointerException",
                        "Cannot invoke \"String.length()\" because \"sequence\" is null",
                    )
                })?;
                let reverse = Some(SequenceUtil::reverseComplement(bases));
                let p = pre_index.get(&(lib.clone(), reverse)).ok_or_else(|| {
                    error(
                        "java.lang.NullPointerException",
                        r#"Cannot read field "PRO_REF_BASES" because "preAdapter" is null"#,
                    )
                })?;
                let b=bias_index.get(&(lib.clone(),context.clone())).ok_or_else(||error("java.lang.NullPointerException",r#"Cannot read field "FWD_CXT_REF_BASES" because "baitBiasFwd" is null"#))?;
                let mut out = CpcgMetrics {
                    SAMPLE_ALIAS: sample.clone(),
                    LIBRARY: lib.clone(),
                    CONTEXT: context.clone(),
                    TOTAL_SITES: 0,
                    TOTAL_BASES: p
                        .pro_ref
                        .wrapping_add(p.pro_alt)
                        .wrapping_add(p.con_ref)
                        .wrapping_add(p.con_alt),
                    REF_TOTAL_BASES: p.pro_ref.wrapping_add(p.con_ref),
                    REF_NONOXO_BASES: p.con_ref,
                    REF_OXO_BASES: p.pro_ref,
                    ALT_NONOXO_BASES: p.con_alt,
                    ALT_OXO_BASES: p.pro_alt,
                    C_REF_REF_BASES: b.FWD_CXT_REF_BASES,
                    G_REF_REF_BASES: b.REV_CXT_REF_BASES,
                    C_REF_ALT_BASES: b.FWD_CXT_ALT_BASES,
                    G_REF_ALT_BASES: b.REV_CXT_ALT_BASES,
                    ..Default::default()
                };
                out.compute_rates();
                file.addMetric(metric_view(&out.to_metric_base()).into_owned());
            }
        }
        file.writeFile(output.unwrap())?;
        Ok(0)
    }
    fn isOxoG(t: Transition) -> bool {
        matches!(t, Transition::CtoA | Transition::GtoT)
    }
}
