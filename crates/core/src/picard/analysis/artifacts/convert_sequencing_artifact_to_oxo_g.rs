//! Port of `picard/analysis/artifacts/ConvertSequencingArtifactToOxoG.java` (owner: T13).

use crate::helpers::hts_metrics3::{null, set_order};
use crate::helpers::hts_records::{exception, field, file};
use crate::picard::analysis::collect_oxo_g_metrics::{Cpcg, write_cpcg};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::metrics::{MetricBase, MetricColumn, MetricSchema, MetricsFile};
use ruhtsjdk::htsjdk::samtools::util::{FormatType, FormatValue, SequenceUtil};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::collections::BTreeMap;

const CLASS: &str = "picard.analysis.artifacts.ConvertSequencingArtifactToOxoG";
const PRE: [&str; 4] = [
    "PRO_REF_BASES",
    "PRO_ALT_BASES",
    "CON_REF_BASES",
    "CON_ALT_BASES",
];
const BAIT: [&str; 4] = [
    "FWD_CXT_REF_BASES",
    "FWD_CXT_ALT_BASES",
    "REV_CXT_REF_BASES",
    "REV_CXT_ALT_BASES",
];

#[derive(Default)]
pub struct ConvertSequencingArtifactToOxoG;

fn read<T: Transport>(
    ch: &mut Channel<T>,
    path: &str,
    pre: bool,
) -> Result<Vec<MetricBase>, Fault> {
    use FormatType::*;
    let mut fields = vec![
        ("SAMPLE_ALIAS", String),
        ("LIBRARY", String),
        ("REF_BASE", Char),
        ("ALT_BASE", Char),
        ("CONTEXT", String),
    ];
    fields.extend(if pre { PRE } else { BAIT }.map(|name| (name, Long)));
    if !pre {
        fields.extend([("FWD_ERROR_RATE", Double), ("REV_ERROR_RATE", Double)]);
    }
    fields.extend([("ERROR_RATE", Double), ("QSCORE", Double)]);
    let name = if pre {
        "PreAdapterDetailMetrics"
    } else {
        "BaitBiasDetailMetrics"
    };
    let schema = MetricSchema::new(
        format!("picard.analysis.artifacts.SequencingArtifactMetrics${name}"),
        fields
            .into_iter()
            .map(|(key, kind)| MetricColumn::new(key, kind)),
    );
    MetricsFile::<i32>::readBeansWithSchema(path, &schema)
        .map_err(|e| exception(ch, "htsjdk.samtools.SAMException", Some(e.to_string())))
}

fn value<'a>(m: &'a MetricBase, key: &str) -> &'a FormatValue {
    m.fields()
        .iter()
        .find(|f| f.name == key)
        .map_or(&FormatValue::Null, |f| &f.value)
}
fn text<'a>(m: &'a MetricBase, key: &str) -> &'a str {
    if let FormatValue::String(s) = value(m, key) {
        s
    } else {
        ""
    }
}
fn index<'a>(rows: &'a [MetricBase], names: [&str; 4]) -> BTreeMap<(&'a str, &'a str), [i64; 4]> {
    let mut lookup = BTreeMap::new();
    for m in rows {
        use FormatValue::Char;
        if matches!(
            (value(m, "REF_BASE"), value(m, "ALT_BASE")),
            (Char('C'), Char('A')) | (Char('G'), Char('T'))
        ) {
            let [x, y, z, w] = names.map(|k| {
                if let FormatValue::Long(v) = value(m, k) {
                    *v
                } else {
                    0
                }
            });
            lookup.insert((text(m, "LIBRARY"), text(m, "CONTEXT")), [x, z, y, w]);
        }
    }
    lookup
}

impl<T: Transport> Program<T> for ConvertSequencingArtifactToOxoG {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        // INPUT_BASE would need preflight on two derived input paths.
        let pre = file(clp, CLASS, "PRE_ADAPTER_IN")?;
        let bait = file(clp, CLASS, "BAIT_BIAS_IN")?;
        let out = match field(clp, CLASS, "OXOG_OUT")? {
            Value::File(s) => s,
            _ => JavaString::of(&format!(
                "{}.oxog_metrics",
                file(clp, CLASS, "OUTPUT_BASE")?
            )),
        };
        bytes::assert_file_is_writable(clp.ch, &out)?;
        let pre = read(clp.ch, &pre, true)?;
        let bait = read(clp.ch, &bait, false)?;
        let first = pre.first().ok_or_else(|| {
            exception(
                clp.ch,
                "java.lang.IndexOutOfBoundsException",
                Some("Index 0 out of bounds for length 0".into()),
            )
        })?;
        let sample = text(first, "SAMPLE_ALIAS");
        let caps = caps(runtime::memory(clp.ch)?.max)?;
        let libs = set_order(
            clp.ch,
            &caps,
            pre.iter().map(|m| text(m, "LIBRARY").into()).collect(),
        )?;
        let contexts = set_order(
            clp.ch,
            &caps,
            pre.iter()
                .filter(|m| matches!(value(m, "REF_BASE"), FormatValue::Char('C')))
                .map(|m| text(m, "CONTEXT").into())
                .collect(),
        )?;
        let adapter = index(&pre, PRE);
        let bias = index(&bait, BAIT);
        let mut rows = Vec::new();
        for lib in libs {
            for ctx in &contexts {
                let rev = SequenceUtil::reverseComplement(ctx);
                let &[pro, con, alt_pro, alt_con] =
                    adapter.get(&(lib.as_str(), rev.as_str())).ok_or_else(|| {
                        null(
                            clp.ch,
                            r#"Cannot read field "PRO_REF_BASES" because "preAdapter" is null"#,
                        )
                    })?;
                let &counts = bias.get(&(lib.as_str(), ctx.as_str())).ok_or_else(|| {
                    null(
                        clp.ch,
                        r#"Cannot read field "FWD_CXT_REF_BASES" because "baitBiasFwd" is null"#,
                    )
                })?;
                rows.push(Cpcg {
                    library: lib.clone(),
                    context: ctx.clone(),
                    sites: 0,
                    alleles: [con, pro, alt_con, alt_pro],
                    bias: counts,
                });
            }
        }
        write_cpcg(clp, &caps, &out, sample, rows)?;
        Ok(0)
    }
}
