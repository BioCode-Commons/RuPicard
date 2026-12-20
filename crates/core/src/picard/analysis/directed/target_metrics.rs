//! Port of `picard/analysis/directed/TargetMetrics.java` (owner: T18).

//! Numeric bean and text sinks. Keep the coverage PrintWriters separate
//! from MetricsFile: only the former suppress errors after opening.
use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufWriter, Write};

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

use super::collect_targeted_metrics::Panel;
use crate::picard::analysis::theoretical_sensitivity::LOG_ODDS;
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::{throwable, throwable_from};

pub(super) const THRESHOLDS: [i32; 17] = [
    1, 2, 10, 20, 30, 40, 50, 100, 250, 500, 1000, 2500, 5000, 10000, 25000, 50000, 100000,
];
const COMMON: &str = concat!(
    "TARGET_TERRITORY\tGENOME_SIZE\tTOTAL_READS\tPF_READS\tPF_BASES\tPF_UNIQUE_READS\t",
    "PF_UQ_READS_ALIGNED\tPF_BASES_ALIGNED\tPF_UQ_BASES_ALIGNED\tON_TARGET_BASES\t",
    "PCT_PF_READS\tPCT_PF_UQ_READS\tPCT_PF_UQ_READS_ALIGNED\tMEAN_TARGET_COVERAGE\t",
    "MEDIAN_TARGET_COVERAGE\tMAX_TARGET_COVERAGE\tMIN_TARGET_COVERAGE\tZERO_CVG_TARGETS_PCT\t",
    "PCT_EXC_DUPE\tPCT_EXC_ADAPTER\tPCT_EXC_MAPQ\tPCT_EXC_BASEQ\tPCT_EXC_OVERLAP\t",
    "PCT_EXC_OFF_TARGET\tFOLD_80_BASE_PENALTY"
);

#[derive(Default)]
pub(super) struct Metrics {
    pub name: JavaString,
    pub probe_size: i64,
    pub target_size: i64,
    pub genome: i64,
    pub reads: i64,
    pub pf: i64,
    pub bases: i64,
    pub unique: i64,
    pub unique_mapped: i64,
    pub aligned: i64,
    pub unique_aligned: i64,
    pub pairs: i64,
    pub unique_pairs: i64,
    pub on: i64,
    pub near: i64,
    pub off: i64,
    pub on_target: i64,
    pub paired_bases: i64,
    pub duplicates: i64,
    pub adapters: i64,
    pub low_mapq: i64,
    pub overlap: f64,
    pub low_baseq: f64,
    pub off_target: f64,
    pub high: Vec<i64>,
    pub depths: Vec<i64>,
    pub qualities: Vec<i64>,
    pub uncapped: Vec<i64>,
    pub mean: f64,
    pub median: f64,
    pub max: i32,
    pub min: i32,
    pub zero: f64,
    pub fold80: f64,
    pub fractions: [f64; THRESHOLDS.len()],
    pub at_dropout: f64,
    pub gc_dropout: f64,
    pub het: f64,
    pub het_q: i32,
}

impl Metrics {
    pub fn denominator(&self) -> f64 {
        (self.on + self.near + self.off) as f64
    }

    pub fn write<P: Panel, T: Transport>(
        &self,
        clp: &mut Clp<'_, T>,
        output: &JavaString,
        mut row: Vec<Value>,
    ) -> Result<(), Fault> {
        let mut columns = format!("{}\t{COMMON}", P::COLUMNS);
        for depth in THRESHOLDS {
            columns.push_str(&format!("\tPCT_TARGET_BASES_{depth}X"));
        }
        columns.push_str(
            "\tAT_DROPOUT\tGC_DROPOUT\tHET_SNP_SENSITIVITY\tHET_SNP_Q\tSAMPLE\tLIBRARY\tREAD_GROUP",
        );
        let mut t = Table::metrics(clp, output, P::BEAN, &columns)?;
        let aligned = self.aligned as f64;
        row.extend(
            [
                self.target_size,
                self.genome,
                self.reads,
                self.pf,
                self.bases,
                self.unique,
                self.unique_mapped,
                self.aligned,
                self.unique_aligned,
                self.on_target,
            ]
            .map(Value::Long),
        );
        row.extend(
            [
                self.pf as f64 / self.reads as f64,
                self.unique as f64 / self.reads as f64,
                self.unique_mapped as f64 / self.unique as f64,
                self.mean,
                self.median,
            ]
            .map(Value::double),
        );
        row.extend([Value::Int(self.max), Value::Int(self.min)]);
        row.extend(
            [
                self.zero,
                self.duplicates as f64 / aligned,
                self.adapters as f64 / aligned,
                self.low_mapq as f64 / aligned,
                self.low_baseq / aligned,
                self.overlap / aligned,
                self.off_target / aligned,
                self.fold80,
            ]
            .map(Value::double),
        );
        row.extend(self.fractions.map(Value::double));
        row.extend([
            Value::double(self.at_dropout),
            Value::double(self.gc_dropout),
            Value::double(self.het),
            Value::Int(self.het_q),
            Value::Null,
            Value::Null,
            Value::Null,
        ]);
        if row.len() != columns.split('\t').count() {
            return Err(Fault::Internal("target bean width".into()));
        }
        t.row(row)?;
        t.line("\n## HISTOGRAM\tjava.lang.Integer\ncoverage_or_base_quality\thigh_quality_coverage_count\tunfiltered_baseq_count")?;
        for bin in 0..self.high.len().max(self.uncapped.len()) {
            t.row([
                Value::Int(bin as i32),
                Value::Long(*self.high.get(bin).unwrap_or(&0)),
                Value::Long(*self.uncapped.get(bin).unwrap_or(&0)),
            ])?;
        }
        t.line("")?;
        t.finish()
    }

    pub fn write_sensitivity<T: Transport>(
        clp: &mut Clp<'_, T>,
        path: &JavaString,
        samples: usize,
        fractions: &[f64],
        results: Vec<(f64, i32)>,
    ) -> Result<(), Fault> {
        let mut t = Table::metrics(
            clp,
            path,
            "picard.analysis.TheoreticalSensitivityMetrics",
            "ALLELE_FRACTION\tTHEORETICAL_SENSITIVITY\tTHEORETICAL_SENSITIVITY_Q\tLOG_ODDS_THRESHOLD\tSAMPLE_SIZE",
        )?;
        for (&f, (s, q)) in fractions.iter().zip(results) {
            t.row([
                Value::double(f),
                Value::double(s),
                Value::Int(q),
                Value::double(LOG_ODDS),
                Value::Int(samples as i32),
            ])?;
        }
        t.line("\n")?;
        t.finish()
    }
}

#[derive(Clone, Copy, PartialEq)]
pub(super) enum Output {
    Metrics,
    Target,
    Base,
}

fn failed_open<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    kind: Output,
) -> Result<File, Fault> {
    // Same underlying opens as MetricsFile/FileWriter, PrintWriter(File)
    // and IOUtil's uncompressed Files.newOutputStream respectively.
    let how = if kind == Output::Base {
        bytes::Write::BufferedWriter
    } else {
        bytes::Write::FileWriter
    };
    match bytes::write_text(ch, how, path, &[]) {
        Err(Fault::Thrown(ioe))
            if runtime::token_instanceof(ch, ioe.id, "java.io.IOException")? =>
        {
            let msg = match kind {
                Output::Metrics => format!(
                    "Could not write metrics to file: {}",
                    runtime::file_absolute_path(ch, path)?
                ),
                Output::Target => {
                    return Err(throwable_from(
                        ch,
                        "htsjdk.samtools.util.RuntimeIOException",
                        &ioe,
                    ));
                }
                Output::Base => {
                    let uri = runtime::hts_path_uri_string(ch, path)?
                        .ok_or_else(|| Fault::Internal("missing file URI".into()))?;
                    format!("Error opening file for writing: {uri}")
                }
            };
            Err(throwable(
                ch,
                "htsjdk.samtools.SAMException",
                Some(&JavaString::of(&msg)),
                Some(&ioe),
            ))
        }
        Err(f) => Err(f),
        Ok(()) => Err(Fault::Internal(
            "file became writable after failed open".into(),
        )),
    }
}

pub(super) struct Table<'a, T: Transport> {
    ch: &'a mut Channel<T>,
    out: BufWriter<File>,
    kind: Output,
    decimals: BTreeMap<u64, JavaString>,
    pattern: String,
    args: Vec<Value>,
    text_units: usize,
}

impl<'a, T: Transport> Table<'a, T> {
    pub fn open(ch: &'a mut Channel<T>, path: &JavaString, kind: Output) -> Result<Self, Fault> {
        let file = match File::create(path.to_string_lossy()) {
            Ok(file) => file,
            Err(_) => failed_open(ch, path, kind)?,
        };
        Ok(Self {
            ch,
            out: BufWriter::new(file),
            kind,
            decimals: BTreeMap::new(),
            pattern: String::new(),
            args: Vec::new(),
            text_units: 0,
        })
    }

    fn metrics(
        clp: &'a mut Clp<'_, T>,
        path: &JavaString,
        class: &str,
        columns: &str,
    ) -> Result<Self, Fault> {
        let headers = clp.default_headers().to_vec();
        let mut out = Self::open(clp.ch, path, Output::Metrics)?;
        for header in headers {
            out.line(&format!(
                "## htsjdk.samtools.metrics.StringHeader\n# {header}"
            ))?;
        }
        out.line(&format!("\n## METRICS CLASS\t{class}\n{columns}"))?;
        Ok(out)
    }

    fn check(&self, result: std::io::Result<()>) -> Result<(), Fault> {
        if self.kind == Output::Metrics {
            result.map_err(|e| Fault::Internal(format!("writing open metrics file: {e}")))?;
        }
        Ok(())
    }

    pub fn line(&mut self, text: &str) -> Result<(), Fault> {
        self.flush_rows()?;
        let result = writeln!(self.out, "{text}");
        self.check(result)
    }

    pub fn warning(&mut self, class: &str, msg: &str) -> Result<(), Fault> {
        runtime::log(
            self.ch,
            class,
            runtime::Level::Warning,
            None,
            &[Value::str(msg)],
        )
    }

    // Match FormatUtil's non-finite symbols and six-place HALF_DOWN
    // ties as in SinglePassSamProgram. Keep the cache bounded for panels.
    fn decimal(&mut self, bits: u64) -> Result<JavaString, Fault> {
        if let Some(text) = self.decimals.get(&bits) {
            return Ok(text.clone());
        }
        let x = f64::from_bits(bits);
        if !x.is_finite() {
            return Ok(JavaString::of(if x == f64::NEG_INFINITY {
                "-?"
            } else {
                "?"
            }));
        }
        let number = if (x * 128.) % 2. == 1. {
            x.next_down()
        } else {
            x
        };
        let text = runtime::decimal_format(self.ch, "0.######", number)?;
        if self.decimals.len() < 4096 {
            self.decimals.insert(bits, text.clone());
        }
        Ok(text)
    }

    pub fn row(&mut self, values: impl IntoIterator<Item = Value>) -> Result<(), Fault> {
        for (i, v) in values.into_iter().enumerate() {
            if i != 0 {
                self.pattern.push('\t');
            }
            let arg = match v {
                Value::Double(bits) => Value::Str(self.decimal(bits)?),
                Value::Null => continue,
                arg => arg,
            };
            if let Value::Str(s) = &arg {
                self.text_units += s.0.len();
                self.pattern.push_str("%s");
            } else {
                self.pattern.push_str("%d");
            }
            self.args.push(arg);
        }
        self.pattern.push('\n');
        if self.args.len() >= 512 || self.text_units >= 65536 {
            self.flush_rows()?;
        }
        Ok(())
    }

    fn flush_rows(&mut self) -> Result<(), Fault> {
        if !self.pattern.is_empty() {
            let text = runtime::format(self.ch, &self.pattern, &self.args)?;
            let result = self.out.write_all(text.to_string_lossy().as_bytes());
            self.check(result)?;
            self.args.clear();
            self.pattern.clear();
            self.text_units = 0;
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<(), Fault> {
        self.flush_rows()?;
        let result = self.out.flush();
        self.check(result)
    }
}
