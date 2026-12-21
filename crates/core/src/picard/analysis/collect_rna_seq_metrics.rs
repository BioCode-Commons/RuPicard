//! Port of `picard/analysis/CollectRnaSeqMetrics.java` (owner: T29).
use self::pending_rna::COLUMNS;
use super::{
    directed::rna_seq_metrics_collector::{Settings, Unit},
    single_pass_sam_program::validate_chart,
};
use crate::helpers::{
    hts_metrics2::{Groups, Pass, Plot, open_metrics, run, write_metrics},
    hts_metrics3::integer,
    hts_records::{exception, field, file},
    hts_wgs::caps,
};
use crate::picard::{
    annotation::gene_annotation_reader::load_ref_flat,
    cmdline::command_line_program::{Clp, Program},
    picard_exception::{picard_exception, picard_exception_from},
    util::r_executor::{self, Process},
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord,
    util::{IntervalList, OverlapDetector, SequenceUtil},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};
use std::collections::BTreeSet;

const CLASS: &str = "picard.analysis.CollectRnaSeqMetrics";
const MULTIPLE: &str = "picard.analysis.CollectMultipleMetrics";
#[derive(Default)]
pub struct CollectRnaSeqMetrics;

fn percentage<T: Transport>(clp: &mut Clp<'_, T>) -> Result<f64, Fault> {
    let Value::Double(n) = field(clp, CLASS, "RRNA_FRAGMENT_PERCENTAGE")? else {
        return Err(Fault::Internal("missing RRNA_FRAGMENT_PERCENTAGE".into()));
    };
    Ok(f64::from_bits(n))
}
impl<T: Transport> Program<T> for CollectRnaSeqMetrics {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        if Plot::path(clp, CLASS, "RIBOSOMAL_INTERVALS")?.is_none() && percentage(clp)? == 0. {
            return Err(picard_exception(
                clp.ch,
                &JavaString::of(
                    "Must use a RIBOSOMAL_INTERVALS file if RRNA_FRAGMENT_PERCENTAGE = 0.0",
                ),
            ));
        }
        validate_chart(clp, CLASS)
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Collector, _>(clp)
    }
}

pub(crate) struct Collector {
    settings: Settings,
    groups: Groups<Unit>,
    input: JavaString,
    chart: Option<JavaString>,
    subtitle: JavaString,
}
impl Collector {
    pub(crate) fn setup_multiple<T: Transport>(
        clp: &mut Clp<'_, T>,
        header: &SAMFileHeader,
        input: &JavaString,
        chart: Option<JavaString>,
    ) -> Result<Self, Fault> {
        Self::init(clp, header, input, chart, MULTIPLE)
    }
    fn init<T: Transport>(
        clp: &mut Clp<'_, T>,
        header: &SAMFileHeader,
        input: &JavaString,
        chart: Option<JavaString>,
        class: &str,
    ) -> Result<Self, Fault> {
        let multiple = class == MULTIPLE;
        let caps = caps(clp.ch)?;
        let flat = JavaString::of(&file(clp, class, "REF_FLAT")?);
        let dict = header.getSequenceDictionary();
        let annotation = load_ref_flat(clp.ch, &caps, &flat, dict)?;
        runtime::log(
            clp.ch,
            CLASS,
            Level::Info,
            None,
            &[Value::str(&format!(
                "Loaded {} genes.",
                annotation.gene_count
            ))],
        )?;
        let intervals = Plot::path(
            clp,
            class,
            if multiple {
                "INTERVALS"
            } else {
                "RIBOSOMAL_INTERVALS"
            },
        )?;
        let ribosomal = if let Some(path) = intervals {
            let list = IntervalList::fromFile(path.to_string_lossy())
                .map_err(|e| crate::helpers::hts_intervals::input_error(clp.ch, e))?;
            if list.size() == 0 {
                let abs = runtime::file_absolute_path(clp.ch, &path)?;
                runtime::log(
                    clp.ch,
                    CLASS,
                    Level::Warning,
                    None,
                    &[Value::str(&format!(
                        "The RIBOSOMAL_INTERVALS file, {abs} does not contain intervals"
                    ))],
                )?;
            }
            if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(
                dict,
                list.getHeader().getSequenceDictionary(),
            ) {
                let cause = exception(clp.ch, e.className(), Some(e.getMessage()));
                let Fault::Thrown(token) = cause else {
                    return Err(cause);
                };
                let message = format!(
                    "Sequence dictionaries differ in {} and {}",
                    runtime::file_absolute_path(clp.ch, input)?,
                    runtime::file_absolute_path(clp.ch, &path)?
                );
                return Err(picard_exception_from(
                    clp.ch,
                    &JavaString::of(&message),
                    &token,
                ));
            }
            let unique = list.uniqued().map_err(Fault::Internal)?;
            Some(OverlapDetector::create(unique.getIntervals()).map_err(Fault::Internal)?)
        } else {
            None
        };
        let Value::List(names) = field(clp, class, "IGNORE_SEQUENCE")? else {
            return Err(Fault::Internal("missing IGNORE_SEQUENCE".into()));
        };
        let mut ignored = BTreeSet::new();
        for name in names {
            let Value::Str(name) = name else {
                return Err(Fault::Internal("invalid sequence".into()));
            };
            let index = dict.getSequenceIndex(name.to_string_lossy().as_str());
            if index < 0 {
                return Err(picard_exception(
                    clp.ch,
                    &JavaString::of(&format!(
                        "Unrecognized sequence {name} passed as argument to IGNORE_SEQUENCE"
                    )),
                ));
            }
            ignored.insert(index);
        }
        let (minimum, end_bias, fraction, first_agrees) = if multiple {
            (500, 100, 0.8, Some(false))
        } else {
            let Value::Enum { name, .. } = field(clp, CLASS, "STRAND_SPECIFICITY")? else {
                return Err(Fault::Internal("missing strand".into()));
            };
            let first =
                (!name.eq_str("NONE")).then(|| name.eq_str("FIRST_READ_TRANSCRIPTION_STRAND"));
            (
                integer(clp, CLASS, "MINIMUM_LENGTH")?.max(0) as usize,
                integer(clp, CLASS, "END_BIAS_BASES")? as usize,
                percentage(clp)?,
                first,
            )
        };
        let settings = Settings {
            caps,
            annotation,
            ribosomal,
            ignored,
            minimum,
            end_bias,
            fraction,
            first_agrees,
        };
        let groups = Groups::new(clp, class, header)?;
        let subtitle = JavaString::of(match header.getReadGroups() {
            [g] => g.getLibrary().unwrap_or_default(),
            _ => "",
        });
        Ok(Self {
            settings,
            groups,
            input: input.clone(),
            chart,
            subtitle,
        })
    }
}

impl Pass for Collector {
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        header: &SAMFileHeader,
        input: &JavaString,
        _: &JavaString,
    ) -> Result<Self, Fault> {
        let chart = Plot::path(clp, CLASS, "CHART_OUTPUT")?;
        if let Some(path) = &chart {
            bytes::assert_file_is_writable(clp.ch, path)?;
        }
        Self::init(clp, header, input, chart, CLASS)
    }
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        r: &SAMRecord,
        _: Option<&[u8]>,
    ) -> Result<(), Fault> {
        self.settings.accept(ch, &mut self.groups, r)
    }
    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, output: &JavaString) -> Result<(), Fault> {
        let mut rows = vec![];
        let mut histograms = vec![];
        for (labels, unit) in self.groups.units() {
            let (medians, hist) = unit.compute(clp.ch, &self.settings)?;
            let mut row = unit.counts.row(self.settings.ribosomal.is_some(), medians);
            row.extend(
                labels
                    .iter()
                    .map(|label| label.as_deref().map_or(Value::Null, Value::str)),
            );
            rows.push(row);
            if !hist.is_empty() {
                let prefix = labels
                    .iter()
                    .rev()
                    .flatten()
                    .next()
                    .map_or("All_Reads", String::as_str);
                histograms.push((prefix, hist));
            }
        }
        let file = open_metrics(clp.ch, output)?;
        let mut text = String::new();
        for header in clp.default_headers() {
            text.push_str(&format!(
                "## htsjdk.samtools.metrics.StringHeader\n# {header}\n"
            ));
        }
        text.push_str(&format!(
            "\n## METRICS CLASS\tpicard.analysis.RnaSeqMetrics\n{COLUMNS}\n"
        ));
        for row in rows {
            append(clp.ch, &mut text, &row, row.len())?;
        }
        text.push('\n');
        if !histograms.is_empty() {
            text.push_str("## HISTOGRAM\tjava.lang.Integer\nnormalized_position");
            for (prefix, _) in &histograms {
                text.push_str(&format!("\t{prefix}.normalized_coverage"));
            }
            text.push('\n');
            let mut bins = vec![];
            for i in 0..=100 {
                bins.push(Value::Int(i as i32));
                bins.extend(histograms.iter().map(|(_, hist)| Value::double(hist[i])));
            }
            append(clp.ch, &mut text, &bins, 1 + histograms.len())?;
        }
        text.push('\n');
        write_metrics(file, &text)?;
        if let Some(chart) = self.chart
            && !histograms.is_empty()
        {
            let args = [
                runtime::file_absolute_path(clp.ch, output)?,
                JavaString::of(
                    &runtime::file_absolute_path(clp.ch, &chart)?
                        .to_string_lossy()
                        .replace('%', "%%"),
                ),
                bytes::file_name(clp.ch, &self.input)?,
                self.subtitle,
            ];
            if r_executor::execute_from_classpath(
                clp.ch,
                &mut Process,
                "picard/analysis/rnaSeqCoverage.R",
                &args,
            )? != 0
            {
                return Err(picard_exception(
                    clp.ch,
                    &JavaString::of("Problem invoking R to generate plot."),
                ));
            }
        }
        Ok(())
    }
}

fn append<T: Transport>(
    ch: &mut Channel<T>,
    text: &mut String,
    values: &[Value],
    width: usize,
) -> Result<(), Fault> {
    for (i, v) in runtime::metric_values(ch, values)?.iter().enumerate() {
        text.push_str(&v.to_string_lossy());
        text.push(if (i + 1) % width == 0 { '\n' } else { '\t' });
    }
    Ok(())
}

// Keep the existing command writer local to the pending collector migration.
pub(super) mod pending_rna {
    use rupicard_boundary::value::Value;

    pub(super) const COLUMNS: &str = concat!(
        "PF_BASES\tPF_ALIGNED_BASES\tRIBOSOMAL_BASES\tCODING_BASES\tUTR_BASES\tINTRONIC_BASES\tINTERGENIC_BASES\tIGNORED_READS\t",
        "CORRECT_STRAND_READS\tINCORRECT_STRAND_READS\tNUM_R1_TRANSCRIPT_STRAND_READS\tNUM_R2_TRANSCRIPT_STRAND_READS\tNUM_UNEXPLAINED_READS\t",
        "PCT_R1_TRANSCRIPT_STRAND_READS\tPCT_R2_TRANSCRIPT_STRAND_READS\tPCT_RIBOSOMAL_BASES\tPCT_CODING_BASES\tPCT_UTR_BASES\tPCT_INTRONIC_BASES\tPCT_INTERGENIC_BASES\t",
        "PCT_MRNA_BASES\tPCT_USABLE_BASES\tPCT_CORRECT_STRAND_READS\tMEDIAN_CV_COVERAGE\tMEDIAN_5PRIME_BIAS\tMEDIAN_3PRIME_BIAS\tMEDIAN_5PRIME_TO_3PRIME_BIAS\tSAMPLE\tLIBRARY\tREAD_GROUP"
    );

    #[derive(Default)]
    pub(crate) struct Counts {
        pub pf: i64,
        pub aligned: i64,
        pub ribosomal: i64,
        pub coding: i64,
        pub utr: i64,
        pub intronic: i64,
        pub intergenic: i64,
        pub ignored: i64,
        pub correct: i64,
        pub incorrect: i64,
        pub r1: i64,
        pub r2: i64,
        pub unexplained: i64,
    }
    impl Counts {
        pub fn row(&self, ribo: bool, medians: [f64; 4]) -> Vec<Value> {
            let fraction = |n: i64, d: i64| if d > 0 { n as f64 / d as f64 } else { 0. };
            let pct = |n| fraction(n, self.aligned);
            let examined = self.r1 + self.r2;
            let mut values = vec![
                Value::Long(self.pf),
                Value::Long(self.aligned),
                if ribo {
                    Value::Long(self.ribosomal)
                } else {
                    Value::Null
                },
            ];
            values.extend(
                [
                    self.coding,
                    self.utr,
                    self.intronic,
                    self.intergenic,
                    self.ignored,
                    self.correct,
                    self.incorrect,
                    self.r1,
                    self.r2,
                    self.unexplained,
                ]
                .map(Value::Long),
            );
            values.push(Value::double(fraction(self.r1, examined)));
            values.push(Value::double(fraction(self.r2, examined)));
            values.push(if ribo && self.aligned > 0 {
                Value::double(pct(self.ribosomal))
            } else {
                Value::Null
            });
            values.extend(
                [
                    pct(self.coding),
                    pct(self.utr),
                    pct(self.intronic),
                    pct(self.intergenic),
                    pct(self.coding) + pct(self.utr),
                    fraction(self.coding + self.utr, self.pf),
                    fraction(self.correct, self.correct + self.incorrect),
                ]
                .map(Value::double),
            );
            values.extend(medians.map(Value::double));
            values
        }
    }
}
