//! Port of `picard/vcf/CollectVariantCallingMetrics.java` (owner: T27).

use super::{
    calling_metric_accumulator::{Accumulator, Counts, Sites},
    processor::variant_iterator_producer as segments,
};
use crate::{
    helpers::{
        hts_metrics2::Report,
        hts_records::{exception, field},
        hts_vcf::{file, read_error, unmapped},
        hts_vcf2::{Progress, dictionary},
        hts_wgs::caps,
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        nio::picard_hts_path::PicardHtsPath,
    },
};
use ruhtsjdk::htsjdk::variant::vcf::{VCFFileReader, VCFReader};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    functions::{self, History, Key},
    runtime::{self, Level},
};

pub(super) const CLASS: &str = "picard.vcf.CollectVariantCallingMetrics";
const SUMMARY: &str = concat!(
    "TOTAL_SNPS\tNUM_IN_DB_SNP\tNOVEL_SNPS\tFILTERED_SNPS\tPCT_DBSNP\tDBSNP_TITV\tNOVEL_TITV",
    "\tTOTAL_INDELS\tNOVEL_INDELS\tFILTERED_INDELS\tPCT_DBSNP_INDELS\tNUM_IN_DB_SNP_INDELS",
    "\tDBSNP_INS_DEL_RATIO\tNOVEL_INS_DEL_RATIO\tTOTAL_MULTIALLELIC_SNPS\tNUM_IN_DB_SNP_MULTIALLELIC",
    "\tTOTAL_COMPLEX_INDELS\tNUM_IN_DB_SNP_COMPLEX_INDELS\tSNP_REFERENCE_BIAS\tNUM_SINGLETONS"
);
const DETAIL: &str =
    "SAMPLE_ALIAS\tHET_HOMVAR_RATIO\tPCT_GQ0_VARIANTS\tTOTAL_GQ0_VARIANTS\tTOTAL_HET_DEPTH";
#[derive(Default)]
pub struct CollectVariantCallingMetrics;

impl Counts {
    fn row<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        sample: Option<&str>,
    ) -> Result<Vec<Value>, Fault> {
        let depth = self.ref_obs.wrapping_add(self.alt_obs);
        let ratio = |a: i64, b: i64| (false, a as f64, b as f64);
        let guarded = |a: i64, b: i64| if b > 0 { ratio(a, b) } else { ratio(0, 1) };
        let numbers = [
            ratio(self.het, self.hom_var),
            ratio(self.gq0, self.het.wrapping_add(self.hom_var)),
            (true, self.db_snps as f64, self.snps as f64),
            guarded(self.transitions[1], self.transversions[1]),
            guarded(self.transitions[0], self.transversions[0]),
            (true, self.db_indels as f64, self.indels as f64),
            guarded(self.insertions[1], self.deletions[1]),
            guarded(self.insertions[0], self.deletions[0]),
            (false, self.multi, 1.),
            (false, self.db_multi, 1.),
            (false, self.complex, 1.),
            (false, self.db_complex, 1.),
            ratio(self.ref_obs, depth),
        ];
        let text = functions::metric_ratios(ch, caps, &numbers)?;
        let dec = |i: usize| Value::Str(text[i].clone());
        use Value::Long;
        let mut row = Vec::new();
        if let Some(name) = sample {
            row.extend([
                Value::Str(JavaString::of(name)),
                dec(0),
                dec(1),
                Long(self.gq0),
                Long(depth),
            ]);
        }
        row.extend([
            Long(self.snps),
            Long(self.db_snps),
            Long(self.snps - self.db_snps),
            Long(self.filtered_snps),
            dec(2),
            dec(3),
            dec(4),
            Long(self.indels),
            Long(self.indels - self.db_indels),
            Long(self.filtered_indels),
            dec(5),
            Long(self.db_indels),
            dec(6),
            dec(7),
            dec(8),
            dec(9),
            dec(10),
            dec(11),
            dec(12),
            Long(self.singletons),
        ]);
        Ok(row)
    }
}

// CallingMetricAccumulator.result visits DefaultingMap.values, then the
// single-worker Result.merge groups that encounter order by sample.
fn order<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    names: &[String],
) -> Result<Vec<i32>, Fault> {
    let mut h = History::new();
    let ids: Vec<_> = names
        .iter()
        .map(|s| h.key(Key::Value(Value::Str(JavaString::of(s)))))
        .collect();
    let map = h.defaulting_map(&ids);
    h.ask(map);
    let first = functions::orders(ch, caps, &[h])?;
    let mut groups = History::new();
    for name in names {
        groups.key(Key::Value(Value::Str(JavaString::of(name))));
    }
    let by_sample = groups.grouping_by(&first[0][0]);
    groups.ask(by_sample);
    Ok(functions::orders(ch, caps, &[groups])?[0][0].clone())
}

impl<T: Transport> Program<T> for CollectVariantCallingMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (Value::HtsPath { raw, .. }, Value::HtsPath { raw: db_raw, .. }, Value::Bool(gvcf)) = (
            field(clp, CLASS, "INPUT")?,
            field(clp, CLASS, "DBSNP")?,
            field(clp, CLASS, "GVCF_INPUT")?,
        ) else {
            return Err(Fault::Internal("invalid VCF arguments".into()));
        };
        let input = PicardHtsPath::new(raw).to_file(clp.ch)?;
        let db = PicardHtsPath::new(db_raw.clone()).to_file(clp.ch)?;
        let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
            .map_err(|e| read_error(clp.ch, &input, e))?;
        let names = reader.getFileHeader().getGenotypeSamples().to_owned();
        reader.close().map_err(|e| read_error(clp.ch, &input, e))?;
        let dict = match dictionary(clp, CLASS)? {
            Some(d) => Some(d),
            None => {
                let mut input_header =
                    VCFFileReader::withRequirement(input.to_string_lossy(), false)
                        .map_err(|e| read_error(clp.ch, &input, e))?;
                let d = input_header
                    .getFileHeader()
                    .getSequenceDictionary()
                    .map_err(unmapped)?;
                input_header
                    .close()
                    .map_err(|e| read_error(clp.ch, &input, e))?;
                d
            }
        };
        runtime::log(
            clp.ch,
            CLASS,
            Level::Info,
            None,
            &[Value::Str(JavaString::of("Loading dbSNP file ..."))],
        )?;
        clp.ch.flush()?;
        let sites = Sites::load(clp.ch, &db, &db_raw, dict.as_ref())?;
        runtime::log(
            clp.ch,
            CLASS,
            Level::Info,
            None,
            &[Value::Str(JavaString::of(
                "Starting iteration of variants.",
            ))],
        )?;
        clp.ch.flush()?;
        let dict = segments::dictionary(clp.ch, &input)?;
        let mut progress = Progress::new(
            clp.ch,
            "picard.vcf.CallingMetricAccumulator",
            10_000,
            "Processed",
        )?;
        if gvcf && names.len() != 1 {
            return Err(exception(
                clp.ch,
                "java.lang.IllegalArgumentException",
                Some(format!(
                    "Expected to have exactly 1 sample in a GVCF, found {}",
                    names.len()
                )),
            ));
        }
        let mut counts = Accumulator::default();
        if !gvcf {
            for name in &names {
                counts.details.entry(name.clone()).or_default();
            }
        }
        segments::visit(clp.ch, &input, &dict, |ch, vc| {
            let subset;
            let vc = if gvcf {
                subset = vc.subContextFromSample(&names[0]).map_err(unmapped)?;
                &subset
            } else {
                vc
            };
            progress.advance(ch, 1, vc.getContig(), vc.getStart())?;
            counts.add(ch, vc, &sites)
        })?;
        let caps = caps(clp.ch)?;
        let mut detail = Report::default();
        for i in order(clp.ch, &caps, &names)? {
            let name = &names[i as usize];
            if let Some(m) = counts.details.get(name) {
                detail.rows.push(m.row(clp.ch, &caps, Some(name))?);
            }
        }
        let mut summary = Report::default();
        summary.rows.push(counts.summary.row(clp.ch, &caps, None)?);
        let output = file(clp, CLASS, "OUTPUT")?;
        let prefix = runtime::file_absolute_path(clp.ch, &output)?;
        detail.write(
            clp,
            &JavaString::of(&format!("{prefix}.variant_calling_detail_metrics")),
            &format!("{CLASS}$VariantCallingDetailMetrics"),
            &format!("{DETAIL}\t{SUMMARY}"),
            "",
        )?;
        summary.write(
            clp,
            &JavaString::of(&format!("{prefix}.variant_calling_summary_metrics")),
            &format!("{CLASS}$VariantCallingSummaryMetrics"),
            SUMMARY,
            "",
        )?;
        Ok(0)
    }
}
