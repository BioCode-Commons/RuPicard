//! Port of `picard/vcf/GenotypeConcordance.java` (owner: T26).

use super::{
    genotype_concordance_counts::{CONTINGENCY, Counts, DETAIL, HEAD, Reports, SUMMARY},
    genotype_concordance_states::Thresholds,
};
use crate::{
    helpers::{
        hts_records::{exception, field},
        hts_vcf::{file, read_error, unmapped},
        hts_vcf2::header_error,
        hts_vcf3::Progress,
        hts_wgs::caps,
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        nio::picard_hts_path::PicardHtsPath,
        picard_exception::{picard_exception, picard_exception_from},
    },
};
use ruhtsjdk::htsjdk::{
    samtools::util::SequenceUtil,
    variant::{
        variantcontext::{VariantContext, VariantContextComparator, VariantType},
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    functions::{self, History, Key},
    runtime::{self, Level},
};
const CLASS: &str = "picard.vcf.GenotypeConcordance";
#[derive(Default)]
pub struct GenotypeConcordance;

struct Side {
    raw: JavaString,
    path: JavaString,
    reader: VCFFileReader,
}
impl Side {
    fn open<T: Transport>(clp: &mut Clp<'_, T>, name: &str) -> Result<Self, Fault> {
        let Value::HtsPath { raw, .. } = field(clp, CLASS, name)? else {
            return Err(Fault::Internal("missing VCF".into()));
        };
        let path = PicardHtsPath::new(raw.clone()).to_file(clp.ch)?;
        let reader = VCFFileReader::withRequirement(path.to_string_lossy(), false)
            .map_err(|e| read_error(clp.ch, &path, e))?;
        Ok(Self { raw, path, reader })
    }
    fn sample<T: Transport>(&self, clp: &mut Clp<'_, T>, name: &str) -> Result<String, Fault> {
        if let Value::Str(s) = field(clp, CLASS, &format!("{name}_SAMPLE"))? {
            return Ok(s.to_string_lossy());
        }
        match self.reader.getFileHeader().getGenotypeSamples() {
            [s] => Ok(s.clone()),
            [] => Err(exception(
                clp.ch,
                "java.lang.IndexOutOfBoundsException",
                Some("Index 0 out of bounds for length 0".into()),
            )),
            _ => Err(picard_exception(
                clp.ch,
                &JavaString::of(&format!(
                    "{name}_SAMPLE is required when the {name}_VCF has more than one sample"
                )),
            )),
        }
    }
}

// A single-sample VCF whose alternate alleles are all called already
// contains the requested subset. Resolve the same lazy sample after the
// iterator's lookahead, even if the site will be excluded by a threshold.
fn subset(vc: VariantContext, sample: &str) -> Result<VariantContext, Fault> {
    if vc.getNSamples() == 1
        && let Some(gt) = vc.getGenotype(sample).map_err(unmapped)?
        && vc
            .getAlternateAlleles()
            .iter()
            .all(|a| gt.getAlleles().contains(a))
    {
        return Ok(vc);
    }
    vc.subContextFromSample(sample).map_err(unmapped)
}

fn info<T: Transport>(ch: &mut Channel<T>, msg: &str) -> Result<(), Fault> {
    runtime::log(
        ch,
        CLASS,
        Level::Info,
        None,
        &[Value::Str(JavaString::of(msg))],
    )?;
    ch.flush()
}

impl<T: Transport> Program<T> for GenotypeConcordance {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let mut progress = Progress::new(clp.ch, CLASS, 10_000, "checked", "variants")?;
        let prefix = file(clp, CLASS, "OUTPUT")?;
        let path =
            |name: &str| JavaString::of(&format!("{prefix}.genotype_concordance_{name}_metrics"));
        let outputs = [path("summary"), path("detail"), path("contingency")];
        for p in &outputs {
            bytes::assert_file_is_writable(clp.ch, p)?;
        }
        let (Value::Int(gq), Value::Int(dp), Value::Bool(ignore), Value::Bool(all)) = (
            field(clp, CLASS, "MIN_GQ")?,
            field(clp, CLASS, "MIN_DP")?,
            field(clp, CLASS, "IGNORE_FILTER_STATUS")?,
            field(clp, CLASS, "OUTPUT_ALL_ROWS")?,
        ) else {
            return Err(Fault::Internal("invalid thresholds".into()));
        };
        let thresholds = Thresholds { gq, dp, ignore };
        let mut truth = Side::open(clp, "TRUTH_VCF")?;
        let mut call = Side::open(clp, "CALL_VCF")?;
        let ts = truth.sample(clp, "TRUTH")?;
        let cs = call.sample(clp, "CALL")?;
        for (file, sample) in [(&truth, &ts), (&call, &cs)] {
            if !file
                .reader
                .getFileHeader()
                .getGenotypeSamples()
                .contains(sample)
            {
                return Err(picard_exception(
                    clp.ch,
                    &JavaString::of(&format!(
                        "File {} does not contain genotypes for sample {sample}",
                        file.raw
                    )),
                ));
            }
        }
        let td = truth
            .reader
            .getFileHeader()
            .getSequenceDictionary()
            .map_err(unmapped)?;
        let cd = call
            .reader
            .getFileHeader()
            .getSequenceDictionary()
            .map_err(unmapped)?;
        if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(td.as_ref(), cd.as_ref()) {
            let cause = exception(clp.ch, e.className(), Some(e.getMessage()));
            let Fault::Thrown(t) = cause else {
                return Err(cause);
            };
            let msg = format!(
                "Sequence dictionary for ({}) does not match sequence dictionary for ({})",
                truth.raw, call.raw
            );
            return Err(picard_exception_from(clp.ch, &JavaString::of(&msg), &t));
        }
        let ch = &mut *clp.ch;
        let mut left = truth
            .reader
            .iterator()
            .map_err(|e| read_error(ch, &truth.path, e))?;
        let mut right = call
            .reader
            .iterator()
            .map_err(|e| read_error(ch, &call.path, e))?;
        let mut a = left
            .next()
            .transpose()
            .map_err(|e| read_error(ch, &truth.path, e))?;
        let mut b = right
            .next()
            .transpose()
            .map_err(|e| read_error(ch, &call.path, e))?;
        let Some(dict) = td else {
            return Err(exception(ch,"java.lang.NullPointerException",Some(r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.getSequences()" because "dictionary" is null"#.into())));
        };
        let cmp =
            VariantContextComparator::fromDictionary(&dict).map_err(|e| header_error(ch, e))?;
        let (mut snps, mut indels) = (Counts::default(), Counts::default());
        let mut unclassified: Vec<(String, i32)> = Vec::new();
        info(ch, "Starting iteration over variants.")?;
        loop {
            let ordering = match (&a, &b) {
                (None, None) => break,
                (None, _) => 1,
                (_, None) => -1,
                (Some(x), Some(y)) => cmp.compare(x, y).map_err(|e| header_error(ch, e))?,
            };
            let mut take = |slot: &mut Option<VariantContext>,
                            it: &mut dyn Iterator<Item = std::io::Result<VariantContext>>,
                            path: &JavaString,
                            sample: &str|
             -> Result<Option<VariantContext>, Fault> {
                let v = slot.take();
                *slot = it.next().transpose().map_err(|e| read_error(ch, path, e))?;
                v.map(|vc| subset(vc, sample)).transpose()
            };
            let t = if ordering <= 0 {
                take(&mut a, &mut left, &truth.path, &ts)?
            } else {
                None
            };
            let c = if ordering >= 0 {
                take(&mut b, &mut right, &call.path, &cs)?
            } else {
                None
            };
            let (i, j) = thresholds.determine(ch, t.as_ref(), c.as_ref())?;
            use VariantType::{INDEL, MIXED, NO_VARIATION, SNP};
            let ty = |v: &Option<VariantContext>| {
                v.as_ref().map_or(NO_VARIATION, VariantContext::getType)
            };
            let counts = match (ty(&t), ty(&c)) {
                (SNP, SNP | MIXED | NO_VARIATION) | (MIXED | NO_VARIATION, SNP) => Some(&mut snps),
                (INDEL, INDEL | MIXED | NO_VARIATION) | (MIXED | NO_VARIATION, INDEL) => {
                    Some(&mut indels)
                }
                (x, y) => {
                    let name = format!("{x} {y}");
                    if let Some((_, n)) = unclassified.iter_mut().find(|(s, _)| s == &name) {
                        *n = n.wrapping_add(1);
                    } else {
                        unclassified.push((name, 1));
                    }
                    None
                }
            };
            if let Some(m) = counts {
                m.0[i][j] += 1;
            }
            let v = t.or(c).expect("one side consumed");
            progress.record(ch, v.getContig(), v.getStart())?;
        }
        let mut reports = Reports::default();
        snps.report(ch, &mut reports, "SNP", &ts, &cs, all)?;
        indels.report(ch, &mut reports, "INDEL", &ts, &cs, all)?;
        for (output, (report, kind, columns)) in outputs.iter().zip([
            (reports.summary, "Summary", SUMMARY),
            (reports.detail, "Detail", DETAIL),
            (reports.contingency, "Contingency", CONTINGENCY),
        ]) {
            report.write(
                clp,
                output,
                &format!("{CLASS}{kind}Metrics"),
                &format!("{HEAD}\t{columns}"),
                "",
            )?;
        }
        let ch = &mut *clp.ch;
        let mut h = History::new();
        let map = h.map(None);
        for (name, _) in &unclassified {
            let k = h.key(Key::Value(Value::Str(JavaString::of(name))));
            h.put(map, k);
        }
        h.ask(map);
        let cap = caps(ch)?;
        for &k in &functions::orders(ch, &cap, &[h])?[0][0] {
            let (name, n) = &unclassified[k as usize];
            info(
                ch,
                &format!("Uncovered truth/call Variant Context Type Counts: {name} {n}"),
            )?;
        }
        drop(right);
        drop(left);
        call.reader
            .close()
            .map_err(|e| read_error(ch, &call.path, e))?;
        truth
            .reader
            .close()
            .map_err(|e| read_error(ch, &truth.path, e))?;
        Ok(0)
    }
}
