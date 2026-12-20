//! Port of `picard/vcf/MendelianViolations/FindMendelianViolations.java` (owner: T28).

use super::{
    mendelian_violation_detector::Detector,
    mendelian_violation_metrics::{BEAN, COLUMNS, Counts},
};
use crate::helpers::{
    hts_metrics2::Report,
    hts_records::field,
    hts_vcf::{file, read_error},
    hts_vcf2::Progress,
    hts_wgs::caps,
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    pedigree::ped_file::{self, Trio},
    vcf::processor::variant_iterator_producer as segments,
};
use ruhtsjdk::htsjdk::variant::vcf::VCFReader;
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    functions::{self, History, Key, Source},
    runtime::{self, Level},
};

const CLASS: &str = "picard.vcf.MendelianViolations.FindMendelianViolations";

#[derive(Default)]
pub struct FindMendelianViolations;

fn strings<T: Transport>(clp: &mut Clp<'_, T>, name: &str) -> Result<Vec<String>, Fault> {
    let Value::List(items) = field(clp, CLASS, name)? else {
        return Err(Fault::Internal(format!("missing {name}")));
    };
    items
        .into_iter()
        .map(|v| match v {
            Value::Str(s) => Ok(s.to_string_lossy()),
            _ => Err(Fault::Internal(format!("non-string {name}"))),
        })
        .collect()
}

fn key(s: &str) -> Key {
    Key::Value(Value::Str(JavaString::of(s)))
}

fn retain_present<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    trios: Vec<Trio>,
    samples: &[String],
) -> Result<Vec<(Trio, Counts)>, Fault> {
    let mut kept = Vec::new();
    let mut history = History::new();
    let ids: Vec<_> = samples.iter().map(|s| history.key(key(s))).collect();
    let all = history.copy(Source::List(&ids));
    let mut names = samples.to_owned();
    for trio in trios {
        let group = [&trio.mother, &trio.father, &trio.child];
        if group.iter().all(|s| samples.contains(s)) {
            kept.push((trio, Counts::default()));
        } else {
            // CollectionUtil.makeSet followed by removeAll. Ask the JVM for
            // the order even when several samples or repeated IDs are absent.
            let set = history.set(None);
            for member in group {
                let k = history.key(key(member));
                names.push(member.clone());
                history.put(set, k);
            }
            history.remove_all(set, Source::Container(all));
            history.ask(set);
        }
    }
    if names.len() != samples.len() {
        for order in &functions::orders(ch, caps, &[history])?[0] {
            let missing = order
                .iter()
                .map(|&i| names[i as usize].as_str())
                .collect::<Vec<_>>()
                .join(", ");
            let message =
                format!("Removing trio due to the following missing samples in VCF: [{missing}]");
            runtime::log(
                ch,
                CLASS,
                Level::Warning,
                None,
                &[Value::Str(JavaString::of(&message))],
            )?;
        }
    }
    Ok(kept)
}

fn report<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    families: &[(Trio, Counts)],
) -> Result<Report, Fault> {
    // Result.mergeMetrics groups by the four names. With one worker and
    // PedFile's unique individual IDs each group has a single metric.
    let mut history = History::new();
    let ids: Vec<_> = families
        .iter()
        .map(|(t, _)| {
            history.key(key(&format!(
                "{}|{}|{}|{}",
                t.family, t.father, t.mother, t.child
            )))
        })
        .collect();
    let map = history.grouping_by(&ids);
    history.ask(map);
    let mut report = Report::default();
    for &i in &functions::orders(ch, caps, &[history])?[0][0] {
        let (trio, counts) = &families[i as usize];
        report.rows.push(counts.row(trio));
    }
    Ok(report)
}

impl<T: Transport> Program<T> for FindMendelianViolations {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        // The launcher checks both inputs. Sex chromosome option lists
        // are disjoint by the rule, so custom validation always succeeds.
        let mut progress = Progress::new(clp.ch, CLASS, 10_000, "variants analyzed")?;
        let input = file(clp, CLASS, "INPUT")?;
        let ped = file(clp, CLASS, "TRIOS")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        runtime::log(
            clp.ch,
            CLASS,
            Level::Info,
            None,
            &[Value::Str(JavaString::of("Loading and filtering trios."))],
        )?;
        clp.ch.flush()?;
        let dict = segments::dictionary(clp.ch, &input)?;
        let caps = caps(clp.ch)?;
        let tab = field(clp, CLASS, "TAB_MODE")? == Value::Bool(true);
        let trios = ped_file::read(clp.ch, &caps, &ped, tab)?;
        let mut reader = segments::open(clp.ch, &input)?;
        let samples = reader.getFileHeader().getGenotypeSamples().to_owned();
        reader.close().map_err(|e| read_error(clp.ch, &input, e))?;
        let families = retain_present(clp.ch, &caps, trios, &samples)?;
        let mut par = Vec::new();
        // Only the defaults and complete, validated literal regions are routed.
        for s in strings(clp, "PSEUDO_AUTOSOMAL_REGIONS")? {
            let parts = s
                .split_once(':')
                .and_then(|(chrom, range)| {
                    let (a, b) = range.split_once('-')?;
                    Some((chrom.to_owned(), a.parse().ok()?, b.parse().ok()?))
                })
                .ok_or_else(|| Fault::Internal(format!("invalid admitted region {s}")))?;
            par.push(parts);
        }
        let (Value::Int(min_gq), Value::Int(min_dp), Value::Double(het)) = (
            field(clp, CLASS, "MIN_GQ")?,
            field(clp, CLASS, "MIN_DP")?,
            field(clp, CLASS, "MIN_HET_FRACTION")?,
        ) else {
            return Err(Fault::Internal("missing trio thresholds".into()));
        };
        let mut detector = Detector {
            skip: strings(clp, "SKIP_CHROMS")?,
            male: strings(clp, "MALE_CHROMS")?,
            female: strings(clp, "FEMALE_CHROMS")?,
            par,
            min_gq,
            min_dp,
            min_het: f64::from_bits(het),
            families,
        };
        segments::visit(clp.ch, &input, &dict, |ch, vc| {
            progress.advance(ch, 1, vc.getContig(), vc.getStart())?;
            detector.accumulate(ch, vc)
        })?;
        report(clp.ch, &caps, &detector.families)?.write(clp, &output, BEAN, COLUMNS, "")?;
        Ok(0)
    }
}
