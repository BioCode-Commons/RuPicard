//! Port of `picard/fingerprint/CheckFingerprint.java` (owner: T25).

use super::{
    fingerprint_checker::ReaderMap as HaplotypeMap,
    fingerprint_checker::{self as checker, compare_dicts},
    match_results::{self, Match},
};
use crate::{
    helpers::{
        hts_records::field,
        hts_vcf::{file, unmapped},
        hts_wgs::{Metrics, caps},
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        picard_exception::picard_exception,
    },
};
use ruhtsjdk::htsjdk::variant::utils::SAMSequenceDictionaryExtractor;
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, functions, runtime};

const CLASS: &str = "picard.fingerprint.CheckFingerprint";

#[derive(Default)]
pub struct CheckFingerprint;

fn text(s: &str) -> Value {
    Value::Str(JavaString::of(s))
}

fn string<T: Transport>(clp: &mut Clp<'_, T>, name: &str) -> Result<Option<String>, Fault> {
    match field(clp, CLASS, name)? {
        Value::Str(s) => Ok(Some(s.to_string_lossy())),
        Value::Null => Ok(None),
        v => Err(Fault::Internal(format!("{name} is {v:?}"))),
    }
}

fn exit<T: Transport>(clp: &mut Clp<'_, T>, name: &str) -> Result<i32, Fault> {
    match field(clp, CLASS, name)? {
        Value::Int(i) => Ok(i),
        v => Err(Fault::Internal(format!("{name} is {v:?}"))),
    }
}

fn write<T: Transport>(
    clp: &mut Clp<'_, T>,
    summary: &JavaString,
    detail: &JavaString,
    sample: &str,
    threshold: f64,
    results: &[(Option<String>, Match<'_>)],
) -> Result<(), Fault> {
    let caps = caps(clp.ch)?;
    let scores = results
        .iter()
        .flat_map(|(_, m)| {
            [
                (m.details.len() as i32, m.sample),
                (0, m.random),
                (0, m.lod()),
            ]
        })
        .collect::<Vec<_>>();
    let scores = functions::format_numbers(clp.ch, &caps, &scores)?;
    let mut out = Metrics::open(clp, summary)?;
    if !results.is_empty() {
        out.bean("picard.analysis.FingerprintingSummaryMetrics","READ_GROUP\tSAMPLE\tLL_EXPECTED_SAMPLE\tLL_RANDOM_SAMPLE\tLOD_EXPECTED_SAMPLE\tHAPLOTYPES_WITH_GENOTYPES\tHAPLOTYPES_CONFIDENTLY_CHECKED\tHAPLOTYPES_CONFIDENTLY_MATCHING\tHET_AS_HOM\tHOM_AS_HET\tHOM_AS_OTHER_HOM")?;
    }
    for ((rg, m), [expected, random, lod]) in results.iter().zip(scores.as_chunks::<3>().0) {
        let mut counts = [0i32; 5];
        for d in m.details.iter().filter(|d| d.lod >= threshold) {
            let het = |s: &str| s.as_bytes()[0] != s.as_bytes()[1];
            let category = match (d.expected == d.observed, het(&d.expected), het(&d.observed)) {
                (true, _, _) => 1,
                (false, true, false) => 2,
                (false, false, true) => 3,
                (false, false, false) => 4,
                (false, true, true) => 0,
            };
            counts[0] = counts[0].wrapping_add(1);
            if category != 0 {
                counts[category] = counts[category].wrapping_add(1);
            }
        }
        out.row(
            [
                rg.as_deref().map_or(Value::Null, text),
                text(sample),
                Value::Str(expected.1.clone()),
                Value::Str(random.1.clone()),
                Value::Str(lod.1.clone()),
                Value::Str(expected.0.clone()),
            ]
            .into_iter()
            .chain(counts.map(Value::Int)),
        )?;
    }
    out.finish(false)?;
    let loci = results
        .iter()
        .flat_map(|(_, m)| m.details.iter().map(|d| (d.snp.pos, d.lod)))
        .collect::<Vec<_>>();
    let loci = functions::format_numbers(clp.ch, &caps, &loci)?;
    let mut out = Metrics::open(clp, detail)?;
    if results.iter().any(|(_, m)| !m.details.is_empty()) {
        out.bean("picard.analysis.FingerprintingDetailMetrics","READ_GROUP\tSAMPLE\tSNP\tSNP_ALLELES\tCHROM\tPOSITION\tEXPECTED_GENOTYPE\tOBSERVED_GENOTYPE\tLOD\tOBS_A\tOBS_B")?;
    }
    for ((rg, d), (pos, lod)) in results
        .iter()
        .flat_map(|(rg, m)| m.details.iter().map(move |d| (rg, d)))
        .zip(loci)
    {
        out.row([
            rg.as_deref().map_or(Value::Null, text),
            text(sample),
            text(&d.snp.name),
            text(&d.snp.allele_string()),
            text(&d.snp.chrom),
            Value::Str(pos),
            text(&d.expected),
            text(&d.observed),
            Value::Str(lod),
            Value::Int(d.counts[0]),
            Value::Int(d.counts[1]),
        ])?;
    }
    out.finish(false)
}

fn observed_name<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    alias: Option<String>,
) -> Result<String, Fault> {
    let reader = checker::vcf(ch, input)?;
    let samples = reader.getFileHeader().getGenotypeSamples();
    let error = |ch: &mut Channel<T>, msg: &str| picard_exception(ch, &JavaString::of(msg));
    if samples.is_empty() {
        return Err(error(
            ch,
            "inputPath VCF file must contain at least one sample.",
        ));
    }
    if samples.len() > 1 && alias.is_none() {
        return Err(error(
            ch,
            "inputPath VCF file contains multiple samples and yet the OBSERVED_SAMPLE_ALIAS parameter is not set.",
        ));
    }
    let name = alias.unwrap_or_else(|| samples[0].clone());
    if !samples.contains(&name) {
        return Err(error(
            ch,
            &format!("inputPath VCF file does not contain OBSERVED_SAMPLE_ALIAS: {name}"),
        ));
    }
    Ok(name)
}

impl<T: Transport> Program<T> for CheckFingerprint {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (detail, summary) = if let Some(prefix) = string(clp, "OUTPUT")? {
            (
                JavaString::of(&format!("{prefix}.fingerprinting_detail_metrics")),
                JavaString::of(&format!("{prefix}.fingerprinting_summary_metrics")),
            )
        } else {
            (
                file(clp, CLASS, "DETAIL_OUTPUT")?,
                file(clp, CLASS, "SUMMARY_OUTPUT")?,
            )
        };
        let map_path = file(clp, CLASS, "HAPLOTYPE_MAP")?;
        let input = string(clp, "INPUT")?.ok_or_else(|| Fault::Internal("missing INPUT".into()))?;
        let genotypes =
            string(clp, "GENOTYPES")?.ok_or_else(|| Fault::Internal("missing GENOTYPES".into()))?;
        let alias = string(clp, "OBSERVED_SAMPLE_ALIAS")?;
        let expected = string(clp, "EXPECTED_SAMPLE_ALIAS")?;
        let Value::Double(bits) = field(clp, CLASS, "GENOTYPE_LOD_THRESHOLD")? else {
            return Err(Fault::Internal("invalid LOD threshold".into()));
        };
        let ch = &mut *clp.ch;
        let input_path = runtime::io_util_path_file(ch, &JavaString::of(&input))?;
        let genotype_path = runtime::io_util_path_file(ch, &JavaString::of(&genotypes))?;
        for p in [&input_path, &map_path, &genotype_path] {
            bytes::assert_file_is_readable(ch, p)?;
        }
        bytes::assert_file_is_writable(ch, &detail)?;
        bytes::assert_file_is_writable(ch, &summary)?;
        let map = HaplotypeMap::read(ch, &map_path)?;
        let dict = |p: &str| SAMSequenceDictionaryExtractor::extractDictionary(p).map_err(unmapped);
        compare_dicts(
            ch,
            dict(&input)?.as_ref(),
            dict(&genotypes)?.as_ref(),
            &format!("Dictionary in {input} does not match dictionary in {genotypes}"),
        )?;
        compare_dicts(
            ch,
            dict(&input)?.as_ref(),
            Some(map.intervals.getHeader().getSequenceDictionary()),
            &format!(
                "Dictionary in {input} does not match dictionary in {}",
                map_path.to_string_lossy()
            ),
        )?;
        let reads = input.ends_with(".sam");
        let observed = if reads {
            checker::read_sample(ch, &input)?.unwrap_or_else(|| "null".to_owned())
        } else {
            observed_name(ch, &input_path, alias)?
        };
        let expected = expected.unwrap_or_else(|| observed.clone());
        if !checker::vcf(ch, &genotype_path)?
            .getFileHeader()
            .getGenotypeSamples()
            .contains(&expected)
        {
            runtime::log(
                ch,
                CLASS,
                runtime::Level::Warning,
                None,
                &[text(&format!(
                    "Sample {expected} where fingerprint was expected not found in {genotypes}"
                ))],
            )?;
            return exit(clp, "EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND");
        }
        let expected_fps = checker::load(ch, &map, &genotype_path, &expected)?;
        let observed_fps = if reads {
            checker::reads(ch, &map, &input_path)?
        } else {
            checker::load(ch, &map, &input_path, &observed)?
                .into_iter()
                .map(|(_, fp)| (None, fp))
                .collect()
        };
        let mut results = Vec::new();
        for (rg, fp) in observed_fps {
            // MatchResults.compareTo prefers the largest LOD, then the
            // first expected sample in String.compareTo order.
            let mut matches = Vec::new();
            for (name, other) in &expected_fps {
                matches.push((name, match_results::calculate(ch, &fp, other)?));
            }
            let (_, best) = matches
                .into_iter()
                .min_by(|(na, a), (nb, b)| {
                    b.lod()
                        .total_cmp(&a.lod())
                        .then_with(|| na.encode_utf16().cmp(nb.encode_utf16()))
                })
                .ok_or_else(|| Fault::Internal("no expected fingerprint".into()))?;
            runtime::log(
                ch,
                CLASS,
                runtime::Level::Info,
                None,
                &[
                    text(&format!(
                        "Read Group: {} / {observed} vs. {expected}: LOD = ",
                        rg.as_deref().unwrap_or("null")
                    )),
                    Value::Double(best.lod().to_bits()),
                ],
            )?;
            results.push((rg, best));
        }
        ch.flush()?;
        write(
            clp,
            &summary,
            &detail,
            &expected,
            f64::from_bits(bits),
            &results,
        )?;
        if results.iter().all(|(_, r)| r.lod() == 0.0) {
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Error,
                None,
                &[text(
                    "No non-zero results found. This is likely an error. Probable cause: EXPECTED_SAMPLE (if provided) or the sample name from INPUT (if EXPECTED_SAMPLE isn't provided)isn't a sample in GENOTYPES file.",
                )],
            )?;
            return exit(clp, "EXIT_CODE_WHEN_NO_VALID_CHECKS");
        }
        Ok(0)
    }
}
