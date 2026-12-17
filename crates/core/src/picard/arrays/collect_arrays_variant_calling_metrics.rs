//! Port of `picard/arrays/CollectArraysVariantCallingMetrics.java` (owner: T32B).

use super::arrays_calling_metric_accumulator::{Accumulator, Counts, SUMMARY, Sites};
use crate::{
    helpers::{
        hts_records::exception,
        hts_vcf::{file, read_error, unmapped},
        hts_wgs::Metrics,
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        picard_exception::{picard_exception, picard_exception_from},
    },
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMSequenceDictionary, util::SequenceUtil},
    variant::vcf::{VCFFileReader, VCFHeader, VCFReader},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Number},
};

const CLASS: &str = "picard.arrays.CollectArraysVariantCallingMetrics";
const CONTROL: &[&str] = &[
    "DNP(High)",
    "DNP(Bgnd)",
    "Biotin(High)",
    "Biotin(Bgnd)",
    "Extension(A)",
    "Extension(T)",
    "Extension(C)",
    "Extension(G)",
    "TargetRemoval",
    "Hyb(High)",
    "Hyb(Medium)",
    "Hyb(Low)",
    "String(PM)",
    "String(MM)",
    "NSB(Bgnd)Red",
    "NSB(Bgnd)Purple",
    "NSB(Bgnd)Blue",
    "NSB(Bgnd)Green",
    "NP(A)",
    "NP(T)",
    "NP(C)",
    "NP(G)",
    "Restore",
];
const DETAIL: &str = concat!(
    "CHIP_WELL_BARCODE\tSAMPLE_ALIAS\tANALYSIS_VERSION\tCHIP_TYPE\tAUTOCALL_PF\tAUTOCALL_DATE\t",
    "IMAGING_DATE\tIS_ZCALLED\tGTC_CALL_RATE\tAUTOCALL_GENDER\tFP_GENDER\tREPORTED_GENDER\t",
    "GENDER_CONCORDANCE_PF\tHET_PCT\tCLUSTER_FILE_NAME\tP95_GREEN\tP95_RED\tAUTOCALL_VERSION\t",
    "ZCALL_VERSION\tEXTENDED_MANIFEST_VERSION\tHET_HOMVAR_RATIO\tSCANNER_NAME\tPIPELINE_VERSION"
);

fn optional<'a>(h: &'a VCFHeader, key: &str) -> Option<&'a str> {
    h.getOtherHeaderLine(key).and_then(|l| l.getValue())
}

fn required<'a, T: Transport>(
    ch: &mut Channel<T>,
    h: &'a VCFHeader,
    key: &str,
) -> Result<&'a str, Fault> {
    optional(h, key).ok_or_else(|| {
        exception(
            ch,
            "java.lang.IllegalArgumentException",
            Some(format!(
                "Input VCF file is missing header line of type '{key}'"
            )),
        )
    })
}

fn integer<T: Transport>(ch: &mut Channel<T>, text: &str) -> Result<Value, Fault> {
    match text.parse::<i32>() {
        Ok(x) => Ok(Value::Int(x)),
        Err(_) => runtime::parse_number(ch, Number::Integer, &JavaString::of(text)),
    }
}

fn controls<T: Transport>(ch: &mut Channel<T>, h: &VCFHeader) -> Result<Vec<Vec<Value>>, Fault> {
    // Split the available prefix together. An earlier bad row must still
    // raise before the first missing header.
    let lines: Vec<_> = CONTROL
        .iter()
        .map_while(|k| optional(h, k).map(JavaString::of))
        .collect();
    let mut rows = vec![];
    for tokens in runtime::split(ch, r"\|", 0, &lines)? {
        let mut row = vec![];
        for i in 0..4 {
            let Some(token) = tokens.get(i) else {
                let n = Value::Int(i as i32);
                let text =
                    runtime::format(ch, "Index %d out of bounds for length %d", &[n.clone(), n])?;
                return Err(exception(
                    ch,
                    "java.lang.ArrayIndexOutOfBoundsException",
                    Some(text.to_string_lossy()),
                ));
            };
            row.push(if i < 2 {
                Value::Str(token.clone())
            } else {
                integer(ch, &token.to_string_lossy())?
            });
        }
        rows.push(row);
    }
    if let Some(key) = CONTROL.get(rows.len()) {
        required(ch, h, key)?;
    }
    Ok(rows)
}

fn sex<T: Transport>(ch: &mut Channel<T>, s: Option<&str>) -> Result<&'static str, Fault> {
    let Some(s) = s else { return Ok("N") };
    for (name, symbol) in [
        ("Male", "M"),
        ("Female", "F"),
        ("Unknown", "U"),
        ("NotReported", "N"),
    ] {
        if name.eq_ignore_ascii_case(s) || symbol.eq_ignore_ascii_case(s) {
            return Ok(symbol);
        }
    }
    Err(picard_exception(
        ch,
        &JavaString::of(&format!("Unrecognized Sex string: {s}")),
    ))
}

struct Metadata {
    before_pf: Vec<Value>,
    after_pf: Vec<Value>,
    after_het: Vec<Value>,
    after_ratio: Vec<Value>,
}
impl Metadata {
    fn new<T: Transport>(ch: &mut Channel<T>, h: &VCFHeader) -> Result<Self, Fault> {
        let opt = |key| optional(h, key).map_or(Value::Null, Value::str);
        let alias = required(ch, h, "sampleAlias")?;
        let version = optional(h, "analysisVersionNumber")
            .map(|s| integer(ch, s))
            .transpose()?
            .unwrap_or(Value::Null);
        let chip = required(ch, h, "arrayType")?;
        let reported = sex(ch, optional(h, "expectedGender"))?;
        let fingerprint = sex(ch, optional(h, "fingerprintGender"))?;
        let rate = optional(h, "gtcCallRate")
            .map(|s| runtime::parse_number(ch, Number::Double, &JavaString::of(s)))
            .transpose()?
            .unwrap_or(Value::Null);
        let gender = required(ch, h, "autocallGender")?;
        let autocall = sex(ch, Some(gender))?;
        let version_auto = required(ch, h, "autocallVersion")?;
        let dates = [
            ("autocallDate", "MM/dd/yyyy HH:mm", ""),
            ("imagingDate", "MM/dd/yyyy hh:mm:ss a", "America/New_York"),
        ];
        let texts: Vec<_> = dates
            .iter()
            .map_while(|(key, pattern, zone)| optional(h, key).map(|text| (*pattern, *zone, text)))
            .collect();
        let mut rendered = vec![];
        for (i, date) in runtime::iso_dates(ch, &texts)?.into_iter().enumerate() {
            let Some(date) = date else {
                return Err(exception(
                    ch,
                    "java.lang.IllegalArgumentException",
                    Some(format!(
                        "Unrecognized date for '{}' in VCF header ({})",
                        dates[i].0, texts[i].2
                    )),
                ));
            };
            rendered.push(Value::Str(date));
        }
        if let Some((key, _, _)) = dates.get(rendered.len()) {
            required(ch, h, key)?;
        }
        let manifest = required(ch, h, "extendedIlluminaManifestVersion")?;
        let zcalled = optional(h, "zcallThresholds").is_some_and(|s| !s.is_empty());
        let cluster = required(ch, h, "clusterFile")?;
        let green = required(ch, h, "p95Green")?;
        let green = integer(ch, green)?;
        let red = required(ch, h, "p95Red")?;
        let red = integer(ch, red)?;
        let scanner = required(ch, h, "scannerName")?;
        let genders = [autocall, fingerprint, reported];
        let count = |s| genders.iter().filter(|&&x| x == s).count();
        let concordant = (count("F") > 1 && count("M") == 0) || (count("M") > 1 && count("F") == 0);
        rendered.extend([
            Value::Bool(zcalled),
            rate,
            Value::str(autocall),
            Value::str(fingerprint),
            Value::str(reported),
            Value::Bool(concordant),
        ]);
        Ok(Self {
            before_pf: vec![Value::str(alias), version, Value::str(chip)],
            after_pf: rendered,
            after_het: vec![
                Value::str(cluster),
                green,
                red,
                Value::str(version_auto),
                opt("zcallVersion"),
                Value::str(manifest),
            ],
            after_ratio: vec![Value::str(scanner), opt("pipelineVersion")],
        })
    }

    fn detail(&self, name: &str, d: &Counts) -> Vec<Value> {
        let mut row = vec![Value::str(name)];
        row.extend_from_slice(&self.before_pf);
        row.push(d.autocall_pf());
        row.extend_from_slice(&self.after_pf);
        row.push(d.het_pct());
        row.extend_from_slice(&self.after_het);
        row.push(d.het_ratio());
        row.extend_from_slice(&self.after_ratio);
        row.extend(d.fields());
        row
    }
}

// Both bit sets are populated from a full scan. Only the SNP set is
// queried by this accumulator, and membership never iterates its keys.
fn sites<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    dict: Option<&SAMSequenceDictionary>,
) -> Result<Sites, Fault> {
    let mut reader = VCFFileReader::withRequirement(path.to_string_lossy(), false)
        .map_err(|e| read_error(ch, path, e))?;
    let db = reader
        .getFileHeader()
        .getSequenceDictionary()
        .map_err(unmapped)?;
    if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(db.as_ref(), dict) {
        let uri = runtime::file_to_uri(ch, path)?.to_string_lossy();
        return Err(match exception(ch, e.className(), Some(e.getMessage())) {
            Fault::Thrown(t) => picard_exception_from(
                ch,
                &JavaString::of(&format!(
                    "Sequence dictionary for (DBSNP: {uri}) does not match sequence dictionary for (INPUT)"
                )),
                &t,
            ),
            f => f,
        });
    }
    let mut sites = Sites::new();
    for rec in reader.iterator().map_err(|e| read_error(ch, path, e))? {
        let v = rec.map_err(|e| read_error(ch, path, e))?;
        if v.isSNP() {
            sites
                .entry(v.getContig().to_owned())
                .or_default()
                .extend(v.getStart()..=v.getEnd());
        }
    }
    reader.close().map_err(|e| read_error(ch, path, e))?;
    Ok(sites)
}

fn header<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<VCFHeader, Fault> {
    let mut reader =
        VCFFileReader::new(path.to_string_lossy()).map_err(|e| read_error(ch, path, e))?;
    let h = reader.getFileHeader().clone();
    reader.close().map_err(|e| read_error(ch, path, e))?;
    Ok(h)
}

// One worker, one VCF and no interval restriction. Segments have inclusive
// endpoints and a spanning record belongs to its first overlapping segment.
fn process<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    dict: &SAMSequenceDictionary,
    a: &mut Accumulator,
) -> Result<(), Fault> {
    let mut reader =
        VCFFileReader::new(path.to_string_lossy()).map_err(|e| read_error(ch, path, e))?;
    for seq in dict.getSequences() {
        let name = seq
            .getSequenceName()
            .ok_or_else(|| unmapped("unnamed contig"))?;
        let length = seq.getSequenceLength();
        let mut start = 1i32;
        while start <= length {
            let end = start.saturating_add(100_000_000).min(length);
            for rec in reader
                .query(name, start, end)
                .map_err(|e| read_error(ch, path, e))?
            {
                let v = rec.map_err(|e| read_error(ch, path, e))?;
                if start == 1 || v.getStart() >= start {
                    a.accumulate(ch, &v)?;
                }
            }
            if end == length {
                break;
            }
            start = end + 1;
        }
    }
    reader.close().map_err(|e| read_error(ch, path, e))
}

fn write<T: Transport>(
    clp: &mut Clp<'_, T>,
    prefix: &str,
    extension: &str,
    bean: &str,
    columns: &str,
    mut rows: Vec<Vec<Value>>,
) -> Result<(), Fault> {
    // Format only after reduction. Each row crosses the boundary together,
    // including float (not widened), boolean and null fields.
    for row in &mut rows {
        *row = runtime::metric_values(clp.ch, row)?
            .into_iter()
            .map(Value::Str)
            .collect();
    }
    let mut file = Metrics::open(clp, &JavaString::of(&format!("{prefix}.{extension}")))?;
    if !rows.is_empty() {
        file.bean(&format!("{CLASS}${bean}"), columns)?;
        for row in rows {
            file.row(row)?;
        }
    }
    file.finish(false)
}

#[derive(Default)]
pub struct CollectArraysVariantCallingMetrics;
impl<T: Transport> Program<T> for CollectArraysVariantCallingMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let db = file(clp, CLASS, "DBSNP")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        let ch = &mut *clp.ch;
        bytes::assert_file_is_readable(ch, &input)?;
        bytes::assert_file_is_readable(ch, &db)?;
        let h = header(ch, &input)?;
        let dict = VCFFileReader::getSequenceDictionary(input.to_string_lossy())
            .map_err(|e| read_error(ch, &input, e))?;
        runtime::log(
            ch,
            CLASS,
            runtime::Level::Info,
            None,
            &[Value::str("Loading dbSNP file.")],
        )?;
        let db = sites(ch, &db, dict.as_ref())?;
        runtime::log(
            ch,
            CLASS,
            runtime::Level::Info,
            None,
            &[Value::str("Starting iteration of variants.")],
        )?;
        let controls = controls(ch, &h)?;
        let segments = header(ch, &input)?
            .getSequenceDictionary()
            .map_err(unmapped)?
            .ok_or_else(|| unmapped("missing array sequence dictionary"))?;
        let names = h.getGenotypeSamples();
        let mut a = Accumulator::new(ch, names, db)?;
        let metadata = Metadata::new(ch, &h)?;
        process(ch, &input, &segments, &mut a)?;
        let (summary, order) = a.collapse(ch, names)?;
        let details = order
            .into_iter()
            .map(|name| metadata.detail(&name, &a.samples[&name]))
            .collect();
        let prefix = runtime::file_absolute_path(ch, &output)?.to_string_lossy();
        write(
            clp,
            &prefix,
            "arrays_variant_calling_detail_metrics",
            "ArraysVariantCallingDetailMetrics",
            &format!("{DETAIL}\t{SUMMARY}"),
            details,
        )?;
        write(
            clp,
            &prefix,
            "arrays_variant_calling_summary_metrics",
            "ArraysVariantCallingSummaryMetrics",
            SUMMARY,
            vec![summary.fields()],
        )?;
        write(
            clp,
            &prefix,
            "arrays_control_code_summary_metrics",
            "ArraysControlCodesSummaryMetrics",
            "CONTROL\tCATEGORY\tRED\tGREEN",
            controls,
        )?;
        Ok(0)
    }
}
