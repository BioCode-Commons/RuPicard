//! Port of picard.arrays.illumina.InfiniumVcfFields.
#![allow(non_snake_case)]

use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::Iso8601Date;
use rupicard_jdk::java::lang::{double::parseDouble, integer::parseInt, j_str::JStr};

use crate::helpers::hts_vcf::unmapped;
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeader, VCFHeaderLineType as Type,
    VCFInfoHeaderLine, VCFStandardHeaderLines,
};
use rupicard_boundary::channel::Fault;
pub(in crate::picard::arrays) const GENOTYPES: [&str; 3] = ["AA", "AB", "BB"];

pub struct InfiniumVcfFields;

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GENOTYPE_VALUES {
    AA,
    AB,
    BB,
}

impl GENOTYPE_VALUES {
    pub const VALUES: [Self; 3] = [Self::AA, Self::AB, Self::BB];
    const CODES: [i32; 3] = [Self::initCode(0), Self::initCode(1), Self::initCode(2)];

    const fn initCode(v: i32) -> i32 {
        v
    }
    pub const fn value(self) -> i32 {
        Self::CODES[self as usize]
    }
    pub const fn ordinal(self) -> i32 {
        self as i32
    }
    pub const fn name(self) -> &'static str {
        GENOTYPES[self as usize]
    }
}

macro_rules! genotype_fields {
    ($prefix:literal) => {
        [
            concat!($prefix, "AA"),
            concat!($prefix, "AB"),
            concat!($prefix, "BB"),
        ]
    };
}

impl InfiniumVcfFields {
    pub const ARRAY_TYPE: &'static str = "arrayType";
    pub const EXTENDED_ILLUMINA_MANIFEST_VERSION: &'static str = "extendedIlluminaManifestVersion";
    pub const CHIP_WELL_BARCODE: &'static str = "chipWellBarcode";
    pub const ANALYSIS_VERSION_NUMBER: &'static str = "analysisVersionNumber";
    pub const SAMPLE_ALIAS: &'static str = "sampleAlias";
    pub const EXPECTED_GENDER: &'static str = "expectedGender";
    pub const FINGERPRINT_GENDER: &'static str = "fingerprintGender";
    pub const GTC_CALL_RATE: &'static str = "gtcCallRate";
    pub const GTC_CALL_RATE_DETAIL: &'static str = "gtcCallRateDetail";
    pub const AUTOCALL_GENDER: &'static str = "autocallGender";
    pub const AUTOCALL_DATE: &'static str = "autocallDate";
    pub const IMAGING_DATE: &'static str = "imagingDate";
    pub const CLUSTER_FILE: &'static str = "clusterFile";
    pub const MANIFEST_FILE: &'static str = "manifestFile";
    pub const EXTENDED_ILLUMINA_MANIFEST_FILE: &'static str = "extendedManifestFile";
    pub const AUTOCALL_VERSION: &'static str = "autocallVersion";
    pub const ZCALL_VERSION: &'static str = "zcallVersion";
    pub const ZCALL_THRESHOLDS: &'static str = "zcallThresholds";
    pub const P_95_RED: &'static str = "p95Red";
    pub const P_95_GREEN: &'static str = "p95Green";
    pub const SCANNER_NAME: &'static str = "scannerName";
    pub const PIPELINE_VERSION: &'static str = "pipelineVersion";
    pub const X: &'static str = "X";
    pub const Y: &'static str = "Y";
    pub const NORMX: &'static str = "NORMX";
    pub const NORMY: &'static str = "NORMY";
    pub const R: &'static str = "R";
    pub const THETA: &'static str = "THETA";
    pub const BAF: &'static str = "BAF";
    pub const LRR: &'static str = "LRR";
    pub const IGC: &'static str = "IGC";
    pub const GTA: &'static str = "GTA";
    pub const GTZ: &'static str = "GTZ";
    pub const ALLELE_A: &'static str = "ALLELE_A";
    pub const ALLELE_B: &'static str = "ALLELE_B";
    pub const ILLUMINA_STRAND: &'static str = "ILLUMINA_STRAND";
    pub const PROBE_A: &'static str = "PROBE_A";
    pub const PROBE_B: &'static str = "PROBE_B";
    pub const BEADSET_ID: &'static str = "BEADSET_ID";
    pub const ILLUMINA_CHR: &'static str = "ILLUMINA_CHR";
    pub const ILLUMINA_POS: &'static str = "ILLUMINA_POS";
    pub const ILLUMINA_BUILD: &'static str = "ILLUMINA_BUILD";
    pub const SOURCE: &'static str = "SOURCE";
    pub const GC_SCORE: &'static str = "GC_SCORE";
    pub const RS_ID: &'static str = "refSNP";
    pub const ZTHRESH_X: &'static str = "zthresh_X";
    pub const ZTHRESH_Y: &'static str = "zthresh_Y";
    pub const TRIALLELIC: &'static str = "TRIALLELIC";
    pub const DUPE: &'static str = "DUPE";
    pub const FAIL_REF: &'static str = "FAIL_REF";
    pub const ZEROED_OUT_ASSAY: &'static str = "ZEROED_OUT_ASSAY";
    pub const N: [&'static str; 3] = genotype_fields!("N_");
    pub const MEAN_R: [&'static str; 3] = genotype_fields!("meanR_");
    pub const DEV_R: [&'static str; 3] = genotype_fields!("devR_");
    pub const MEAN_THETA: [&'static str; 3] = genotype_fields!("meanTHETA_");
    pub const DEV_THETA: [&'static str; 3] = genotype_fields!("devTHETA_");
    pub const MEAN_X: [&'static str; 3] = genotype_fields!("meanX_");
    pub const DEV_X: [&'static str; 3] = genotype_fields!("devX_");
    pub const MEAN_Y: [&'static str; 3] = genotype_fields!("meanY_");
    pub const DEV_Y: [&'static str; 3] = genotype_fields!("devY_");

    pub const NUM_GENOTYPE_VALUES: i32 = GENOTYPE_VALUES::VALUES.len() as i32;

    pub fn getValueFromVcfOtherHeaderLine(header: &VCFHeader, key: &str) -> NativeResult<String> {
        Self::getOptionalValueFromVcfOtherHeaderLine(header, key).ok_or_else(|| {
            format!("java.lang.IllegalArgumentException: Input VCF file is missing header line of type '{key}'").into()
        })
    }

    pub fn getDateFromVcfOtherHeaderLine(
        header: &VCFHeader,
        key: &str,
        pattern: &str,
    ) -> NativeResult<Iso8601Date> {
        let value = Self::getValueFromVcfOtherHeaderLine(header, key)?;
        parse_array_date(&value, pattern).ok_or_else(|| {
            format!("java.lang.IllegalArgumentException: Unrecognized date for '{key}' in VCF header ({value})").into()
        })
    }

    pub fn getOptionalDoubleFromVcfOtherHeaderLine(
        header: &VCFHeader,
        key: &str,
    ) -> NativeResult<Option<f64>> {
        Ok(Self::getOptionalValueFromVcfOtherHeaderLine(header, key)
            .map(|v| parseDouble(&JStr::from(v.as_str())))
            .transpose()?)
    }

    pub fn getIntegerFromVcfOtherHeaderLine(header: &VCFHeader, key: &str) -> NativeResult<i32> {
        let line = header.getOtherHeaderLine(key).ok_or_else(|| {
            format!("java.lang.IllegalArgumentException: Input VCF file is missing header line of type '{key}'")
        })?;
        Ok(parseInt(line.getValue().map(JStr::from).as_ref())?)
    }

    pub fn getOptionalIntegerFromVcfOtherHeaderLine(
        header: &VCFHeader,
        key: &str,
    ) -> NativeResult<Option<i32>> {
        Ok(Self::getOptionalValueFromVcfOtherHeaderLine(header, key)
            .map(|v| parseInt(&JStr::from(v.as_str())))
            .transpose()?)
    }

    pub fn getOptionalValueFromVcfOtherHeaderLine(header: &VCFHeader, key: &str) -> Option<String> {
        header
            .getOtherHeaderLine(key)?
            .getValue()
            .map(str::to_owned)
    }
}

// SimpleDateFormat accepts variable-width numeric fields and ignores a trailing suffix.
// A caller-supplied literal separator must match before the next field skips whitespace.
fn number(text: &mut &str, separator: &str) -> Option<i64> {
    let token = text
        .strip_prefix(separator)?
        .trim_start_matches([' ', '\t']);
    if let Some(rest) = token.strip_prefix("NaN") {
        *text = rest;
        return Some(0);
    }
    let digits = token.strip_prefix('-').unwrap_or(token);
    let mut value = 0_i64;
    let mut size = 0;
    for c in digits.chars() {
        let d = if let Some(d) = c.to_digit(10) {
            i64::from(d)
        } else if !c.is_ascii() {
            let Ok(n) = parseInt(&JStr::from(c.to_string().as_str())) else {
                break;
            };
            i64::from(n)
        } else {
            break;
        };
        value = value.saturating_mul(10).saturating_add(d);
        size += c.len_utf8();
    }
    if size == 0 {
        return None;
    }
    *text = &digits[size..];
    if token.starts_with('-') {
        value = -value;
    }
    Some(i64::from(value as i32))
}

// The GregorianCalendar default has a Julian/Gregorian cutover on 1582-10-15.
// Moving January/February to the end of the previous year accounts for leap days.
fn epoch_day(year: i64, month: i64, day: i64) -> i64 {
    let y = year + (month - 3).div_euclid(12);
    let m = (month - 3).rem_euclid(12);
    let base = 365 * y + y.div_euclid(4) + (153 * m + 2) / 5 + day;
    let gregorian = base - y.div_euclid(100) + y.div_euclid(400) - 719469;
    if gregorian < -141427 {
        base - 719471
    } else {
        gregorian
    }
}

// For America's Eastern zone in the stock imaging formatter, Java resolves gaps
// and repeated wall times with the standard offset. Before US DST it uses EST.
fn new_york_hours_west(local: i64) -> i64 {
    let day = local.div_euclid(86400);
    if day < epoch_day(1918, 1, 1) {
        return 5;
    }
    let mut year = 1970 + (day * 400).div_euclid(146097);
    if day < epoch_day(year, 1, 1) {
        year -= 1;
    }
    if day >= epoch_day(year + 1, 1, 1) {
        year += 1;
    }
    let first = |month| {
        let d = epoch_day(year, month, 1);
        d + (-d - 4).rem_euclid(7)
    };
    let last = |month: i64| first(month + 1) - 7;
    let start = match year {
        1918..=1920 => last(3),
        1942..=1945 => epoch_day(1942, 2, 9),
        1974 => epoch_day(year, 1, 6),
        1975 => epoch_day(year, 2, 23),
        ..=1986 => last(4),
        1987..=2006 => first(4),
        _ => first(3) + 7,
    };
    let end = match year {
        1942..=1945 => epoch_day(1945, 9, 30),
        1921..=1954 => last(9),
        ..=2006 => last(10),
        _ => first(11),
    };
    if local >= start * 86400 + 3 * 3600 && local < end * 86400 + 3600 {
        4
    } else {
        5
    }
}

// ArraysCallingMetricAccumulator supplies exactly these two patterns and zones.
fn parse_array_date(mut text: &str, pattern: &str) -> Option<Iso8601Date> {
    let month = number(&mut text, "")?;
    let day = number(&mut text, "/")?;
    let year = number(&mut text, "/")?;
    let mut hour = number(&mut text, " ")?;
    let minute = number(&mut text, ":")?;
    let second = match pattern {
        "MM/dd/yyyy HH:mm" => 0,
        "MM/dd/yyyy hh:mm:ss a" => {
            let sec = number(&mut text, ":")?;
            // Textual AM/PM follows exactly one literal space, even in lenient mode.
            let period = text.strip_prefix(' ')?.get(..2)?;
            if hour == 12 {
                hour = 0;
            }
            if period.eq_ignore_ascii_case("PM") {
                hour += 12;
            } else if !period.eq_ignore_ascii_case("AM") {
                return None;
            }
            sec
        }
        _ => return None,
    };
    let local = epoch_day(year, month, day) * 86400 + hour * 3600 + minute * 60 + second;
    let utc = if pattern.ends_with(" a") {
        local + new_york_hours_west(local) * 3600
    } else {
        local
    };
    Some(Iso8601Date::fromDate(utc.wrapping_mul(1000)))
}

pub(in crate::picard::arrays) fn add_lines(h: &mut VCFHeader) -> Result<(), Fault> {
    h.addMetaDataLine(
        VCFStandardHeaderLines::getFormatLine("GT")
            .map_err(unmapped)?
            .clone(),
    );
    for id in ["AC", "AF", "AN"] {
        h.addMetaDataLine(
            VCFStandardHeaderLines::getInfoLine(id)
                .map_err(unmapped)?
                .clone(),
        );
    }
    for (id, kind, desc) in [
        ("IGC", Type::Float, "Illumina GenCall Confidence Score"),
        ("X", Type::Integer, "Raw X intensity"),
        ("Y", Type::Integer, "Raw Y intensity"),
        ("NORMX", Type::Float, "Normalized X intensity"),
        ("NORMY", Type::Float, "Normalized Y intensity"),
        ("R", Type::Float, "Normalized R value"),
        ("THETA", Type::Float, "Normalized Theta value"),
        ("BAF", Type::Float, "B Allele Frequency"),
        ("LRR", Type::Float, "Log R Ratio"),
    ] {
        h.addMetaDataLine(VCFFormatHeaderLine::new(id, 1, kind, desc).map_err(unmapped)?);
    }
    for (id, kind, desc) in [
        ("ALLELE_A", Type::String, "A allele"),
        ("ALLELE_B", Type::String, "B allele"),
        ("ILLUMINA_STRAND", Type::String, "Probe strand"),
        ("PROBE_A", Type::String, "Probe base pair sequence"),
        (
            "PROBE_B",
            Type::String,
            "Probe base pair sequence; not missing for strand-ambiguous SNPs",
        ),
        ("BEADSET_ID", Type::Integer, "Bead set ID for normalization"),
        (
            "ILLUMINA_CHR",
            Type::String,
            "Chromosome in Illumina manifest",
        ),
        (
            "ILLUMINA_POS",
            Type::Integer,
            "Position in Illumina manifest",
        ),
        (
            "ILLUMINA_BUILD",
            Type::String,
            "Genome Build in Illumina manifest",
        ),
        ("SOURCE", Type::String, "Probe source"),
        ("GC_SCORE", Type::Float, "Gentrain Score"),
        ("refSNP", Type::String, "dbSNP rsID"),
    ] {
        h.addMetaDataLine(VCFInfoHeaderLine::new(id, 1, kind, desc).map_err(unmapped)?);
    }
    for gt in GENOTYPES {
        h.addMetaDataLine(
            VCFInfoHeaderLine::new(
                &format!("N_{gt}"),
                1,
                Type::Integer,
                &format!("Number of {gt} calls in training set"),
            )
            .map_err(unmapped)?,
        );
        for (prefix, stat) in [("dev", "Standard deviation"), ("mean", "Mean")] {
            for key in ["R", "THETA", "X", "Y"] {
                h.addMetaDataLine(
                    VCFInfoHeaderLine::new(
                        &format!("{prefix}{key}_{gt}"),
                        1,
                        Type::Float,
                        &format!("{stat} of normalized {key} for {gt} cluster"),
                    )
                    .map_err(unmapped)?,
                );
            }
        }
    }
    for (id, desc) in [
        ("DUPE", "Duplicate assays position."),
        ("TRIALLELIC", "Tri-allelic assay."),
        ("FAIL_REF", "Assay failed to map to reference."),
        (
            "ZEROED_OUT_ASSAY",
            "Assay Zeroed out (marked as uncallable) in the Illumina Cluster File",
        ),
    ] {
        h.addMetaDataLine(VCFFilterHeaderLine::new(id, desc).map_err(unmapped)?);
    }
    Ok(())
}
