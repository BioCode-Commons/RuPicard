//! Port of `picard/arrays/GtcToVcf.java` (owner: T32B).

use super::illumina::{
    arrays_control_info::CONTROLS,
    build37_extended_illumina_manifest::VERSION,
    build37_extended_illumina_manifest_record::Extended,
    illumina_manifest::{Manifest, error, npe},
    illumina_manifest_record::Assay,
    infinium_data_file::{self as data, Input},
    infinium_egt_file::{self, Cluster, Egt},
    infinium_gtc_file::{self, Gtc},
    infinium_gtc_record::Record,
    infinium_vcf_fields::{self, GENOTYPES},
};
use crate::helpers::hts_pipeline2::{Codec as SpillCodec, VcfSpill, spill};
use crate::{
    helpers::{
        hts_arrays::Writer,
        hts_records::{common, exception, field},
        hts_vcf::{file, read_error, unmapped},
        hts_vcf2::{Progress, header_error},
        hts_wgs::caps,
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        picard_exception::picard_exception_from,
    },
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, reference::ReferenceSequenceFileFactory, util::SortingCollection,
    },
    variant::{
        variantcontext::{
            Allele, GenotypeBuilder, VariantAttribute, VariantContext, VariantContextBuilder,
            VariantContextUtils,
        },
        vcf::{VCFFileReader, VCFHeader, VCFHeaderLine, VCFReader, VCFRecordCodec},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    functions::{Function, math, pow_to},
    runtime::{self, Level},
};
use std::{cell::RefCell, collections::HashMap};

const CLASS: &str = "picard.arrays.GtcToVcf";
#[derive(Default)]
pub struct GtcToVcf {
    dictionary: Option<SAMSequenceDictionary>,
}

fn optional<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<Option<JavaString>, Fault> {
    match field(clp, CLASS, key)? {
        Value::File(s) => Ok(Some(s)),
        Value::Null => Ok(None),
        _ => Err(unmapped(key)),
    }
}
fn processing<T: Transport, R>(
    ch: &mut Channel<T>,
    path: &JavaString,
    res: Result<R, Fault>,
) -> Result<R, Fault> {
    match res {
        Err(Fault::Thrown(e)) if runtime::token_instanceof(ch, e.id, data::IO)? => {
            let path = runtime::file_absolute_path(ch, path)?.to_string_lossy();
            Err(picard_exception_from(
                ch,
                &JavaString::of(&format!("Error processing GTC File: {path}")),
                &e,
            ))
        }
        other => other,
    }
}
impl<T: Transport> Program<T> for GtcToVcf {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        for key in [
            "INPUT",
            "EXTENDED_ILLUMINA_MANIFEST",
            "ILLUMINA_BEAD_POOL_MANIFEST_FILE",
        ] {
            let path = file(clp, CLASS, key)?;
            bytes::assert_file_is_readable(clp.ch, &path)?;
        }
        let output = file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let reference = clp
            .reference_sequence
            .as_ref()
            .ok_or_else(|| unmapped("reference"))?;
        let fasta =
            ReferenceSequenceFileFactory::getReferenceSequenceFile(reference.to_string_lossy())
                .map_err(unmapped)?;
        let dict = fasta.getSequenceDictionary().ok_or_else(|| {
            crate::helpers::hts_intervals::no_dictionary(
                clp.ch,
                "getSequence(int)",
                "sequenceDictionary",
            )
        })?;
        let message = match dict.getSequenceByIndex(0).and_then(|s| s.getAssembly()) {
            Some("GRCh37") => None,
            None => Some("Assembly tag ('AS') is required in the sequence dictionary).".into()),
            Some(s) => Some(format!(
                "The selected reference sequence ('{s}') is not supported.  This tool is currently only implemented to support NCBI Build 37 / HG19 Reference Sequence."
            )),
        };
        if let Some(message) = message {
            return Ok(Some(vec![Some(JavaString::of(&message))]));
        }
        self.dictionary = Some(dict.clone());
        for key in ["FINGERPRINT_GENOTYPES_VCF_FILE", "GENDER_GTC"] {
            if let Some(path) = optional(clp, key)? {
                bytes::assert_file_is_readable(clp.ch, &path)?;
            }
        }
        Ok(None)
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let bpm = file(clp, CLASS, "ILLUMINA_BEAD_POOL_MANIFEST_FILE")?;
        let fp = if let Some(path) = optional(clp, "FINGERPRINT_GENOTYPES_VCF_FILE")? {
            let mut reader = VCFFileReader::withRequirement(path.to_string_lossy(), false)
                .map_err(|e| read_error(clp.ch, &path, e))?;
            let sex = reader
                .getFileHeader()
                .getMetaDataLine("gender")
                .and_then(|l| l.getValue())
                .unwrap_or("Unknown")
                .to_owned();
            reader.close().map_err(|e| read_error(clp.ch, &path, e))?;
            if !matches!(sex.as_str(), "Male" | "Female" | "Unknown" | "NotReported") {
                return Err(exception(
                    clp.ch,
                    "java.lang.IllegalArgumentException",
                    Some(format!("No enum constant picard.pedigree.Sex.{sex}")),
                ));
            }
            sex
        } else {
            "Unknown".to_owned()
        };
        let gender = if let Some(path) = optional(clp, "GENDER_GTC")? {
            let result = infinium_gtc_file::load(clp.ch, &path, &bpm);
            processing(clp.ch, &path, result)?.text("Gender")
        } else {
            None
        };
        let result = (|| {
            let g = infinium_gtc_file::load(clp.ch, &input, &bpm)?;
            let cluster = file(clp, CLASS, "CLUSTER_FILE")?;
            let egt = infinium_egt_file::parse(Input(&data::read(clp.ch, &cluster)?))
                .map_err(|e| e.fault(clp.ch))?;
            let path = file(clp, CLASS, "EXTENDED_ILLUMINA_MANIFEST")?;
            let manifest = match Manifest::open(clp.ch, &path, true) {
                Err(Fault::Thrown(e)) if runtime::token_instanceof(clp.ch, e.id, data::IO)? => {
                    return Err(picard_exception_from(
                        clp.ch,
                        &JavaString::of("Error during setup"),
                        &e,
                    ));
                }
                v => v?,
            };
            let descriptor = manifest.tag("Descriptor File Name").unwrap_or("null");
            let snp=g.text("SnpManifest").ok_or_else(||npe(clp.ch,"Cannot invoke \"String.equalsIgnoreCase(String)\" because \"gtcManifestName\" is null"))?;
            if !stem(&snp).eq_ignore_ascii_case(stem(descriptor)) {
                return Err(error(
                    clp.ch,
                    format!(
                        "The GTC's manifest name {} does not match the Illumina manifest name {}",
                        stem(&snp),
                        stem(descriptor)
                    ),
                ));
            }
            if g.snps != manifest.loci {
                runtime::log(
                    clp.ch,
                    CLASS,
                    Level::Warning,
                    None,
                    &[
                        Value::str("The number of Assays in the GTC file: "),
                        Value::Int(g.snps),
                        Value::str(
                            " does not equal the number of Assays in the Illumina manifest file: ",
                        ),
                        Value::Int(manifest.loci),
                    ],
                )?;
            }
            let dict = self.dictionary.take().ok_or_else(|| unmapped("assembly"))?;
            let sample = stem(&bytes::file_name(clp.ch, &input)?.to_string_lossy()).to_owned();
            let header = header(clp, &manifest, &g, &dict, &sample, &fp, gender)?;
            write(clp, dict, header, manifest, &g, &egt, &sample)?;
            Ok(0)
        })();
        processing(clp.ch, &input, result)
    }
}
fn stem(s: &str) -> &str {
    s.rsplit_once('.').map_or(s, |(head, _)| head)
}
fn meta(header: &mut VCFHeader, key: &str, v: impl Into<String>) -> Result<(), Fault> {
    header.addMetaDataLine(VCFHeaderLine::new(key, v.into()).map_err(unmapped)?);
    Ok(())
}
fn header<T: Transport>(
    clp: &mut Clp<'_, T>,
    m: &Manifest,
    g: &Gtc,
    dict: &SAMSequenceDictionary,
    sample: &str,
    fp: &str,
    gender: Option<String>,
) -> Result<VCFHeader, Fault> {
    let mut h = VCFHeader::fromMetaDataAndSamples([], vec![sample.to_owned()]).map_err(unmapped)?;
    let manifest = file(clp, CLASS, "EXTENDED_ILLUMINA_MANIFEST")?;
    let cluster = file(clp, CLASS, "CLUSTER_FILE")?;
    let filename = bytes::file_name(clp.ch, &manifest)?.to_string_lossy();
    let descriptor = m.tag("Descriptor File Name").unwrap_or("null");
    meta(
        &mut h,
        "fileDate",
        runtime::now(clp.ch)?.1.to_string_lossy(),
    )?;
    meta(&mut h, "source", "GtcToVcf")?;
    meta(&mut h, "arrayType", stem(descriptor))?;
    meta(&mut h, "extendedManifestFile", filename.clone())?;
    meta(
        &mut h,
        "extendedIlluminaManifestVersion",
        m.tag(VERSION).unwrap_or("?"),
    )?;
    meta(&mut h, "chipWellBarcode", sample)?;
    for (field_name, key) in [
        ("ANALYSIS_VERSION_NUMBER", "analysisVersionNumber"),
        ("SAMPLE_ALIAS", "sampleAlias"),
        ("EXPECTED_GENDER", "expectedGender"),
        ("PIPELINE_VERSION", "pipelineVersion"),
    ] {
        let v = field(clp, CLASS, field_name)?;
        if v != Value::Null {
            meta(
                &mut h,
                key,
                runtime::to_string(clp.ch, &v)?.to_string_lossy(),
            )?;
        }
    }
    let x = g.ints(clp.ch, "RawControlXIntensities")?;
    let y = g.ints(clp.ch, "RawControlYIntensities")?;
    let mut values = vec![];
    for i in 0..CONTROLS.len() {
        let k = i * (x.len() / CONTROLS.len());
        for data in [x, y] {
            values.push(Value::Int(*data.get(k).ok_or_else(|| {
                data::Error::Bounds(k as i32, data.len()).fault(clp.ch)
            })?));
        }
    }
    let controls =
        runtime::format(clp.ch, &"%d|%d%n".repeat(CONTROLS.len()), &values)?.to_string_lossy();
    for ((key, category), ints) in CONTROLS.iter().zip(controls.lines()) {
        meta(&mut h, key, format!("{key}|{category}|{ints}"))?;
    }
    meta(&mut h, "fingerprintGender", fp)?;
    meta(
        &mut h,
        "autocallGender",
        gender.or_else(|| g.text("Gender")).unwrap_or_default(),
    )?;
    for (key, name) in [
        ("autocallDate", "AutoCallDate"),
        ("imagingDate", "ImagingDate"),
        ("autocallVersion", "AutoCallVersion"),
        ("scannerName", "ScannerName"),
    ] {
        meta(&mut h, key, g.text(name).unwrap_or_default())?;
    }
    meta(
        &mut h,
        "clusterFile",
        bytes::file_name(clp.ch, &cluster)?.to_string_lossy(),
    )?;
    meta(&mut h, "manifestFile", descriptor)?;
    meta(&mut h, "content", filename)?;
    let reference = clp
        .reference_sequence
        .as_ref()
        .ok_or_else(|| unmapped("reference"))?;
    meta(
        &mut h,
        "reference",
        runtime::file_absolute_path(clp.ch, reference)?.to_string_lossy(),
    )?;
    meta(
        &mut h,
        "picardVersion",
        clp.version()?
            .ok_or_else(|| unmapped("version"))?
            .to_string_lossy(),
    )?;
    for (key, name) in [("p95Red", "P95Red"), ("p95Green", "P95Green")] {
        meta(
            &mut h,
            key,
            runtime::to_string(clp.ch, &Value::Int(g.integer(name)?))?.to_string_lossy(),
        )?;
    }
    infinium_vcf_fields::add_lines(&mut h)?;
    h.setSequenceDictionary(dict).map_err(unmapped)?;
    Ok(h)
}

struct AssayCall<'a> {
    r: Extended,
    g: Record,
    c: &'a Cluster,
}

// Picard's polarToEuclidean. Evaluate each Math operation on columns of
// consecutive AA/AB/BB clusters in the pinned VM, then narrow to floats.
fn format_calls<T: Transport>(
    ch: &mut Channel<T>,
    batch: &[AssayCall<'_>],
) -> Result<Vec<String>, Fault> {
    let cap = caps(ch)?;
    let half_pi = std::f64::consts::FRAC_PI_2;
    let clusters: Vec<_> = batch
        .iter()
        .flat_map(|row| (0..3).map(|k| (row.c, k)))
        .collect();
    let angles: Vec<_> = clusters
        .iter()
        .map(|(c, k)| half_pi * f64::from(c.mean_theta[*k]))
        .collect();
    let tangents = math(ch, &cap, Function::Tan, &angles)?;
    let cosines = math(ch, &cap, Function::Cos, &angles)?;
    let ratio: Vec<_> = tangents.iter().map(|x| 1. + x).collect();
    let den: Vec<_> = ratio.iter().zip(cosines).map(|(r, c)| r * c).collect();
    let inv = pow_to(ch, &cap, &den, -2.)?;
    let mut factors = Vec::new();
    let mut means = Vec::new();
    for (i, &(c, k)) in clusters.iter().enumerate() {
        let r = f64::from(c.mean_r[k]);
        let x = r / ratio[i];
        means.push([x as f32, (r - x) as f32]);
        let theta = -(half_pi * r) * inv[i];
        let radial = 1. / ratio[i];
        factors.extend([
            f64::from(c.dev_theta[k]),
            f64::from(c.dev_r[k]),
            theta,
            radial,
            1. - radial,
        ]);
    }
    let squared = pow_to(ch, &cap, &factors, 2.)?;
    let variances: Vec<_> = squared
        .as_chunks::<5>()
        .0
        .iter()
        .flat_map(|v| [v[2] * v[0] + v[3] * v[1], v[2] * v[0] + v[4] * v[1]])
        .collect();
    let dev = pow_to(ch, &cap, &variances, 0.5)?;
    let mut numbers = Vec::new();
    for (i, row) in batch.iter().enumerate() {
        let c = row.c;
        numbers.extend(row.g.values);
        numbers.push(c.score);
        for k in 0..3 {
            let n = i * 3 + k;
            numbers.extend([
                c.dev_r[k],
                c.mean_r[k],
                c.dev_theta[k],
                c.mean_theta[k],
                dev[2 * n] as f32,
                means[n][0],
                dev[2 * n + 1] as f32,
                means[n][1],
            ]);
        }
    }
    let values: Vec<_> = numbers.iter().copied().map(f64::from).collect();
    let formatted = runtime::decimal_batch(ch, "0.###", &values)?;
    Ok(numbers
        .into_iter()
        .zip(formatted)
        .map(|(n, s)| {
            if n.is_finite() {
                s.to_string_lossy()
            } else {
                ".".to_owned()
            }
        })
        .collect())
}

fn variant<T: Transport>(
    ch: &mut Channel<T>,
    sample: &str,
    call: AssayCall<'_>,
    values: &[String],
    strict: bool,
    progress: &mut Progress,
) -> Result<VariantContext, Fault> {
    let AssayCall { r, g, c } = call;
    let a = &r.assay;
    let allele = |s: &str| {
        if s.is_empty() {
            Ok(Allele::NO_CALL)
        } else {
            Allele::create(s, s == r.reference).map_err(unmapped)
        }
    };
    let aa = allele(&r.a)?;
    let bb = allele(&r.b)?;
    let reference = allele(&r.reference)?;
    let pos = r.pos.ok_or_else(|| {
        npe(
            ch,
            "Cannot invoke \"java.lang.Integer.intValue()\" because \"position\" is null",
        )
    })?;
    progress.advance(ch, 1, &r.chrom, pos)?;
    if aa == bb {
        return Err(error(
            ch,
            format!("Found same allele ({}) for A and B ", aa.getDisplayString()),
        ));
    }
    let mut alleles = vec![reference.clone()];
    for alt in [&aa, &bb] {
        if *alt != reference {
            alleles.push(alt.clone())
        }
    }
    let calls = match g.call {
        0 => [Allele::NO_CALL, Allele::NO_CALL],
        1 => [aa.clone(), aa.clone()],
        2 => [aa.clone(), bb.clone()],
        3 => [bb.clone(), bb.clone()],
        code => {
            return Err(error(
                ch,
                format!("Unexpected genotype call [{code}] for SNP: {}", a.name),
            ));
        }
    };
    let mut attrs = HashMap::new();
    for (key, value) in ["IGC", "NORMX", "NORMY", "R", "THETA", "BAF", "LRR"]
        .into_iter()
        .zip(values)
    {
        attrs.insert(key.to_owned(), VariantAttribute::from(value));
    }
    attrs.insert("X".into(), g.x.into());
    attrs.insert("Y".into(), g.y.into());
    let gt = GenotypeBuilder::createWithAttributes(sample, calls, &attrs);
    let mut b = VariantContextBuilder::new();
    let end = pos.wrapping_add(reference.length()).wrapping_sub(1);
    b.source(a.name.as_str())
        .chr(r.chrom.as_str())
        .start(pos.into())
        .stop(end.into())
        .alleles(alleles)
        .id(a.name.as_str())
        .genotypeList([gt.clone()]);
    VariantContextUtils::calculateChromosomeCountsForBuilder(&mut b, false).map_err(unmapped)?;
    b.attribute("ALLELE_A", aa)
        .attribute("ALLELE_B", bb)
        .attribute("ILLUMINA_STRAND", &a.strand)
        .attribute("PROBE_A", if a.probe.is_empty() { "." } else { &a.probe })
        .attribute(
            "PROBE_B",
            if a.probe_b.is_empty() {
                "."
            } else {
                &a.probe_b
            },
        )
        .attribute("BEADSET_ID", a.bead_set)
        .attribute("ILLUMINA_CHR", &a.chrom)
        .attribute("ILLUMINA_POS", a.pos)
        .attribute("ILLUMINA_BUILD", &a.build)
        .attribute("SOURCE", a.source_name.replace(';', ",").replace(' ', "_"))
        .attribute("GC_SCORE", &values[7]);
    for (i, gt) in GENOTYPES.iter().enumerate() {
        b.attribute(format!("N_{gt}"), c.n[i]);
        for (name, value) in [
            "devR",
            "meanR",
            "devTHETA",
            "meanTHETA",
            "devX",
            "meanX",
            "devY",
            "meanY",
        ]
        .into_iter()
        .zip(&values[8 + 8 * i..])
        {
            b.attribute(format!("{name}_{gt}"), value);
        }
    }
    if let Some(id) = r.rs.filter(|s| !s.is_empty()) {
        b.attribute("refSNP", id);
    }
    if c.score == 0. {
        b.filter("ZEROED_OUT_ASSAY").map_err(unmapped)?;
        if gt.isCalled() {
            let msg = format!(
                "Found a call (genotype: {}) on a zeroed out Assay",
                gt.toString()
            );
            if strict {
                return Err(error(ch, format!("{msg}!!")));
            }
            runtime::log(
                ch,
                CLASS,
                Level::Warning,
                None,
                &[Value::str(&format!(
                    "{msg}. This could occur if you called genotypes on a different cluster file than used here."
                ))],
            )?;
        }
    }
    if r.flag == "DUPE" {
        b.filter("DUPE").map_err(unmapped)?;
    }
    b.make().map_err(unmapped)
}
fn write<T: Transport>(
    clp: &mut Clp<'_, T>,
    dict: SAMSequenceDictionary,
    mut header: VCFHeader,
    mut manifest: Manifest,
    g: &Gtc,
    egt: &Egt,
    sample: &str,
) -> Result<(), Fault> {
    let out = file(clp, CLASS, "OUTPUT")?;
    let strict = field(clp, CLASS, "DO_NOT_ALLOW_CALLS_ON_ZEROED_OUT_ASSAYS")? == Value::Bool(true);
    let args = common(clp)?;
    let limit = args
        .max_records_in_ram
        .ok_or_else(|| unmapped("RAM limit"))?;
    let codec = VcfSpill::new(VCFRecordCodec::new(header.clone()).map_err(unmapped)?);
    let order = header
        .getVCFRecordComparator()
        .map_err(|e| header_error(clp.ch, e))?;
    let failed = RefCell::new(None);
    let compare = |a: &VariantContext, b: &VariantContext| {
        order.compare(a, b).unwrap_or_else(|e| {
            failed.replace(Some(e));
            0
        })
    };
    let check = |ch: &mut Channel<T>| match failed.take() {
        Some(e) => Err(header_error(ch, e)),
        None => Ok(()),
    };
    let dirs = clp.tmp_dir.iter().map(JavaString::to_string_lossy);
    let mut sorter =
        SortingCollection::newInstanceFromPaths(codec, compare, limit, dirs).map_err(unmapped)?;
    let ch = &mut *clp.ch;
    let mut progress = Progress::new(ch, CLASS, 100_000, "sorted")?;
    let mut written = 0i32;
    let mut zeroed = 0i32;
    let mut index = 0;
    let mut done = false;
    while !done {
        let mut rows = vec![];
        let mut failure = None;
        for _ in 0..64 {
            let item = (|| {
                if index >= manifest.loci
                    || !manifest
                        .parser
                        .has_next()
                        .map_err(|e| crate::picard::picard_exception::parser_fault(ch, e))?
                {
                    done = true;
                    return Ok(());
                }
                let row = manifest
                    .parser
                    .next_fields()
                    .map_err(|e| crate::picard::picard_exception::parser_fault(ch, e))?;
                let assay = Assay::parse(ch, &manifest.columns, row)?;
                let r = Extended::read(ch, assay)?;
                let k = egt.names.get(&r.assay.name).ok_or_else(|| {
                    error(
                        ch,
                        format!(
                            "Found no record in cluster file for manifest entry '{}'",
                            r.assay.name
                        ),
                    )
                })?;
                let c = &egt.clusters[*k];
                if c.score == 0. {
                    zeroed += 1;
                }
                if !r.failed() {
                    rows.push(AssayCall {
                        r,
                        g: g.record(ch, index as usize)?,
                        c,
                    });
                }
                index += 1;
                Ok(())
            })();
            if let Err(e) = item {
                failure = Some(e);
                break;
            }
            if done {
                break;
            }
        }
        if !rows.is_empty() {
            let strings = format_calls(ch, &rows)?;
            for (row, values) in rows.into_iter().zip(strings.as_chunks::<32>().0) {
                let v = variant(ch, sample, row, values, strict, &mut progress)?;
                written += 1;
                let result = sorter.add(v);
                check(ch)?;
                result
                    .map_err(|e| spill(ch, &e, SpillCodec::Vcf).unwrap_or_else(|| unmapped(e)))?;
            }
        }
        if let Some(e) = failure {
            return Err(e);
        }
    }
    let descriptor = manifest.tag("Descriptor File Name").unwrap_or("null");
    for (n, msg) in [
        (written, " Variants were written to file"),
        (g.snps, " Variants in the GTC file"),
        (zeroed, " Assays were zeroed out in the EGT file"),
        (
            manifest.loci,
            &format!(" Variants on the {descriptor} genotyping array manifest file"),
        ),
    ] {
        runtime::log(
            ch,
            CLASS,
            Level::Info,
            None,
            &[Value::Int(n), Value::str(msg)],
        )?;
    }
    let rate = f64::from(g.calls) / f64::from(g.snps.wrapping_sub(zeroed));
    meta(
        &mut header,
        "gtcCallRate",
        runtime::to_string(ch, &Value::double(rate))?.to_string_lossy(),
    )?;
    meta(
        &mut header,
        "gtcCallRateDetail",
        "The gtcCallRate is the Call Rate reported in the Illumina GTC file, corrected for the presence of Zeroed-Out SNPs",
    )?;
    let mut writer = Writer::open(ch, &out, args.compression_level, Some(dict), |_| Ok(header))?;
    let result = (|| {
        let iter = sorter.iterator();
        check(ch)?;
        for record in
            iter.map_err(|e| spill(ch, &e, SpillCodec::Vcf).unwrap_or_else(|| unmapped(e)))?
        {
            check(ch)?;
            let mut v = record.map_err(unmapped)?;
            if v.getAlternateAlleles().len() > 1 {
                let mut b = VariantContextBuilder::fromVariant(&v);
                b.filter("TRIALLELIC").map_err(unmapped)?;
                v = b.make().map_err(unmapped)?;
            }
            writer.add(ch, v, false)?;
        }
        Ok(())
    })();
    writer.finish(ch, result)?;
    sorter.cleanup();
    Ok(())
}
