//! Port of `picard/arrays/MergePedIntoVcf.java` (owner: T32B).

use super::z_call_ped_file::{self as ped, at};
use crate::{
    helpers::{
        hts_arrays::Writer,
        hts_records::{common, field},
        hts_vcf::{file, read_error, unmapped},
        hts_vcf2::Progress,
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        picard_exception::picard_exception,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        Allele, GenotypeBuilder, VariantContext, VariantContextBuilder, VariantContextUtils,
    },
    vcf::{
        VCFEncoder, VCFFileReader, VCFFormatHeaderLine, VCFHeaderLine, VCFHeaderLineType,
        VCFInfoHeaderLine, VCFReader,
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::{collections::BTreeMap, fs::File, io::Read};

const CLASS: &str = "picard.arrays.MergePedIntoVcf";
type Pairs = BTreeMap<String, [String; 2]>;

#[derive(Default)]
pub struct MergePedIntoVcf;

fn thresholds<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<Pairs, Fault> {
    let mut values = Pairs::new();
    // Thresholds use Files.lines (strict UTF-8). The PED and MAP use IOUtil.
    let mut data = Vec::new();
    File::open(path.to_string_lossy())
        .map_err(|_| bytes::stream_open_error(ch, path, false))?
        .read_to_end(&mut data)
        .map_err(unmapped)?;
    let text = std::str::from_utf8(&data)
        .map_err(|e| bytes::utf8_lines_error(ch, &data[e.valid_up_to()..]))?;
    let rows: Vec<_> = text.lines().map(JavaString::of).collect();
    for block in rows.chunks(512) {
        for fields in runtime::split(ch, "\t", 0, block)? {
            let x = at(ch, &fields, 1)?;
            let y = at(ch, &fields, 2)?;
            let pair = match (x.eq_str("NA"), y.eq_str("NA")) {
                (true, true) => [".".into(), ".".into()],
                (false, false) => [x.to_string_lossy(), y.to_string_lossy()],
                _ => {
                    return Err(picard_exception(
                        ch,
                        &JavaString::of("Thresholds should either both exist or both not exist."),
                    ));
                }
            };
            values.insert(fields[0].to_string_lossy(), pair);
        }
    }
    Ok(values)
}

fn change<T: Transport>(
    ch: &mut Channel<T>,
    vc: VariantContext,
    limits: &Pairs,
    calls: &Pairs,
    progress: &mut Progress,
) -> Result<VariantContext, Fault> {
    let mut b = VariantContextBuilder::fromVariant(&vc);
    let id = vc.getID();
    if let Some([x, y]) = limits.get(id) {
        b.attribute("zthresh_X", x.clone())
            .attribute("zthresh_Y", y.clone());
    }
    let old = vc
        .getGenotypeByIndex(0)
        .map_err(unmapped)?
        .ok_or_else(|| Fault::Internal("missing first genotype".into()))?;
    let mut attrs = old.getExtendedAttributes();
    let codes = VCFEncoder::buildAlleleStrings(&vc);
    let pair = calls.get(id).ok_or_else(|| {
        picard_exception(
            ch,
            &JavaString::of(&format!("No zCall alleles found for snp {id}")),
        )
    })?;
    let mut alleles = vec![];
    for code in pair {
        let key = match code.as_str() {
            "0" => {
                alleles.push(Allele::create(".", false).map_err(unmapped)?);
                continue;
            }
            "A" => "ALLELE_A",
            "B" => "ALLELE_B",
            _ => {
                return Err(picard_exception(
                    ch,
                    &JavaString::of(&format!("Illegal allele: {code}")),
                ));
            }
        };
        let bases = vc
            .getAttribute(key)
            .map_or_else(|| "null".into(), ToString::to_string);
        let reference = bases != "*" && bases.contains('*');
        let s = if reference {
            bases.replace('*', " ")
        } else {
            bases
        };
        alleles.push(Allele::create(s.trim(), reference).map_err(unmapped)?);
    }
    let encode = |a: &Allele| codes.get(a).map_or("null", String::as_str);
    let original = format!(
        "{}/{}",
        encode(old.getAllele(0).map_err(unmapped)?),
        encode(old.getAllele(1).map_err(unmapped)?)
    );
    let zcall = format!("{}/{}", encode(&alleles[0]), encode(&alleles[1]));
    attrs.insert("GTA".into(), original.into());
    attrs.insert("GTZ".into(), zcall.into());
    b.genotypeList([GenotypeBuilder::createWithAttributes(
        old.getSampleName()
            .ok_or_else(|| Fault::Internal("missing sample name".into()))?,
        alleles,
        &attrs,
    )]);
    progress.advance(ch, 1, "0", 0)?;
    VariantContextUtils::calculateChromosomeCountsForBuilder(&mut b, false).map_err(unmapped)?;
    b.make().map_err(unmapped)
}

impl<T: Transport> Program<T> for MergePedIntoVcf {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "ORIGINAL_VCF")?;
        let ped = file(clp, CLASS, "PED_FILE")?;
        let map = file(clp, CLASS, "MAP_FILE")?;
        let threshold = file(clp, CLASS, "ZCALL_THRESHOLDS_FILE")?;
        let Value::Str(version) = field(clp, CLASS, "ZCALL_VERSION")? else {
            return Err(Fault::Internal("missing zCall version".into()));
        };
        let output = file(clp, CLASS, "OUTPUT")?;
        let level = common(clp)?.compression_level;
        let ch = &mut *clp.ch;
        let mut progress = Progress::new(ch, CLASS, 10000, "Processed")?;
        for path in [&ped, &map, &threshold] {
            bytes::assert_file_is_readable(ch, path)?;
        }
        bytes::assert_file_is_writable(ch, &output)?;
        let result = (|| {
            let limits = thresholds(ch, &threshold)?;
            let calls = ped::read(ch, &ped, &map)?;
            let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
                .map_err(|e| read_error(ch, &input, e))?;
            let mut header = reader.getFileHeader().clone();
            if header.getGenotypeSamples().len() > 1 {
                return Err(picard_exception(
                    ch,
                    &JavaString::of("MergePedIntoVCF only works with single-sample VCFs."),
                ));
            }
            header.addMetaDataLine(
                VCFHeaderLine::new("zcallVersion", version.to_string_lossy()).map_err(unmapped)?,
            );
            header.addMetaDataLine(
                VCFHeaderLine::new(
                    "zcallThresholds",
                    bytes::file_name(ch, &threshold)?.to_string_lossy(),
                )
                .map_err(unmapped)?,
            );
            for (k, v) in [
                ("zthresh_X", "zCall X threshold"),
                ("zthresh_Y", "zCall Y threshold"),
            ] {
                header.addMetaDataLine(
                    VCFInfoHeaderLine::new(k, 1, VCFHeaderLineType::Float, v).map_err(unmapped)?,
                );
            }
            for (k, v) in [
                ("GTA", "Illumina Autocall Genotype"),
                ("GTZ", "zCall Genotype"),
            ] {
                header.addMetaDataLine(
                    VCFFormatHeaderLine::new(k, 1, VCFHeaderLineType::String, v)
                        .map_err(unmapped)?,
                );
            }
            let iter = reader.iterator().map_err(|e| read_error(ch, &input, e))?;
            let dict = header.getSequenceDictionary().map_err(unmapped)?;
            let mut writer = Writer::open(ch, &output, level, dict, |_| Ok(header))?;
            let result = (|| {
                for row in iter {
                    let row = row.map_err(|e| read_error(ch, &input, e))?;
                    let vc = change(ch, row, &limits, &calls, &mut progress)?;
                    writer.add(ch, vc, progress.remaining() == 1)?;
                }
                Ok(())
            })();
            writer.finish(ch, result)
        })();
        match result {
            Err(Fault::Thrown(t))
                if runtime::token_instanceof(ch, t.id, "java.lang.Exception")? =>
            {
                runtime::print_stack_trace(ch, t.id)?
            }
            other => other?,
        }
        Ok(0)
    }
}
