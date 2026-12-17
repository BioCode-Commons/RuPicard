//! Port of `picard/arrays/VcfToAdpc.java` (owner: T32B).

use super::illumina::illumina_adpc_file_writer as adpc;
use crate::{
    helpers::{
        hts_records::field,
        hts_vcf::{file, read_error, unmapped},
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        picard_exception::picard_exception,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{Genotype, VariantContext},
    vcf::{VCFFileReader, VCFReader},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Level, Number},
};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
};

const CLASS: &str = "picard.arrays.VcfToAdpc";
#[derive(Default)]
pub struct VcfToAdpc;

fn create<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<File, Fault> {
    File::create(path.to_string_lossy()).map_err(|_| bytes::stream_open_error(ch, path, true))
}

fn write_error(e: io::Error) -> Fault {
    Fault::Internal(format!("ADPC write: {e}"))
}

fn info<T: Transport>(
    ch: &mut Channel<T>,
    vc: &VariantContext,
    key: &str,
) -> Result<String, Fault> {
    vc.getAttribute(key)
        .map(ToString::to_string)
        .ok_or_else(|| {
            picard_exception(
                ch,
                &JavaString::of(&format!(
                    "Unable to find attribute {key} in VCF.  Is this an Arrays VCF file?"
                )),
            )
        })
}

fn float<T: Transport>(ch: &mut Channel<T>, s: &str) -> Result<f32, Fault> {
    if s.bytes()
        .all(|b| matches!(b, b'0'..=b'9' | b'.' | b'-' | b'+' | b'e' | b'E'))
        && let Ok(f) = s.parse()
    {
        return Ok(f);
    }
    match runtime::parse_number(ch, Number::Float, &JavaString::of(s))? {
        Value::Float(bits) => Ok(f32::from_bits(bits)),
        _ => Err(Fault::Internal("Float parse returned wrong type".into())),
    }
}

fn norm<T: Transport>(ch: &mut Channel<T>, gt: &Genotype, key: &str) -> Result<f32, Fault> {
    match gt.getAnyAttribute(key).map(|v| v.to_string()).as_deref() {
        None | Some("?") => Ok(f32::NAN),
        Some(value) => float(ch, value),
    }
}

fn raw<T: Transport>(ch: &mut Channel<T>, gt: &Genotype, key: &str) -> Result<u16, Fault> {
    let Some(value) = gt.getAnyAttribute(key) else {
        return Err(picard_exception(
            ch,
            &JavaString::of(&format!(
                "Unable to find attribute {key} in VCF Genotype field.  Is this an Arrays VCF file?"
            )),
        ));
    };
    let text = value.to_string();
    let n = match text.parse::<i32>() {
        Ok(n) => n,
        Err(_) => match runtime::parse_number(ch, Number::Integer, &JavaString::of(&text))? {
            Value::Int(n) => n,
            _ => return Err(Fault::Internal("Integer parse returned wrong type".into())),
        },
    };
    let args = [Value::str(key), Value::Int(n)];
    if n < 0 {
        let msg = runtime::format(
            ch,
            "Value for key %s (%d) is <= 0!  Invalid value for unsigned int",
            &args,
        )?;
        return Err(picard_exception(ch, &msg));
    }
    if n > 65535 {
        let msg = runtime::format(
            ch,
            "Value for key %s (%d) is > 65535 (truncating it)",
            &args,
        )?;
        runtime::log(ch, CLASS, Level::Warning, None, &[Value::Str(msg)])?;
        return Ok(65535);
    }
    Ok(n as u16)
}

fn call<T: Transport>(
    ch: &mut Channel<T>,
    vc: &VariantContext,
    gt: &Genotype,
) -> Result<u16, Fault> {
    if !gt.isCalled() {
        return Ok(3);
    }
    let a = info(ch, vc, "ALLELE_A")?;
    let b = info(ch, vc, "ALLELE_B")?;
    let alleles = gt.getAlleles();
    if alleles.len() != 2 {
        let context = vc.toString().map_err(unmapped)?;
        let list = alleles
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ");
        return Err(picard_exception(
            ch,
            &JavaString::of(&format!(
                "Unexpected number of called alleles in variant context {context} found alleles: [{list}]"
            )),
        ));
    }
    let mut count = 0;
    for allele in alleles {
        if allele.basesMatchString(a.trim_end_matches('*')) {
            continue;
        }
        if allele.basesMatchString(b.trim_end_matches('*')) {
            count += 1;
            continue;
        }
        let context = vc.toString().map_err(unmapped)?;
        return Err(picard_exception(
            ch,
            &JavaString::of(&format!(
                "Error matching called alleles to Illumina alleles.  Context: {context}"
            )),
        ));
    }
    Ok(count)
}

fn convert<T: Transport>(
    ch: &mut Channel<T>,
    inputs: &[JavaString],
    output: &JavaString,
    samples: &JavaString,
    markers: &JavaString,
) -> Result<(), Fault> {
    let mut names = vec![];
    let mut loci = None;
    let mut out = BufWriter::new(create(ch, output)?);
    out.write_all(adpc::HEADER).map_err(write_error)?;
    for input in inputs {
        let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
            .map_err(|e| read_error(ch, input, e))?;
        let header = reader.getFileHeader().getGenotypeSamples().to_vec();
        for (index, name) in header.into_iter().enumerate() {
            let path = runtime::file_absolute_path(ch, input)?.to_string_lossy();
            runtime::log(
                ch,
                CLASS,
                Level::Info,
                None,
                &[Value::str(&format!(
                    "Processing sample: {name} from VCF: {path}"
                ))],
            )?;
            names.push(name);
            let mut count = 0i32;
            for record in reader.iterator().map_err(|e| read_error(ch, input, e))? {
                let vc = record.map_err(|e| read_error(ch, input, e))?;
                let score = info(ch, &vc, "GC_SCORE")?;
                let gc = float(ch, &score)?;
                let gt = vc
                    .getGenotypeByIndex(index as i32)
                    .map_err(unmapped)?
                    .ok_or_else(|| Fault::Internal("sample missing from ADPC record".into()))?;
                let genotype = call(ch, &vc, gt)?;
                let raw = [raw(ch, gt, "X")?, raw(ch, gt, "Y")?];
                let values = [norm(ch, gt, "NORMX")?, norm(ch, gt, "NORMY")?, gc];
                adpc::write(&mut out, raw, values, genotype).map_err(write_error)?;
                count = count.wrapping_add(1);
            }
            if count == 0 {
                return Err(picard_exception(
                    ch,
                    &JavaString::of(&format!("Found no records in VCF' {path}'")),
                ));
            }
            if loci.replace(count).is_some_and(|n| n != count) {
                return Err(picard_exception(
                    ch,
                    &JavaString::of("VCFs have differing number of loci"),
                ));
            }
        }
    }
    create(ch, samples)?
        .write_all(names.join("\n").as_bytes())
        .map_err(write_error)?;
    let text = runtime::to_string(ch, &loci.map_or(Value::Null, Value::Int))?;
    create(ch, markers)?
        .write_all(text.to_string_lossy().as_bytes())
        .map_err(write_error)?;
    out.flush().map_err(write_error)
}

impl<T: Transport> Program<T> for VcfToAdpc {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let Value::List(files) = field(clp, CLASS, "VCF")? else {
            return Err(Fault::Internal("missing VCF list".into()));
        };
        let mut inputs = vec![];
        for f in files {
            let Value::File(path) = f else {
                return Err(Fault::Internal("VCF must be a file".into()));
            };
            bytes::assert_file_is_readable(clp.ch, &path)?;
            inputs.push(path);
        }
        let samples = file(clp, CLASS, "SAMPLES_FILE")?;
        let markers = file(clp, CLASS, "NUM_MARKERS_FILE")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        let ch = &mut *clp.ch;
        for path in [&samples, &markers, &output] {
            bytes::assert_file_is_writable(ch, path)?;
        }
        match convert(ch, &inputs, &output, &samples, &markers) {
            Ok(()) => Ok(0),
            Err(Fault::Thrown(e))
                if runtime::token_instanceof(ch, e.id, "java.lang.Exception")? =>
            {
                runtime::log(ch, CLASS, Level::Error, Some(e.id), &[])?;
                Ok(1)
            }
            Err(e) => Err(e),
        }
    }
}
