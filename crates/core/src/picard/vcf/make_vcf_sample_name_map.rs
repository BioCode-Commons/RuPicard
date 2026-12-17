//! Port of `picard/vcf/MakeVcfSampleNameMap.java` (owner: T05).

use crate::helpers::{hts_records, hts_vcf};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::{picard_exception, picard_exception_from};
use ruhtsjdk::htsjdk::variant::vcf::{VCFFileReader, VCFReader};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::functions::{History, Key, orders};
use rupicard_spi::{bytes, runtime};
use std::{collections::BTreeMap, fs::File, io::Write};

const CLASS: &str = "picard.vcf.MakeVcfSampleNameMap";
#[derive(Default)]
pub struct MakeVcfSampleNameMap;

impl<T: Transport> Program<T> for MakeVcfSampleNameMap {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let output = hts_vcf::file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let Value::List(inputs) = hts_records::field(clp, CLASS, "INPUT")? else {
            return Err(Fault::Internal("missing INPUT".into()));
        };
        let mut seen = BTreeMap::new();
        let mut samples = BTreeMap::new();
        let mut history = History::new();
        let paths = history.map(Some(inputs.len() as i32));
        for input in &inputs {
            let Value::Str(input) = input else {
                return Err(Fault::Internal("non-string INPUT".into()));
            };
            let path = input.to_string_lossy();
            // With plain .vcf and no required index this opens the same Tribble
            // VCFCodec reader. Never request its record iterator.
            let mut reader = match VCFFileReader::withRequirement(&path, false) {
                Ok(r) => r,
                Err(e) => {
                    let error = hts_vcf::read_error(clp.ch, input, e);
                    if let Fault::Thrown(ref cause) = error
                        && runtime::token_instanceof(
                            clp.ch,
                            cause.id,
                            "htsjdk.tribble.TribbleException",
                        )?
                    {
                        let mut msg = JavaString::of("Failed to create reader from ");
                        msg.0.extend(
                            runtime::hts_path_uri_string(clp.ch, input)?
                                .ok_or_else(|| Fault::Internal("missing input URI".into()))?
                                .0,
                        );
                        return Err(picard_exception_from(clp.ch, &msg, cause));
                    }
                    return Err(error);
                }
            };
            let names = reader.getFileHeader().getGenotypeSamples().to_vec();
            reader.close().map_err(hts_vcf::unmapped)?;
            let [sample] = names.as_slice() else {
                let msg = JavaString::of(&format!(
                    "Input: {path} was expected to contain a single sample but actually contained {} samples.",
                    runtime::to_string(clp.ch, &Value::Int(names.len() as i32))?
                ));
                return Err(picard_exception(clp.ch, &msg));
            };
            let k = history.key(Key::Value(Value::Str(input.clone())));
            history.put(paths, k);
            samples.insert(input, sample.clone());
            if let Some(previous) = seen.insert(sample.clone(), input) {
                runtime::log(
                    clp.ch,
                    CLASS,
                    runtime::Level::Warning,
                    None,
                    &[Value::str(&format!(
                        "Duplicate sample: {sample}. Sample was found in both {previous} and in {input}"
                    ))],
                )?;
            }
        }
        // Only the path map is traversed. Include repeated puts and the
        // original argument count, even when a path occurs more than once.
        history.ask(paths);
        let caps = hts_records::order_caps(clp.ch)?;
        let order = orders(clp.ch, &caps, &[history])?;
        let mut file = match File::create(output.to_string_lossy()) {
            Ok(f) => f,
            Err(e) => {
                return match bytes::write_text(clp.ch, bytes::Write::Lines, &output, &[]) {
                    Err(Fault::Thrown(cause))
                        if runtime::token_instanceof(clp.ch, cause.id, "java.io.IOException")? =>
                    {
                        Err(picard_exception_from(
                            clp.ch,
                            &JavaString::of("Error while writing output"),
                            &cause,
                        ))
                    }
                    Err(f) => Err(f),
                    Ok(()) => Err(hts_vcf::unmapped(e)),
                };
            }
        };
        for &i in &order[0][0] {
            let Value::Str(path) = &inputs[i as usize] else {
                return Err(Fault::Internal("non-string VCF path".into()));
            };
            writeln!(file, "{path}\t{}", samples[path]).map_err(hts_vcf::unmapped)?;
        }
        Ok(0)
    }
}
