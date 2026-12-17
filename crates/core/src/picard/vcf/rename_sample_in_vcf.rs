//! Port of `picard/vcf/RenameSampleInVcf.java` (owner: T05).

use ruhtsjdk::htsjdk::variant::vcf::{VCFFileReader, VCFHeader, VCFReader};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::bytes;

use crate::helpers::hts_vcf::{self, file, read_error, unmapped};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::throwable;

const CLASS: &str = "picard.vcf.RenameSampleInVcf";

#[derive(Default)]
pub struct RenameSampleInVcf;

impl<T: Transport> Program<T> for RenameSampleInVcf {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
            .map_err(|e| read_error(clp.ch, &input, e))?;
        let header = reader.getFileHeader();
        let samples = header.getGenotypeSamples();
        if samples.len() > 1 {
            return Err(throwable(
                clp.ch,
                "java.lang.IllegalArgumentException",
                Some(&JavaString::of("Input VCF must be single-sample.")),
                None,
            ));
        }
        let carrier = Target::Object(clp.carrier);
        match arguments::field_get(clp.ch, carrier, CLASS, "OLD_SAMPLE_NAME")? {
            Value::Null => (),
            Value::Str(old) => {
                // Stock consults element zero only with OLD_SAMPLE_NAME.
                let Some(actual) = samples.first() else {
                    return Err(throwable(
                        clp.ch,
                        "java.lang.IndexOutOfBoundsException",
                        Some(&JavaString::of("Index 0 out of bounds for length 0")),
                        None,
                    ));
                };
                if !old.eq_str(actual) {
                    let msg = JavaString::of(&format!(
                        "Input VCF did not contain expected sample. Contained: {actual}"
                    ));
                    return Err(throwable(
                        clp.ch,
                        "java.lang.IllegalArgumentException",
                        Some(&msg),
                        None,
                    ));
                }
            }
            v => return Err(Fault::Internal(format!("OLD_SAMPLE_NAME is {v:?}"))),
        }
        let Value::Str(new) = arguments::field_get(clp.ch, carrier, CLASS, "NEW_SAMPLE_NAME")?
        else {
            return Err(Fault::Internal("NEW_SAMPLE_NAME missing".into()));
        };
        let renamed = VCFHeader::fromMetaDataAndSamples(
            header.getMetaDataInInputOrder(),
            vec![new.to_string_lossy()],
        )
        .map_err(unmapped)?;
        renamed.getSequenceDictionary().map_err(unmapped)?;
        let mut out = hts_vcf::output(&output)?;
        let result = (|| {
            hts_vcf::write_header(&mut out, &renamed)?;
            // Only the header changes. Preserve lazy genotype bytes.
            let mut it = reader
                .iterator()
                .map_err(|e| read_error(clp.ch, &input, e))?;
            hts_vcf::records(clp.ch, &input, &mut it, &renamed, &mut out, None, Ok)
        })();
        out.finish(clp.ch, result)?;
        reader.close().map_err(|e| read_error(clp.ch, &input, e))?;
        Ok(0)
    }
}
