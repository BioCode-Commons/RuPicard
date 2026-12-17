//! Port of `picard/vcf/VcfFormatConverter.java` (owner: T05).

use ruhtsjdk::htsjdk::variant::vcf::VCFHeader;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::bytes;

use crate::helpers::hts_vcf::{self, Progress, file, read_error, unmapped};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.vcf.VcfFormatConverter";

#[derive(Default)]
pub struct VcfFormatConverter;

impl<T: Transport> Program<T> for VcfFormatConverter {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let progress = Progress::new(clp.ch, CLASS, 10_000)?;
        let input = file(clp, CLASS, "INPUT")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let Value::Bool(require) =
            arguments::field_get(clp.ch, Target::Object(clp.carrier), CLASS, "REQUIRE_INDEX")?
        else {
            return Err(Fault::Internal("REQUIRE_INDEX missing".into()));
        };
        let mut reader = hts_vcf::input(clp, &input, require, false)?;
        let header = VCFHeader::copy(
            reader
                .getHeader()
                .ok_or_else(|| Fault::Internal("missing VCF header".into()))?,
        );
        // CREATE_INDEX=false is required by the route, independently of
        // whether a Tribble index was required beside the input.
        header.getSequenceDictionary().map_err(unmapped)?;
        let mut out = hts_vcf::output(&output)?;
        let result = (|| {
            hts_vcf::write_header(&mut out, &header)?;
            let mut it = reader
                .iterator()
                .map_err(|e| read_error(clp.ch, &input, e))?;
            hts_vcf::ordered_records(
                clp.ch,
                &input,
                &mut it,
                &header,
                &mut out,
                Some(progress),
                Ok,
            )?;
            it.close();
            drop(it);
            reader.close().map_err(|e| read_error(clp.ch, &input, e))
        })();
        out.finish(clp.ch, result).map(|()| 0)
    }
}
