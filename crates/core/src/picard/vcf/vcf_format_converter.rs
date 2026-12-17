//! Port of `picard/vcf/VcfFormatConverter.java` (owner: T05).

use ruhtsjdk::htsjdk::variant::vcf::VCFHeader;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::bytes;

use crate::helpers::hts_vcf::{self, Progress, file, read_error, unmapped};
use crate::helpers::{hts_records, hts_vcfindex};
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
        let opts = hts_records::common(clp)?;
        let dict = header.getSequenceDictionary().map_err(unmapped)?;
        if opts.create_index && dict.is_none() {
            return Err(hts_records::exception(
                clp.ch, "picard.PicardException",
                Some("A sequence dictionary must be available in the input file when creating indexed output.".into()),
            ));
        }
        let mut out = hts_vcfindex::writer(clp.ch, &output, &opts, dict)?;
        let result = (|| {
            out.header(clp.ch, &header)?;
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
