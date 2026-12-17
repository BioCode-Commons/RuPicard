//! Port of `picard/vcf/UpdateVcfSequenceDictionary.java` (owner: T05).

use crate::helpers::{
    hts_vcf::{self, file, read_error, unmapped},
    hts_vcf2,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::variant::{
    utils::SAMSequenceDictionaryExtractor,
    vcf::{VCFFileReader, VCFReader},
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::bytes;

const CLASS: &str = "picard.vcf.UpdateVcfSequenceDictionary";
#[derive(Default)]
pub struct UpdateVcfSequenceDictionary;
impl<T: Transport> Program<T> for UpdateVcfSequenceDictionary {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let source = file(clp, CLASS, "SEQUENCE_DICTIONARY")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let dict = SAMSequenceDictionaryExtractor::extractDictionary(source.to_string_lossy())
            .map_err(|e| read_error(clp.ch, &source, e))?;
        let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
            .map_err(|e| read_error(clp.ch, &input, e))?;
        let mut header = reader.getFileHeader().clone();
        let mut out = hts_vcf2::output(clp.ch, &output)?;
        let result = (|| {
            // VCFHeader.setSequenceDictionary runs after build has opened OUTPUT.
            let Some(dict) = dict else {
                let msg = JavaString::of(
                    r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.getSequences()" because "dictionary" is null"#,
                );
                return Err(throwable(
                    clp.ch,
                    "java.lang.NullPointerException",
                    Some(&msg),
                    None,
                ));
            };
            header.setSequenceDictionary(&dict).map_err(unmapped)?;
            hts_vcf::write_header(&mut out, &header)?;
            let progress = hts_vcf::Progress::new(clp.ch, CLASS, 10000)?;
            let mut it = reader
                .iterator()
                .map_err(|e| read_error(clp.ch, &input, e))?;
            hts_vcf2::records(clp.ch, &input, &mut it, &header, &mut out, Some(progress))?;
            drop(it);
            reader.close().map_err(|e| read_error(clp.ch, &input, e))
        })();
        out.finish(clp.ch, result)?;
        Ok(0)
    }
}
