//! Port of `picard/fingerprint/ConvertHaplotypeDatabaseToVcf.java` (owner: T25).

use super::haplotype_map::HaplotypeMap;
use crate::helpers::{hts_records::common, hts_vcf::file};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_spi::bytes;

const CLASS: &str = "picard.fingerprint.ConvertHaplotypeDatabaseToVcf";

#[derive(Default)]
pub struct ConvertHaplotypeDatabaseToVcf;

impl<T: Transport> Program<T> for ConvertHaplotypeDatabaseToVcf {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        let reference = clp
            .reference_sequence
            .as_ref()
            .ok_or_else(|| Fault::Internal("missing FASTA reference".into()))?;
        let level = common(clp)?.compression_level;
        let ch = &mut *clp.ch;
        bytes::assert_file_is_readable(ch, &input)?;
        bytes::assert_file_is_writable(ch, &output)?;
        HaplotypeMap::read(ch, &input)?.write_as_vcf(ch, &output, reference, level)?;
        Ok(0)
    }
}
