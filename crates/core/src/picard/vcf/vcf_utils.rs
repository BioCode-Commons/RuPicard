//! Port of `picard/vcf/VcfUtils.java` (owner: U-VCFUTIL).

use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{samtools::util::IOUtil, variant::vcf::VCFFileReader};
use std::path::Path;

pub struct VcfUtils;

#[allow(non_snake_case)]
impl VcfUtils {
    pub fn isVariantFile(file: Option<&Path>) -> NativeResult<bool> {
        let file=file.ok_or("java.lang.NullPointerException: Cannot invoke \"java.io.File.getName()\" because \"file\" is null")?;
        let raw = file.to_string_lossy();
        let name = raw.trim_end_matches('/').rsplit('/').next().unwrap_or("");
        Ok(name.ends_with(IOUtil::VCF_FILE_EXTENSION)
            || name.ends_with(IOUtil::COMPRESSED_VCF_FILE_EXTENSION)
            || name.ends_with(IOUtil::BCF_FILE_EXTENSION))
    }
}

/// Share the command reader's initial compressed-header checks with callers outside vcf.
pub(crate) fn open_variant_reader(file: &Path, require_index: bool) -> NativeResult<VCFFileReader> {
    super::vcf_format_converter::open_variant_reader(file, require_index)
}
