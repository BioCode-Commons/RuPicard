//! Port of `picard/vcf/VcfUtils.java` (owner: U-VCFUTIL).

use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::util::IOUtil,
    variant::{
        variantcontext::{Allele, VariantContext},
        vcf::VCFFileReader,
    },
};
use std::{path::Path, sync::Arc};

pub struct VcfUtils;

#[allow(non_snake_case)]
impl VcfUtils {
    pub fn isVariantFile(file: Option<&Path>) -> NativeResult<bool> {
        let file = file.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"java.io.File.getName()\" because \"file\" is null",
            )
        })?;
        let raw = file.to_string_lossy();
        let name = raw.trim_end_matches('/').rsplit('/').next().unwrap_or("");
        Ok(name.ends_with(IOUtil::VCF_FILE_EXTENSION)
            || name.ends_with(IOUtil::COMPRESSED_VCF_FILE_EXTENSION)
            || name.ends_with(IOUtil::BCF_FILE_EXTENSION))
    }
}

// Equivalence: EQP-PLAIN-CALLS
/// The FORMAT and sample columns of a record of VCF text with genotypes like `0/1`, `2|0` or `./.`
/// and no other field.
pub(super) struct PlainCalls(Arc<String>);
impl PlainCalls {
    const KEY: &str = "GT";

    /// None if somebody has decoded the genotypes already, or if they need the decoder, which also
    /// reports what is wrong with them.
    pub(super) fn of(ctx: &VariantContext) -> Option<Self> {
        let alleles = ctx.getAlleles();
        let text = ctx.getGenotypes().getUnparsedGenotypeData::<String>()?;
        let (calls, rest) = text.strip_prefix(Self::KEY)?.as_bytes().as_chunks::<4>();
        let is_allele = |b: u8| b == b'.' || usize::from(b.wrapping_sub(b'0')) < alleles.len();
        (alleles.len() <= 10
            && !alleles.iter().any(Allele::isNoCall)
            && rest.is_empty()
            && calls.len() == ctx.getNSamples() as usize
            && calls.iter().all(|&[tab, first, separator, second]| {
                tab == b'\t'
                    && matches!(separator, b'/' | b'|')
                    && is_allele(first)
                    && is_allele(second)
            }))
        .then_some(Self(text))
    }

    pub(super) fn text(&self) -> Arc<String> {
        Arc::clone(&self.0)
    }

    /// Each genotype behind a tab
    fn calls(&self) -> impl Iterator<Item = &str> {
        let mut rest = &self.0[Self::KEY.len()..];
        std::iter::from_fn(move || {
            let (call, more) = rest.split_at_checked(4)?;
            rest = more;
            Some(call)
        })
    }

    /// Whether `isCalled() && !isHomRef()` is true for a genotype
    pub(super) fn has_variant(&self) -> bool {
        self.calls()
            .any(|call| !matches!(&call[1..], "./." | ".|." | "0/0" | "0|0"))
    }

    /// The columns with this filter, which is not empty, for each genotype
    pub(super) fn with_filter(&self, filter: &str) -> String {
        let samples = self.0.len() / 4;
        let mut text = String::with_capacity(self.0.len() + (samples + 1) * (filter.len() + 3));
        text.push_str("GT:FT");
        for call in self.calls() {
            text.push_str(call);
            text.push(':');
            text.push_str(filter);
        }
        text
    }
}

/// Share the command reader's initial compressed-header checks with callers outside vcf.
pub(crate) fn open_variant_reader(file: &Path, require_index: bool) -> NativeResult<VCFFileReader> {
    super::vcf_format_converter::open_variant_reader(file, require_index)
}
