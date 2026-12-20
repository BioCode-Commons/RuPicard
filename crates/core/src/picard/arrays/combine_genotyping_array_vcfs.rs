//! Port of `picard/arrays/CombineGenotypingArrayVcfs.java` (owner: T32B).

use crate::{
    helpers::{
        hts_arrays::Writer,
        hts_records::{common, exception},
        hts_vcf::{file, read_error, unmapped},
        hts_vcf2::{Progress, header_error, inputs},
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        picard_exception::picard_exception,
    },
};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{
        GenotypesContext, VariantContext, VariantContextBuilder, VariantContextUtils,
    },
    vcf::{VCFFileReader, VCFHeader, VCFReader, VCFUtils},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};

const CLASS: &str = "picard.arrays.CombineGenotypingArrayVcfs";

#[derive(Default)]
pub struct CombineGenotypingArrayVcfs;

const SAMPLE_SPECIFIC: &[&str] = &[
    "pipelineVersion",
    "analysisVersionNumber",
    "autocallDate",
    "autocallGender",
    "chipWellBarcode",
    "expectedGender",
    "fingerprintGender",
    "gtcCallRate",
    "imagingDate",
    "p95Green",
    "p95Red",
    "sampleAlias",
    "scannerName",
    "Biotin(Bgnd)",
    "Biotin(High)",
    "DNP(Bgnd)",
    "DNP(High)",
    "Extension(A)",
    "Extension(C)",
    "Extension(G)",
    "Extension(T)",
    "Hyb(High)",
    "Hyb(Low)",
    "Hyb(Medium)",
    "NP(A)",
    "NP(C)",
    "NP(G)",
    "NP(T)",
    "NSB(Bgnd)Blue",
    "NSB(Bgnd)Green",
    "NSB(Bgnd)Purple",
    "NSB(Bgnd)Red",
    "Restore",
    "String(MM)",
    "String(PM)",
    "TargetRemoval",
    "fileDate",
];

/// CGAV admits only one INPUT. This still decodes FORMAT data, adds the
/// genotypes to a fresh collection and recalculates AC, AF and AN.
fn merge<T: Transport>(ch: &mut Channel<T>, vc: VariantContext) -> Result<VariantContext, Fault> {
    let genotypes = GenotypesContext::copy(vc.getGenotypes()).map_err(unmapped)?;
    let mut b = VariantContextBuilder::fromVariant(&vc);
    b.genotypes(genotypes);
    if vc.hasAttribute("DP") {
        let depth = vc.getAttributeAsInt("DP", 0).map_err(unmapped)?;
        if depth > 0 {
            // firstAttributes.put targets CommonInfo.getAttributes(),
            // an unmodifiable view even when DP was already present.
            return Err(exception(
                ch,
                "java.lang.UnsupportedOperationException",
                None,
            ));
        }
    }
    VariantContextUtils::calculateChromosomeCountsForBuilder(&mut b, false).map_err(unmapped)?;
    b.make().map_err(unmapped)
}

impl<T: Transport> Program<T> for CombineGenotypingArrayVcfs {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = common(clp)?;
        let paths = inputs(clp, CLASS)?;
        let [input] = paths.as_slice() else {
            return Err(Fault::Internal("expected one array VCF".into()));
        };
        let output = file(clp, CLASS, "OUTPUT")?;
        let ch = &mut *clp.ch;
        let mut progress = Progress::new(ch, CLASS, 10000, "Processed")?;
        runtime::log(
            ch,
            CLASS,
            runtime::Level::Info,
            None,
            &[Value::str("Checking inputs.")],
        )?;
        bytes::assert_file_is_readable(ch, input)?;
        bytes::assert_file_is_writable(ch, &output)?;
        let dict = VCFFileReader::getSequenceDictionary(input.to_string_lossy())
            .map_err(|e| read_error(ch, input, e))?;
        let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
            .map_err(|e| read_error(ch, input, e))?;
        let mut header = reader.getFileHeader().clone();
        let samples = header.getSampleNamesInOrder().unwrap_or_default().to_vec();
        let iter = reader.iterator().map_err(|e| read_error(ch, input, e))?;
        if opts.create_index && dict.is_none() {
            return Err(picard_exception(
                ch,
                &JavaString::of(
                    "A sequence dictionary must be available (either through the input file or by setting it explicitly) when creating indexed output.",
                ),
            ));
        }
        let mut writer = Writer::open(ch, &output, opts.compression_level, dict, |ch| {
            let mut metadata =
                VCFUtils::smartMergeHeaders(std::slice::from_mut(&mut header), false)
                    .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
            metadata.retain(|line| !SAMPLE_SPECIFIC.contains(&line.getKey()));
            VCFHeader::fromMetaDataAndSamples(metadata, samples).map_err(|e| header_error(ch, e))
        })?;
        let result = (|| {
            for row in iter {
                let row = row.map_err(|e| read_error(ch, input, e))?;
                progress.advance(ch, 1, row.getContig(), row.getStart())?;
                let vc = merge(ch, row)?;
                writer.add(ch, vc, progress.remaining() == 1)?;
            }
            Ok(())
        })();
        writer.finish(ch, result)?;
        Ok(0)
    }
}
