//! Port of `picard/arrays/illumina/InfiniumVcfFields.java` (owner: T32A).

use crate::helpers::hts_vcf::unmapped;
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeader, VCFHeaderLineType as Type,
    VCFInfoHeaderLine, VCFStandardHeaderLines,
};
use rupicard_boundary::channel::Fault;
pub(in crate::picard::arrays) const GENOTYPES: [&str; 3] = ["AA", "AB", "BB"];
pub(in crate::picard::arrays) fn add_lines(h: &mut VCFHeader) -> Result<(), Fault> {
    h.addMetaDataLine(
        VCFStandardHeaderLines::getFormatLine("GT")
            .map_err(unmapped)?
            .clone(),
    );
    for id in ["AC", "AF", "AN"] {
        h.addMetaDataLine(
            VCFStandardHeaderLines::getInfoLine(id)
                .map_err(unmapped)?
                .clone(),
        );
    }
    for (id, kind, desc) in [
        ("IGC", Type::Float, "Illumina GenCall Confidence Score"),
        ("X", Type::Integer, "Raw X intensity"),
        ("Y", Type::Integer, "Raw Y intensity"),
        ("NORMX", Type::Float, "Normalized X intensity"),
        ("NORMY", Type::Float, "Normalized Y intensity"),
        ("R", Type::Float, "Normalized R value"),
        ("THETA", Type::Float, "Normalized Theta value"),
        ("BAF", Type::Float, "B Allele Frequency"),
        ("LRR", Type::Float, "Log R Ratio"),
    ] {
        h.addMetaDataLine(VCFFormatHeaderLine::new(id, 1, kind, desc).map_err(unmapped)?);
    }
    for (id, kind, desc) in [
        ("ALLELE_A", Type::String, "A allele"),
        ("ALLELE_B", Type::String, "B allele"),
        ("ILLUMINA_STRAND", Type::String, "Probe strand"),
        ("PROBE_A", Type::String, "Probe base pair sequence"),
        (
            "PROBE_B",
            Type::String,
            "Probe base pair sequence; not missing for strand-ambiguous SNPs",
        ),
        ("BEADSET_ID", Type::Integer, "Bead set ID for normalization"),
        (
            "ILLUMINA_CHR",
            Type::String,
            "Chromosome in Illumina manifest",
        ),
        (
            "ILLUMINA_POS",
            Type::Integer,
            "Position in Illumina manifest",
        ),
        (
            "ILLUMINA_BUILD",
            Type::String,
            "Genome Build in Illumina manifest",
        ),
        ("SOURCE", Type::String, "Probe source"),
        ("GC_SCORE", Type::Float, "Gentrain Score"),
        ("refSNP", Type::String, "dbSNP rsID"),
    ] {
        h.addMetaDataLine(VCFInfoHeaderLine::new(id, 1, kind, desc).map_err(unmapped)?);
    }
    for gt in GENOTYPES {
        h.addMetaDataLine(
            VCFInfoHeaderLine::new(
                &format!("N_{gt}"),
                1,
                Type::Integer,
                &format!("Number of {gt} calls in training set"),
            )
            .map_err(unmapped)?,
        );
        for (prefix, stat) in [("dev", "Standard deviation"), ("mean", "Mean")] {
            for key in ["R", "THETA", "X", "Y"] {
                h.addMetaDataLine(
                    VCFInfoHeaderLine::new(
                        &format!("{prefix}{key}_{gt}"),
                        1,
                        Type::Float,
                        &format!("{stat} of normalized {key} for {gt} cluster"),
                    )
                    .map_err(unmapped)?,
                );
            }
        }
    }
    for (id, desc) in [
        ("DUPE", "Duplicate assays position."),
        ("TRIALLELIC", "Tri-allelic assay."),
        ("FAIL_REF", "Assay failed to map to reference."),
        (
            "ZEROED_OUT_ASSAY",
            "Assay Zeroed out (marked as uncallable) in the Illumina Cluster File",
        ),
    ] {
        h.addMetaDataLine(VCFFilterHeaderLine::new(id, desc).map_err(unmapped)?);
    }
    Ok(())
}
