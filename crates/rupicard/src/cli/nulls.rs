//! The exceptions of Picard 3.5.0 when a command first uses an argument that was set to null.
//!
//! Observed with the original program. A field that is not listed gets the exception of
//! `helpers/arguments.rs`: a file is checked before its use, and a number is unboxed.
use rupicard_core::helpers::exceptions::{error, without_message};
use rupicard_jdk::java::lang::throwable::JavaException;

const NULL: &str = "java.lang.NullPointerException";
const ILLEGAL: &str = "java.lang.IllegalArgumentException";

type Row = (
    &'static str,
    &'static str,
    &'static str,
    Option<&'static str>,
);

/// The exceptions of one command, by the name of the field.
pub fn exceptions(tool: &str) -> impl Iterator<Item = (&'static str, JavaException)> {
    let rows = ROWS.iter().filter(move |(command, ..)| *command == tool);
    rows.map(|(_, field, class, message)| {
        let exception = match message {
            Some(message) => error(class, *message),
            None => without_message(class),
        };
        (*field, exception)
    })
}

#[rustfmt::skip]
const ROWS: &[Row] = &[
    ("AccumulateVariantCallingMetrics", "OUTPUT", NULL, Some(r#"Cannot invoke "java.io.File.getAbsolutePath()" because "this.OUTPUT" is null"#)),
    ("AddOATag", "INPUT", NULL, Some(r#"Cannot invoke "String.length()" because "this.input" is null"#)),
    ("AddOrReplaceReadGroups", "INPUT", ILLEGAL, Some("Cannot check validity of null input.")),
    ("BamToBfq", "ANALYSIS_DIR", NULL, Some(r#"Cannot invoke "java.io.File.getAbsolutePath()" because "this.ANALYSIS_DIR" is null"#)),
    ("BuildBamIndex", "INPUT", NULL, Some(r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "this.INPUT" is null"#)),
    ("CalculateReadGroupChecksum", "INPUT", NULL, Some(r#"Cannot invoke "java.nio.file.Path.getFileName()" because "samPath" is null"#)),
    ("CheckFingerprint", "GENOTYPES", NULL, Some(r#"Cannot invoke "String.length()" because "this.input" is null"#)),
    ("CollectArraysVariantCallingMetrics", "OUTPUT", NULL, Some(r#"Cannot invoke "java.io.File.getAbsolutePath()" because "this.OUTPUT" is null"#)),
    ("CollectDuplicateMetrics", "METRICS_FILE", NULL, None),
    ("CollectHiSeqXPfFailMetrics", "BASECALLS_DIR", NULL, Some(r#"Cannot invoke "java.io.File.getParentFile()" because "basecallDir" is null"#)),
    ("CollectIndependentReplicateMetrics", "BARCODE_BQ", NULL, Some(r#"Cannot invoke "String.length()" because "tag" is null"#)),
    ("CollectIndependentReplicateMetrics", "BARCODE_TAG", NULL, Some(r#"Cannot invoke "String.length()" because "tag" is null"#)),
    ("CollectRrbsMetrics", "METRICS_FILE_PREFIX", NULL, Some(r#"Cannot invoke "String.endsWith(String)" because "this.METRICS_FILE_PREFIX" is null"#)),
    ("CollectSamErrorMetrics", "INPUT", NULL, Some(r#"Cannot invoke "String.length()" because "this.input" is null"#)),
    ("CollectTargetedPcrMetrics", "AMPLICON_INTERVALS", NULL, Some(r#"Cannot invoke "java.nio.file.Path.getFileName()" because "path" is null"#)),
    ("CollectUmiPrevalenceMetrics", "BARCODE_BQ", NULL, Some(r#"Cannot invoke "String.length()" because "tag" is null"#)),
    ("CollectUmiPrevalenceMetrics", "BARCODE_TAG", NULL, Some(r#"Cannot invoke "String.length()" because "tag" is null"#)),
    ("CollectVariantCallingMetrics", "DBSNP", NULL, Some(r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "this.DBSNP" is null"#)),
    ("CollectVariantCallingMetrics", "INPUT", NULL, Some(r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "this.INPUT" is null"#)),
    ("CollectVariantCallingMetrics", "OUTPUT", NULL, Some(r#"Cannot invoke "java.io.File.getAbsolutePath()" because "this.OUTPUT" is null"#)),
    ("DownsampleSam", "OUTPUT", NULL, Some(r#"Cannot invoke "picard.nio.PicardHtsPath.getScheme()" because "this.OUTPUT" is null"#)),
    ("DownsampleSam", "STRATEGY", ILLEGAL, Some("strategy may not be null")),
    ("ExtractFingerprint", "INPUT", NULL, Some(r#"Cannot invoke "String.length()" because "this.input" is null"#)),
    ("FilterSamReads", "FILTER", NULL, Some(r#"Cannot invoke "picard.sam.FilterSamReads$Filter.ordinal()" because "this.FILTER" is null"#)),
    ("FilterSamReads", "INPUT", NULL, Some(r#"Cannot invoke "java.io.File.equals(Object)" because "this.INPUT" is null"#)),
    ("FilterSamReads", "OUTPUT", NULL, Some(r#"Cannot invoke "java.io.File.exists()" because "this.OUTPUT" is null"#)),
    ("FixVcfHeader", "OUTPUT", NULL, Some(r#"Cannot invoke "java.nio.file.Path.toRealPath(java.nio.file.LinkOption[])" because "path" is null"#)),
    ("GtcToVcf", "CLUSTER_FILE", NULL, None),
    ("IntervalListTools", "OUTPUT_VALUE", NULL, Some(r#"Cannot invoke "picard.util.IntervalListTools$Output.output(long, long, java.io.PrintStream)" because "this.OUTPUT_VALUE" is null"#)),
    ("MergeBamAlignment", "PRIMARY_ALIGNMENT_STRATEGY", NULL, Some(r#"Cannot invoke "picard.sam.MergeBamAlignment$PrimaryAlignmentStrategy.newInstance()" because "this.PRIMARY_ALIGNMENT_STRATEGY" is null"#)),
    ("MergeSamFiles", "SORT_ORDER", NULL, Some(r#"Cannot invoke "htsjdk.samtools.SAMFileHeader$SortOrder.name()" because "so" is null"#)),
    ("RenameSampleInVcf", "NEW_SAMPLE_NAME", NULL, Some(r#"Cannot invoke "String.length()" because "str" is null"#)),
    ("RevertSam", "INPUT", NULL, Some(r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "this.INPUT" is null"#)),
    ("RevertSam", "SORT_ORDER", NULL, Some(r#"Cannot invoke "htsjdk.samtools.SAMFileHeader$SortOrder.name()" because "so" is null"#)),
    ("ScatterIntervalsByNs", "OUTPUT_TYPE", NULL, Some(r#"Cannot invoke "picard.util.ScatterIntervalsByNs$OutputType.accepts(String)" because "this.OUTPUT_TYPE" is null"#)),
    ("SortSam", "SORT_ORDER", NULL, Some(r#"Cannot invoke "picard.sam.SortSam$SortOrder.getSortOrder()" because "this.SORT_ORDER" is null"#)),
    ("SplitVcfs", "INDEL_OUTPUT", NULL, Some(r#"Cannot invoke "java.nio.file.Path.toRealPath(java.nio.file.LinkOption[])" because "path" is null"#)),
    ("SplitVcfs", "INPUT", NULL, Some(r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "this.INPUT" is null"#)),
    ("SplitVcfs", "SNP_OUTPUT", NULL, Some(r#"Cannot invoke "java.nio.file.Path.toRealPath(java.nio.file.LinkOption[])" because "path" is null"#)),
    ("ViewSam", "INPUT", NULL, None),
];
