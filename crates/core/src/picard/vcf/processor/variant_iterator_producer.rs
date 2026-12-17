//! Port of `picard/vcf/processor/VariantIteratorProducer.java` (owner: T27).

use crate::helpers::hts_vcf::{read_error, unmapped};
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary,
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};

pub(crate) fn open<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<VCFFileReader, Fault> {
    VCFFileReader::new(path.to_string_lossy()).map_err(|e| read_error(ch, path, e))
}

// VcfPathSegmentGenerator.ByWholeContig reads and closes a separate header
// before the accumulator loads its own inputs.
pub(crate) fn dictionary<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<SAMSequenceDictionary, Fault> {
    let mut reader = open(ch, path)?;
    let dict = reader
        .getFileHeader()
        .getSequenceDictionary()
        .map_err(unmapped)?;
    reader.close().map_err(|e| read_error(ch, path, e))?;
    // Observed on the indexed no-contig case, before opening the PED.
    dict.ok_or_else(|| crate::helpers::hts_records::exception(
        ch, "java.lang.NullPointerException",
        Some(r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.getSequences()" because "dict" is null"#.into()),
    ))
}

/// One worker, one file, no interval restriction. Query in dictionary
/// order. A wide variant belongs only to its first 100 Mb segment.
pub(crate) fn visit<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    dict: &SAMSequenceDictionary,
    mut accept: impl FnMut(&mut Channel<T>, &VariantContext) -> Result<(), Fault>,
) -> Result<(), Fault> {
    let result = (|| {
        let mut reader = None;
        for seq in dict.getSequences() {
            let chrom = seq
                .getSequenceName()
                .ok_or_else(|| Fault::Internal("missing sequence name".into()))?;
            let length = seq.getSequenceLength();
            for start in (1..=length).step_by(100_000_000) {
                let end = length.min(start.saturating_add(99_999_999));
                let input = match &mut reader {
                    Some(r) => r,
                    None => reader.insert(open(ch, path)?),
                };
                let mut cursor = input
                    .query(chrom, start, end)
                    .map_err(|e| read_error(ch, path, e))?;
                for row in &mut cursor {
                    let vc = row.map_err(|e| read_error(ch, path, e))?;
                    if vc.getStart() >= start || start == 1 {
                        accept(ch, &vc)?;
                    }
                }
                cursor.close();
            }
        }
        Ok(())
    })();
    // Worker.run logs the original exception. awaitCompletion throws the
    // list wrapper only after the single worker has finished.
    match result {
        Err(Fault::Thrown(child)) => {
            use rupicard_boundary::value::Value;
            use rupicard_spi::runtime::{self, Arguments, Level};
            const WORKER: &str =
                "picard.vcf.processor.VariantAccumulatorExecutor$MultiThreadedChunkBased";
            runtime::log(
                ch,
                WORKER,
                Level::Error,
                Some(child.id),
                &[Value::Str(JavaString::of(
                    "Unexpected exception encountered in child thread.",
                ))],
            )?;
            let t = runtime::new_throwable(
                ch,
                &format!("{WORKER}$MultiException"),
                Arguments::SingleChild(child.id),
            )?;
            Err(Fault::Thrown(t))
        }
        r => r,
    }
}
