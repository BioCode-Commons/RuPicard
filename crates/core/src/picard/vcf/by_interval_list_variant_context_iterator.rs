//! Port of `picard/vcf/ByIntervalListVariantContextIterator.java` (owner: U-VCFUTIL).

use crate::helpers::hts_vcf::{read_error, unmapped};
use ruhtsjdk::htsjdk::{
    samtools::util::{Interval, IntervalList},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};

/// Advance through the uniqued intervals. A variant spanning a gap is
/// suppressed if it also overlapped the preceding query. Queue one record
/// so that an error advancing occurs before the caller sees that record.
pub(crate) fn for_each<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    intervals: &IntervalList,
    mut visit: impl FnMut(&mut Channel<T>, VariantContext) -> Result<(), Fault>,
) -> Result<(), Fault> {
    let mut reader =
        VCFFileReader::new(path.to_string_lossy()).map_err(|e| read_error(ch, path, e))?;
    let intervals = intervals.uniqued().map_err(unmapped)?;
    let mut previous: Option<&Interval> = None;
    let mut pending = None;
    for it in intervals.iterator() {
        let name = it.getContig().ok_or_else(|| unmapped("no contig"))?;
        let query = reader
            .query(name, it.getStart(), it.getEnd())
            .map_err(|e| read_error(ch, path, e))?;
        for record in query {
            let v = record.map_err(|e| read_error(ch, path, e))?;
            if previous.is_some_and(|p| {
                p.getContig() == Some(v.getContig())
                    && v.getStart() <= p.getEnd()
                    && v.getEnd() >= p.getStart()
            }) {
                continue;
            }
            if let Some(record) = pending.replace(v) {
                visit(ch, record)?;
            }
        }
        previous = Some(it);
    }
    if let Some(record) = pending {
        visit(ch, record)?;
    }
    Ok(())
}
