//! Port of `picard/sam/MultiHitAlignedReadIterator.java` (owner: T20).
use super::hits_for_insert::{Hits, select};
use crate::helpers::{hts_records as hts, hts_records2::record_error};
use ruhtsjdk::htsjdk::samtools::{
    Cigar, CigarElement, CigarOperator as Op, SAMRecord as Read, SAMRecordError,
    SAMRecordQueryNameComparator, SAMUtils,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::functions::JavaRandom;

fn restore_hard_clips(r: &mut Read) -> Result<(), SAMRecordError> {
    let mut cigar = r.getCigar()?.getCigarElements().to_vec();
    let clip = |e: &CigarElement| {
        if e.getOperator() == Op::H {
            e.getLength() as usize
        } else {
            0
        }
    };
    let left = cigar.first().map_or(0, clip);
    let right = if cigar.len() > 1 {
        cigar.last().map_or(0, clip)
    } else {
        0
    };
    if left + right == 0 {
        return Ok(());
    }
    let size = left + right + r.getReadBases().unwrap_or_default().len();
    let mut bases = vec![b'N'; size];
    let mut quals = vec![2; size];
    bases[left..size - right].copy_from_slice(r.getReadBases().unwrap_or_default());
    if let Some(q) = r.getBaseQualities() {
        quals[left..left + q.len()].copy_from_slice(q);
    }
    let last = cigar.len() - 1;
    for (i, n) in [(0, left), (last, right)] {
        if n > 0 {
            cigar[i] =
                CigarElement::new(n as i32, Op::S).map_err(SAMRecordError::IllegalArgument)?;
        }
    }
    r.setReadBases(bases);
    r.setBaseQualities(quals);
    r.setCigar(Cigar::fromCigarElements(cigar));
    Ok(())
}

/// Keep one filtered record across groups. The Java iterator also prepares the
/// subsequent group before returning a result to the merger.
pub(super) struct Groups<I> {
    pub source: I,
    pub look: Option<Read>,
    pub gaps: i32,
}

impl<I: Iterator<Item = Result<Read, ruhtsjdk::htsjdk::samtools::SamMergeError>>> Groups<I> {
    fn read<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<Option<Read>, Fault> {
        for item in &mut self.source {
            let r = item.map_err(|e| match e {
                ruhtsjdk::htsjdk::samtools::SamMergeError::Reader(e) => hts::read_error(ch, *e),
                _ => hts::exception(ch, e.className(), e.getMessage()),
            })?;
            if r.getReadUnmappedFlag() {
                continue;
            }
            let cigar = r.getCigar().map_err(|e| record_error(ch, e))?;
            if SAMUtils::cigarMapsNoBasesToRef(cigar) {
                continue;
            }
            if self.gaps != -1
                && cigar
                    .getCigarElements()
                    .iter()
                    .filter(|e| matches!(e.getOperator(), Op::I | Op::D))
                    .count() as i32
                    > self.gaps
            {
                continue;
            }
            return Ok(Some(r));
        }
        Ok(None)
    }
    pub fn next<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rng: &mut JavaRandom,
        mode: &str,
    ) -> Result<Option<Hits>, Fault> {
        loop {
            if self.look.is_none() {
                self.look = self.read(ch)?;
            }
            let Some(first) = &self.look else {
                return Ok(None);
            };
            let name = first.getReadName().unwrap_or_default().to_string();
            let paired = first.getReadPairedFlag();
            let mut ends = [Vec::new(), Vec::new()];
            let mut hits = Hits::default();
            while let Some(mut r) = self.look.take() {
                self.look = self.read(ch)?;
                restore_hard_clips(&mut r).map_err(|e| record_error(ch, e))?;
                if let Some(next) = &self.look
                    && SAMRecordQueryNameComparator::compareReadNames(
                        &name,
                        next.getReadName().unwrap_or_default(),
                    ) > 0
                {
                    let a = r.toString().map_err(|e| record_error(ch, e))?;
                    let b = next.toString().map_err(|e| record_error(ch, e))?;
                    return Err(hts::exception(
                        ch,
                        "java.lang.IllegalStateException",
                        Some(format!(
                            "Underlying iterator is not queryname sorted: {a} > {b}"
                        )),
                    ));
                }
                if r.getReadPairedFlag() != paired {
                    return Err(hts::exception(
                        ch,
                        "picard.PicardException",
                        Some(format!(
                            "Got a mix of paired and unpaired alignments for read {name}"
                        )),
                    ));
                }
                let end = if !paired || r.getFirstOfPairFlag().map_err(|e| record_error(ch, e))? {
                    0
                } else if r.getSecondOfPairFlag().map_err(|e| record_error(ch, e))? {
                    1
                } else {
                    return Err(hts::exception(
                        ch,
                        "picard.PicardException",
                        Some(format!(
                            "Read is marked as pair but neither first or second: {name}"
                        )),
                    ));
                };
                if r.getSupplementaryAlignmentFlag() {
                    hits.extra[end].push(r);
                } else {
                    ends[end].push(r);
                }
                if self.look.as_ref().and_then(Read::getReadName) != Some(&name) {
                    break;
                }
            }
            if ends.iter().all(Vec::is_empty) {
                continue;
            }
            hits.name = name;
            hits.pairs = select(ch, rng, mode, ends)?;
            return Ok(Some(hits));
        }
    }
}
