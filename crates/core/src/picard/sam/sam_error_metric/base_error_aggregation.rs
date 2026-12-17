//! Port of `picard/sam/SamErrorMetric/BaseErrorAggregation.java` (owner: T31).

use super::overlapping_reads_error_calculator::Mates;
use super::read_base_stratification::{self, Key, OVERLAP, SUFFIXES};
use crate::helpers::{hts_dupmisc::record_error, hts_metrics2::Report, hts_records::exception};
use crate::picard::cmdline::command_line_program::Clp;
use ruhtsjdk::htsjdk::samtools::{
    reference::SAMLocusAndReference,
    util::{AlignmentType, RecordAndOffset, SequenceUtil},
};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::functions;
use std::collections::BTreeMap;

#[derive(Clone, Default)]
struct Counts {
    total: i64,
    mismatches: i64,
    overlap: [i64; 4],
}

#[derive(Default)]
pub(super) struct Tables {
    // The simple and overlapping base calculators share the same strata
    // and denominator. Compute their per-observation increments once.
    strata: [BTreeMap<Key, Counts>; 18],
    mates: Mates,
    indels: [i64; 4],
    deletions: Vec<(RecordAndOffset, i32, i32)>,
}

pub(super) fn reports() -> impl Iterator<Item = (usize, String)> {
    SUFFIXES
        .iter()
        .enumerate()
        .map(|(i, name)| (i, format!("error_by_{name}")))
        .chain(
            OVERLAP
                .into_iter()
                .map(|i| (i, format!("overlapping_error_by_{}", SUFFIXES[i]))),
        )
        .chain(std::iter::once((0, "indel_error_by_all".to_owned())))
}

impl Tables {
    fn repeated_deletion<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        item: &RecordAndOffset,
        index: i32,
        pos: i32,
    ) -> Result<bool, Fault> {
        self.deletions
            .retain(|&(_, chrom, p)| chrom == index && pos.abs_diff(p) <= 1);
        for (previous, _, at) in &mut self.deletions {
            if previous
                .getRecord()
                .equals(item.getRecord())
                .map_err(|e| record_error(ch, &e))?
            {
                *at = pos;
                return Ok(true);
            }
        }
        self.deletions.push((item.clone(), index, pos));
        Ok(false)
    }

    pub fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        info: &SAMLocusAndReference,
        mq: i32,
        bq: i32,
    ) -> Result<(), Fault> {
        let locus = info.getLocus();
        let reference = info.getReferenceBase();
        for rao in info
            .getRecordAndOffsets()
            .iter()
            .chain(locus.getDeletedInRecord())
            .chain(locus.getInsertedInRecord())
        {
            let kind = rao.getAlignmentType();
            if kind == AlignmentType::Deletion
                && self.repeated_deletion(ch, rao, locus.getSequenceIndex(), locus.getPosition())?
            {
                continue;
            }
            let r = rao.getRecord();
            if r.getMappingQuality() < mq {
                continue;
            }
            let bounds = |ch: &mut Channel<T>, msg| {
                exception(ch, "java.lang.ArrayIndexOutOfBoundsException", Some(msg))
            };
            let quality = rao.getBaseQuality().map_err(|m| bounds(ch, m))?;
            if kind != AlignmentType::Deletion && i32::from(quality) < bq {
                continue;
            }
            let base = rao.getReadBase().map_err(|m| bounds(ch, m))? as u8;
            let (total, error) = match kind {
                AlignmentType::Match if SequenceUtil::isNoCall(base) => (0, 0),
                AlignmentType::Match => (1, i64::from(!SequenceUtil::basesEqual(base, reference))),
                AlignmentType::Insertion => {
                    let n = read_base_stratification::indel_length(ch, rao)?;
                    self.indels[0] += 1;
                    self.indels[1] += n;
                    (n, 0)
                }
                AlignmentType::Deletion => {
                    let n = read_base_stratification::indel_length(ch, rao)?;
                    self.indels[2] += 1;
                    self.indels[3] += n;
                    (0, 0)
                }
            };
            let keys = read_base_stratification::keys(ch, rao, reference, quality, base)?;
            let overlap = self.mates.observe(ch, locus, r, base, reference)?;
            for (index, key) in keys {
                let row = self.strata[index].entry(key).or_default();
                row.total += total;
                row.mismatches += error;
                for (count, n) in row.overlap.iter_mut().zip(overlap) {
                    *count += n;
                }
            }
        }
        Ok(())
    }

    pub fn write<T: Transport>(
        &self,
        clp: &mut Clp<'_, T>,
        caps: &Caps,
        output: &str,
        prior_q: i32,
    ) -> Result<(), Fault> {
        let prior = functions::error_probabilities(clp.ch, caps, &[prior_q])?.all()?[0];
        let probability = |errors: i64, total: i64| (errors as f64 + prior) / (total as f64 + 1.);
        for (index, suffix) in reports() {
            let indel = suffix.starts_with("indel_");
            let overlap = suffix.starts_with("overlapping_");
            let mut probs = Vec::new();
            for row in self.strata[index].values() {
                if indel {
                    probs.push(probability(self.indels[0], row.total));
                    probs.push(probability(self.indels[2], row.total));
                } else if overlap {
                    for &n in &row.overlap[1..] {
                        probs.push(probability(n, row.overlap[0]));
                    }
                } else {
                    probs.push(probability(row.mismatches, row.total));
                }
            }
            let scores = functions::phred_scores(clp.ch, caps, &probs)?;
            let mut rows = Vec::new();
            for (i, (key, row)) in self.strata[index].iter().enumerate() {
                let mut fields = if indel {
                    let [ins, bases, del, removed] = self.indels;
                    vec![
                        Value::Long(ins),
                        Value::Long(bases),
                        Value::Int(scores[0]),
                        Value::Long(del),
                        Value::Long(removed),
                        Value::Int(scores[1]),
                        Value::Long(bases + removed),
                        Value::Int(0),
                    ]
                } else if overlap {
                    let [n, both, one, three] = row.overlap;
                    vec![
                        Value::Long(n),
                        Value::Long(both),
                        Value::Int(scores[3 * i]),
                        Value::Long(one),
                        Value::Int(scores[3 * i + 1]),
                        Value::Long(three),
                        Value::Int(scores[3 * i + 2]),
                    ]
                } else {
                    if row.total == 0 {
                        continue;
                    }
                    vec![Value::Long(row.mismatches), Value::Int(scores[i])]
                };
                fields.push(Value::Str(key.label(clp.ch)?));
                fields.push(Value::Long(row.total));
                rows.push(fields);
            }
            let (class, columns) = if indel {
                (
                    "IndelErrorMetric",
                    concat!(
                        "NUM_INSERTIONS\tNUM_INSERTED_BASES\tINSERTIONS_Q\tNUM_DELETIONS\tNUM_DELETED_BASES\t",
                        "DELETIONS_Q\tERROR_BASES\tQ_SCORE\tCOVARIATE\tTOTAL_BASES"
                    ),
                )
            } else if overlap {
                (
                    "OverlappingErrorMetric",
                    concat!(
                        "NUM_BASES_WITH_OVERLAPPING_READS\tNUM_DISAGREES_WITH_REFERENCE_ONLY\t",
                        "DISAGREES_WITH_REFERENCE_ONLY_Q\tNUM_DISAGREES_WITH_REF_AND_MATE\tDISAGREES_WITH_REF_AND_MATE_ONLY_Q\t",
                        "NUM_THREE_WAYS_DISAGREEMENT\tTHREE_WAYS_DISAGREEMENT_ONLY_Q\tCOVARIATE\tTOTAL_BASES"
                    ),
                )
            } else {
                (
                    "BaseErrorMetric",
                    "ERROR_BASES\tQ_SCORE\tCOVARIATE\tTOTAL_BASES",
                )
            };
            Report {
                rows,
                histograms: Vec::new(),
            }
            .write(
                clp,
                &JavaString::of(&format!("{output}.{suffix}")),
                &format!("picard.sam.SamErrorMetric.{class}"),
                columns,
                "",
            )?;
        }
        Ok(())
    }
}
