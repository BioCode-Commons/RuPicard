//! Port of `picard/analysis/directed/RnaSeqMetricsCollector.java` (owner: T29).
use super::super::rna_seq_metrics::Counts;
use crate::helpers::{
    hts_metrics2::{Groups, pair_error},
    hts_records::exception,
};
use crate::picard::annotation::{
    gene::iteration, locus_function::LocusFunction, ref_flat_reader::Annotation,
};
use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SAMUtils, SamPairUtil,
    util::{Interval, OverlapDetector},
};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
};
use rupicard_spi::functions::{self, Container, Function};
use std::collections::{BTreeMap, BTreeSet};

pub(crate) struct Settings {
    pub caps: Caps,
    pub annotation: Annotation,
    pub ribosomal: Option<OverlapDetector<Interval>>,
    pub ignored: BTreeSet<i32>,
    pub minimum: usize,
    pub end_bias: usize,
    pub fraction: f64,
    pub first_agrees: Option<bool>,
    pub overlap_order: BTreeMap<Vec<usize>, Vec<usize>>,
}

#[derive(Default)]
pub(crate) struct Unit {
    pub counts: Counts,
    insertions: Vec<usize>,
    coverage: BTreeMap<usize, Vec<i32>>,
}

impl Settings {
    fn genes<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        read: &Interval,
    ) -> Result<Vec<usize>, Fault> {
        let mut ids: Vec<_> = self
            .annotation
            .detector
            .getOverlaps(read)
            .into_iter()
            .collect();
        if ids.len() < 2 {
            return Ok(ids);
        }
        // Restore the traversal of HTSJDK's interval tree before HashSet.add.
        // The proposed check rejects genes sharing a span.
        let genes = &self.annotation.genes;
        ids.sort_by_key(|&i| (genes[i].start, genes[i].end));
        if let Some(ordered) = self.overlap_order.get(&ids) {
            return Ok(ordered.clone());
        }
        let order = iteration(
            ch,
            &self.caps,
            Container::HashSet(None),
            ids.iter().map(|&i| genes[i].key()),
        )?;
        let ordered: Vec<_> = order.iter().map(|&i| ids[i]).collect();
        self.overlap_order.insert(ids, ordered.clone());
        Ok(ordered)
    }

    fn is_ribosomal(&self, fragment: &Interval) -> Result<bool, Fault> {
        let Some(detector) = &self.ribosomal else {
            return Ok(false);
        };
        let mut intersection = 0;
        for interval in detector.getOverlaps(fragment) {
            intersection = intersection.max(
                interval
                    .getIntersectionLength(fragment)
                    .map_err(|e| Fault::Internal(e.into()))?,
            );
        }
        Ok(intersection as f64 / fragment.length() as f64 >= self.fraction)
    }

    pub fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        groups: &mut Groups<Unit>,
        r: &SAMRecord,
    ) -> Result<(), Fault> {
        let mut result = Ok(());
        groups
            .accept(r, |unit| {
                if result.is_ok() {
                    result = unit.accept(ch, self, r);
                }
            })
            .map_err(|e| pair_error(ch, e))?;
        result
    }
}

impl Unit {
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        s: &mut Settings,
        r: &SAMRecord,
    ) -> Result<(), Fault> {
        if r.getReadFailsVendorQualityCheckFlag() || r.isSecondaryAlignment() {
            return Ok(());
        }
        let m = &mut self.counts;
        m.pf += i64::from(r.getReadLength());
        if r.getReadUnmappedFlag() {
            return Ok(());
        }
        let reference = r
            .getReferenceIndex()
            .map_err(|e| pair_error(ch, e.into()))?;
        if s.ignored.contains(&reference) {
            m.ignored += 1;
            return Ok(());
        }
        let start = r.getAlignmentStart();
        let end = r.getAlignmentEnd().map_err(|e| pair_error(ch, e.into()))?;
        let read = Interval::new(r.getReferenceName(), start, end);
        let paired = r.getReadPairedFlag();
        let mate_unmapped = paired
            && r.getMateUnmappedFlag()
                .map_err(|e| pair_error(ch, e.into()))?;
        let ribo = if !paired {
            s.is_ribosomal(&read)?
        } else if mate_unmapped
            || reference
                != r.getMateReferenceIndex()
                    .map_err(|e| pair_error(ch, e.into()))?
        {
            false
        } else {
            let lo = start.min(r.getMateAlignmentStart());
            let hi = lo
                .wrapping_add(r.getInferredInsertSize().wrapping_abs())
                .wrapping_sub(1);
            s.is_ribosomal(&Interval::new(r.getReferenceName(), lo, hi))?
        };
        let blocks = r
            .getAlignmentBlocks()
            .map_err(|e| pair_error(ch, e.into()))?;
        if ribo {
            let n = blocks.iter().map(|b| i64::from(b.getLength())).sum::<i64>();
            m.ribosomal += n;
            m.aligned += n;
            return Ok(());
        }
        let genes = s.genes(ch, &read)?;
        let mut exon = false;
        for block in blocks {
            let mut functions = vec![LocusFunction::Intergenic; block.getLength() as usize];
            for &gene in &genes {
                for &id in &s.annotation.genes[gene].transcripts {
                    let tx = &s.annotation.transcripts[id];
                    let coverage = self.coverage.entry(id).or_insert_with(|| {
                        self.insertions.push(id);
                        vec![0; tx.length]
                    });
                    tx.add_block(block.getReferenceStart(), &mut functions, coverage);
                }
            }
            for f in functions {
                m.aligned += 1;
                match f {
                    LocusFunction::Intergenic => m.intergenic += 1,
                    LocusFunction::Intronic => m.intronic += 1,
                    LocusFunction::Utr => {
                        m.utr += 1;
                        exon = true;
                    }
                    LocusFunction::Coding => {
                        m.coding += 1;
                        exon = true;
                    }
                }
            }
        }
        if !r.getSupplementaryAlignmentFlag() && exon && genes.len() == 1 {
            let gene = &s.annotation.genes[genes[0]];
            let first = !paired
                || r.getFirstOfPairFlag()
                    .map_err(|e| pair_error(ch, e.into()))?;
            let agrees = r.getReadNegativeStrandFlag() == gene.negative;
            if let Some(expected) = s.first_agrees {
                if agrees == (first == expected) {
                    m.correct += 1;
                } else {
                    m.incorrect += 1;
                }
            }
            if first {
                let (proper, left, right) = if !paired {
                    (true, start, end)
                } else if mate_unmapped {
                    (false, 0, 0)
                } else {
                    let mate = SAMUtils::getMateCigar(r)
                        .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
                    let length = mate.map_or(r.getReadLength(), |c| c.getReferenceLength());
                    let pos = r.getMateAlignmentStart();
                    let fr = r.getReferenceName() == r.getMateReferenceName()
                        && SamPairUtil::getPairOrientation(r).map_err(|e| pair_error(ch, e))?
                            == PairOrientation::FR;
                    (fr, start.min(pos), end.max(pos + length - 1))
                };
                if !proper || left < gene.start || right > gene.end {
                    m.unexplained += 1;
                } else if agrees {
                    m.r1 += 1;
                } else {
                    m.r2 += 1;
                }
            }
        }
        Ok(())
    }

    fn pick<T: Transport>(&self, ch: &mut Channel<T>, s: &Settings) -> Result<Vec<usize>, Fault> {
        let tx = &s.annotation.transcripts;
        let genes = &s.annotation.genes;
        let map = Container::HashMap(None);
        let coverage = iteration(
            ch,
            &s.caps,
            map,
            self.insertions.iter().map(|&id| tx[id].key()),
        )?;
        let seen: Vec<_> = coverage
            .iter()
            .map(|&i| tx[self.insertions[i]].gene)
            .collect();
        let gene_order = iteration(
            ch,
            &s.caps,
            Container::HashSet(None),
            seen.iter().map(|&i| genes[i].key()),
        )?;
        let mut best = vec![];
        for i in gene_order {
            let mut candidate = None;
            let mut high = 0.;
            for &id in &genes[seen[i]].transcripts {
                if tx[id].length < s.minimum.max(s.end_bias) {
                    continue;
                }
                let avg = mean(&self.coverage[&id]);
                if avg >= 1. && avg > high {
                    candidate = Some(id);
                    high = avg;
                }
            }
            if let Some(id) = candidate {
                best.push((id, high));
            }
        }
        if best.is_empty() {
            return Ok(vec![]);
        }
        let order = iteration(ch, &s.caps, map, best.iter().map(|&(id, _)| tx[id].key()))?;
        let mut means: Vec<_> = best.iter().map(|v| v.1).collect();
        means.sort_by(f64::total_cmp);
        let cutoff = means[means.len().saturating_sub(1001)];
        let chosen: Vec<_> = order
            .into_iter()
            .map(|i| best[i])
            .filter(|&(_, m)| m >= cutoff)
            .map(|(id, _)| id)
            .collect();
        let final_order = iteration(ch, &s.caps, map, chosen.iter().map(|&id| tx[id].key()))?;
        Ok(final_order.into_iter().map(|i| chosen[i]).collect())
    }

    pub fn compute<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        s: &Settings,
    ) -> Result<([f64; 4], Vec<f64>), Fault> {
        let chosen = self.pick(ch, s)?;
        let count = chosen.len() as f64;
        if chosen.is_empty() {
            return Ok(([0.; 4], vec![]));
        }
        let mut normalized = vec![0.; 101];
        let mut variances = vec![];
        let mut means = vec![];
        let mut five = vec![];
        let mut three = vec![];
        let mut ratio = vec![];
        for id in chosen {
            let tx = &s.annotation.transcripts[id];
            let mut cov = self.coverage[&id].clone();
            if s.annotation.genes[tx.gene].negative {
                cov.reverse();
            }
            let avg = mean(&cov);
            let squares = cov
                .iter()
                .map(|&v| f64::from(v) * f64::from(v))
                .sum::<f64>();
            variances.push(squares / cov.len() as f64 - avg * avg);
            means.push(avg);
            let a = mean(&cov[..s.end_bias]);
            let b = mean(&cov[cov.len() - s.end_bias..]);
            five.push(a / avg);
            three.push(b / avg);
            ratio.push(if b.abs() > 0.000001 { a / b } else { 0. });
            let last = (cov.len() - 1) as f64;
            for (percent, bin) in normalized.iter_mut().enumerate() {
                let p = percent as f64 / 100.;
                let start = (last * (p - 0.005)).max(0.) as usize;
                let end = (last * (p + 0.005)).min(last) as usize;
                *bin += mean(&cov[start..=end]) / avg / count;
            }
        }
        let stddev = functions::math(ch, &s.caps, Function::Sqrt, &variances)?;
        let cv = stddev
            .into_iter()
            .zip(means)
            .map(|(sd, m)| sd / m)
            .collect();
        Ok((
            [median(cv), median(five), median(three), median(ratio)],
            normalized,
        ))
    }
}

fn mean(values: &[i32]) -> f64 {
    values.iter().map(|&v| f64::from(v)).sum::<f64>() / values.len() as f64
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    (values[(values.len() - 1) / 2] + values[values.len() / 2]) / 2.
}
