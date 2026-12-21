//! Port of `picard/analysis/directed/RnaSeqMetricsCollector.java` (owner: T29).
use super::super::collect_rna_seq_metrics::pending_rna::Counts;
use crate::helpers::{
    hts_metrics2::{Groups, pair_error},
    hts_records::exception,
};
use crate::picard::annotation::{locus_function::LocusFunction, ref_flat_reader::Annotation};
use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SAMUtils, SamPairUtil,
    util::{Interval, OverlapDetector},
};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::functions::{self, Function, RnaOrder, RnaStep};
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
}

#[derive(Default)]
pub(crate) struct Unit {
    pub counts: Counts,
    runs: Vec<OverlapRun>,
    last_hits: Vec<usize>,
    coverage: BTreeMap<usize, Vec<i32>>,
}

// A run of reads with identical overlapping genes and block count.
// No reads, sequences, or per-base coverage cross the boundary.
struct OverlapRun {
    gene: usize,
    start: i32,
    end: i32,
    blocks: usize,
    repeats: i32,
}

impl Settings {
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
        let mut genes: Vec<_> = s
            .annotation
            .detector
            .getOverlaps(&read)
            .into_iter()
            .collect();
        // Locus precedence is a maximum. Strand counts only use a singleton.
        // This sort is for run equality, never for map order.
        genes.sort_unstable();
        if !genes.is_empty() && !blocks.is_empty() {
            if let Some(last) = self.runs.last_mut()
                && genes == self.last_hits
                && blocks.len() == last.blocks
                && last.repeats < i32::MAX
            {
                last.repeats += 1;
            } else {
                self.last_hits.clone_from(&genes);
                self.runs.push(OverlapRun {
                    gene: genes[0],
                    start,
                    end,
                    blocks: blocks.len(),
                    repeats: 1,
                });
            }
        }
        let mut exon = false;
        for block in blocks {
            let mut functions = vec![LocusFunction::Intergenic; block.getLength() as usize];
            for &gene in &genes {
                for &id in &s.annotation.genes[gene].transcripts {
                    let tx = &s.annotation.transcripts[id];
                    let coverage = self
                        .coverage
                        .entry(id)
                        .or_insert_with(|| vec![0; tx.length]);
                    tx.add_block(block.getReferenceStart(), &mut functions, coverage);
                }
            }
            for f in functions {
                m.aligned += 1;
                match f {
                    LocusFunction::Intergenic => m.intergenic += 1,
                    LocusFunction::Intronic => m.intronic += 1,
                    LocusFunction::Ribosomal => m.ribosomal = m.ribosomal.wrapping_add(1),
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

    fn pick<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        s: &Settings,
        order: &mut RnaOrder,
        merged: &mut BTreeMap<usize, Vec<i32>>,
    ) -> Result<Vec<(usize, usize)>, Fault> {
        let tx = &s.annotation.transcripts;
        let mut steps = vec![];
        // getAll() includes every gene. Only genes reached by an alignment
        // block need their isoforms populated. Preserve both insertion orders.
        for gene in &s.annotation.genes {
            steps.push(RnaStep::Gene(gene.key()));
            for &id in &gene.transcripts {
                if self.coverage.contains_key(&id) {
                    let t = &tx[id];
                    steps.push(RnaStep::Transcript(
                        id,
                        JavaString::of(&t.name),
                        [t.start, t.end, t.coding_start, t.coding_end],
                        &t.exons,
                    ));
                }
            }
        }
        steps.push(RnaStep::Loaded);
        for run in &self.runs {
            steps.push(RnaStep::Overlaps(
                run.gene,
                run.start,
                run.end,
                run.blocks,
                run.repeats,
            ));
        }
        steps.push(RnaStep::Candidates);
        let candidates = order.apply(ch, &s.caps, &steps)?;
        steps.clear();

        // Equal transcripts can have different parents and exons. Stock adds
        // their coverage to the array allocated by the first successful put.
        let aliases: BTreeMap<_, _> = candidates.owners.into_iter().collect();
        for (&id, &owner) in &aliases {
            let total = merged
                .entry(owner)
                .or_insert_with(|| self.coverage[&owner].clone());
            for (i, &n) in self.coverage[&id].iter().enumerate() {
                if n != 0 {
                    let len = total.len();
                    let val = total.get_mut(i).ok_or_else(|| {
                        exception(
                            ch,
                            "java.lang.ArrayIndexOutOfBoundsException",
                            Some(format!("Index {i} out of bounds for length {len}")),
                        )
                    })?;
                    *val = val.wrapping_add(n);
                }
            }
        }
        let avg = |id: usize| {
            let owner = aliases.get(&id).unwrap_or(&id);
            mean(merged.get(owner).unwrap_or_else(|| &self.coverage[owner]))
        };
        for ids in candidates.ids.chunk_by(|&a, &b| tx[a].gene == tx[b].gene) {
            let mut best = None;
            for &id in ids {
                if tx[id].length < s.minimum.max(s.end_bias) {
                    continue;
                }
                let m = avg(id);
                if m >= 1. && best.is_none_or(|(_, high)| m > high) {
                    best = Some((id, m));
                }
            }
            steps.push(RnaStep::Best(best));
        }
        steps.push(RnaStep::Rank);
        let mut best = order.apply(ch, &s.caps, &steps)?;
        steps.clear();
        best.means.sort_by(f64::total_cmp);
        let cutoff = best
            .means
            .get(best.means.len().saturating_sub(1001))
            .copied()
            .unwrap_or(0.);
        for id in best.ids {
            if avg(id) >= cutoff {
                steps.push(RnaStep::Select(id));
            }
        }
        steps.push(RnaStep::Selected);
        Ok(order.apply(ch, &s.caps, &steps)?.owners)
    }

    pub fn compute<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        s: &Settings,
    ) -> Result<([f64; 4], Vec<f64>), Fault> {
        let mut merged = BTreeMap::new();
        let mut order = RnaOrder::default();
        let result = self.pick(ch, s, &mut order, &mut merged);
        order.release(ch)?;
        let chosen = result?;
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
        for (id, owner) in chosen {
            let tx = &s.annotation.transcripts[id];
            let mut cov = merged
                .remove(&owner)
                .unwrap_or_else(|| self.coverage[&owner].clone());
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
