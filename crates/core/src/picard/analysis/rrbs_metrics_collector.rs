//! Port of `picard/analysis/RrbsMetricsCollector.java` (owner: T30).

use crate::helpers::hts_metrics2::{Report, pair_error};
use crate::helpers::hts_records::exception;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord,
    util::{Histogram, SequenceUtil as Seq},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use std::collections::BTreeMap;

#[derive(Default)]
pub(super) struct Counts {
    mapped: i32,
    short: i32,
    mismatch: i32,
    no_cpg: i32,
    cyto: i32,
    converted: i32,
    // CpgLocation compares sequence name before zero-based position.
    sites: BTreeMap<(String, i32), [f64; 2]>,
}

pub(super) struct Settings {
    pub min_length: i32,
    pub mismatch: f64,
    pub c_quality: i32,
    pub next_quality: i32,
}

impl Settings {
    fn above(&self, q: &[u8], i: usize) -> bool {
        i + 1 < q.len()
            && i32::from(q[i] as i8) >= self.c_quality
            && i32::from(q[i + 1] as i8) >= self.next_quality
    }
}

fn fragment(data: &[u8], start: usize, len: usize) -> Result<Vec<u8>, Fault> {
    let src = data
        .get(start..)
        .ok_or_else(|| Fault::Internal("RRBS fragment starts past sequence".into()))?;
    let mut v = src[..src.len().min(len)].to_vec();
    v.resize(len, 0);
    Ok(v)
}

fn fraction(n: i32, total: i32) -> Value {
    Value::double(if total == 0 {
        0.
    } else {
        f64::from(n) / f64::from(total)
    })
}

impl Counts {
    pub fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        cfg: &Settings,
        rec: &SAMRecord,
        reference: &[u8],
    ) -> Result<(), Fault> {
        self.mapped = self.mapped.wrapping_add(1);
        let length = rec.getReadLength();
        if length < cfg.min_length {
            self.short = self.short.wrapping_add(1);
            return Ok(());
        }
        let mismatches = Seq::countMismatchesWithBisulfite(rec, reference, true)
            .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
        if f64::from(mismatches) > (f64::from(length) * cfg.mismatch).round() {
            self.mismatch = self.mismatch.wrapping_add(1);
            return Ok(());
        }
        let reverse = rec.getReadNegativeStrandFlag();
        let bases = rec.getReadBases().unwrap_or_default();
        let quals = rec.getBaseQualities().unwrap_or_default();
        let mut seen = false;
        for block in rec
            .getAlignmentBlocks()
            .map_err(|e| pair_error(ch, e.into()))?
        {
            let n = block.getLength() as usize;
            let ref_start = block.getReferenceStart().wrapping_sub(1);
            let read_start = block.getReadStart().wrapping_sub(1) as usize;
            let mut genome = fragment(reference, ref_start as usize, n)?;
            let mut read = fragment(bases, read_start, n)?;
            let mut quality = fragment(quals, read_start, n)?;
            if reverse {
                Seq::reverseComplementInPlace(&mut genome);
                Seq::reverseComplementInPlace(&mut read);
                quality.reverse();
            }
            let mut i = 0;
            while i + 1 < n {
                let c = Seq::basesEqual(genome[i], b'C');
                let valid = c && Seq::bisulfiteBasesEqual(read[i], genome[i]);
                if c && Seq::basesEqual(genome[i + 1], b'G') {
                    if valid
                        && Seq::basesEqual(genome[i + 1], read[i + 1])
                        && cfg.above(&quality, i)
                    {
                        seen = true;
                        let pos =
                            ref_start.wrapping_add(if reverse { n - 2 - i } else { i } as i32);
                        let site = self
                            .sites
                            .entry((rec.getReferenceName().to_owned(), pos))
                            .or_default();
                        site[0] += 1.;
                        if Seq::isBisulfiteConverted(read[i], genome[i]) {
                            site[1] += 1.;
                        }
                    }
                    i += 2;
                } else {
                    // Stock tests non-CpG quality on the original full read,
                    // even for a reversed or noninitial alignment block.
                    if valid
                        && cfg.above(quals, i)
                        && Seq::bisulfiteBasesEqual(read[i + 1], genome[i + 1])
                    {
                        self.cyto = self.cyto.wrapping_add(1);
                        self.converted = self
                            .converted
                            .wrapping_add(i32::from(Seq::isBisulfiteConverted(read[i], genome[i])));
                    }
                    i += 1;
                }
            }
        }
        if !seen {
            self.no_cpg = self.no_cpg.wrapping_add(1);
        }
        Ok(())
    }

    pub fn reports(self) -> (Report, Report) {
        let mut summary = Report::default();
        let mut details = Report::default();
        let mut depths = Histogram::<i32>::new();
        let mut converted = 0.;
        let empty = Value::str("");
        for (i, ((name, pos), [n, c])) in self.sites.into_iter().enumerate() {
            depths.incrementBy(i as i32, n);
            converted += c;
            let mut row = vec![
                Value::str(&name),
                Value::Int(pos),
                Value::Int(n as i32),
                Value::Int(c as i32),
                fraction(c as i32, n as i32),
            ];
            row.extend(vec![empty.clone(); 3]);
            details.rows.push(row);
        }
        let seen = depths.getSumOfValues() as i32;
        let mut row = vec![
            Value::Int(self.mapped),
            Value::Int(self.cyto),
            Value::Int(self.converted),
            fraction(self.converted, self.cyto),
            Value::Int(seen),
            Value::Int(converted as i32),
            fraction(converted as i32, seen),
            Value::double(depths.getMeanBinSize()),
            Value::Int(depths.getMedianBinSize() as i32),
            Value::Int(self.no_cpg),
            Value::Int(self.short),
            Value::Int(self.mismatch),
        ];
        row.extend(vec![empty; 3]);
        summary.rows.push(row);
        (summary, details)
    }
}
