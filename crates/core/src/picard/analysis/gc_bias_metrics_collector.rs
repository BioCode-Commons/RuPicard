//! Port of `picard/analysis/GcBiasMetricsCollector.java` (owner: T12).

use super::gc_bias_utils::windows;
use crate::helpers::hts_metrics2::{Report, pair_error};
use crate::helpers::hts_metrics3::bounds;
use crate::helpers::hts_records::exception;
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, reference::ReferenceSequenceFileFactory, util::SequenceUtil,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{functions, runtime};

const CLASS: &str = "picard.analysis.GcBiasMetricsCollector";
#[derive(Default, Clone, Copy)]
struct Bin {
    starts: i32,
    bases: i64,
    errors: i64,
}
struct Counts {
    usage: &'static str,
    clusters: i64,
    aligned: i64,
    bins: [Bin; 101],
}

impl Counts {
    fn new(usage: &'static str) -> Self {
        Self {
            usage,
            clusters: 0,
            aligned: 0,
            bins: [Bin::default(); 101],
        }
    }
    fn rows<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        windows: &[i32; 101],
        width: i32,
        detail: &mut Report,
        summary: &mut Report,
    ) -> Result<(), Fault> {
        if self.aligned == 0 {
            return Ok(());
        }
        let total: f64 = windows.iter().map(|&x| f64::from(x)).sum();
        let starts: f64 = self.bins.iter().map(|x| f64::from(x.starts)).sum();
        let mean = starts / total;
        let rates: Vec<_> = self
            .bins
            .iter()
            .filter(|x| x.errors > 0)
            .map(|x| x.errors as f64 / x.bases as f64)
            .collect();
        let limit = caps(runtime::memory(ch)?.max)?;
        let mut scores = functions::phred_scores(ch, &limit, &rates)?.into_iter();
        let mut dropout = [0.; 2];
        let mut regions = [(0i32, 0.); 5];
        let empty = Value::str("");
        for (i, (&n, b)) in windows.iter().zip(&self.bins).enumerate() {
            let reads = f64::from(b.starts);
            let w = f64::from(n);
            let excess = (w / total - reads / starts) * 100.;
            if excess > 0. {
                dropout[usize::from(i > 50)] += excess;
            }
            let (norm, bar) = if n != 0 {
                let region = &mut regions[(i / 20).min(4)];
                region.0 = region.0.wrapping_add(n);
                region.1 += reads;
                ((reads / w) / mean, (reads.sqrt() / w) / mean)
            } else {
                (0., 0.)
            };
            let q = if b.errors > 0 {
                scores
                    .next()
                    .ok_or_else(|| Fault::Internal("missing phred score".into()))?
            } else {
                0
            };
            let mut row = vec![
                Value::str("All Reads"),
                Value::str(self.usage),
                Value::Int(i as i32),
                Value::Int(n),
                Value::Long(b.starts.into()),
                Value::Int(q),
                Value::double(norm),
                Value::double(bar),
            ];
            row.extend(vec![empty.clone(); 3]);
            detail.rows.push(row);
        }
        let mut row = vec![
            Value::str("All Reads"),
            Value::str(self.usage),
            Value::Int(width),
            Value::Long(self.clusters),
            Value::Long(self.aligned),
        ];
        row.extend(dropout.map(Value::double));
        row.extend(regions.map(|(w, r)| {
            Value::double(if w == 0 {
                0.
            } else {
                r / (f64::from(w) * mean)
            })
        }));
        row.extend(vec![empty; 3]);
        summary.rows.push(row);
        Ok(())
    }
}

pub(super) struct Gc {
    width: usize,
    windows: [i32; 101],
    bisulfite: bool,
    counts: Vec<Counts>,
    warnings: i32,
    index: i32,
    reference: Vec<u8>,
    bins: Vec<i8>,
}

impl Gc {
    pub fn new<T: Transport>(
        ch: &mut Channel<T>,
        path: &JavaString,
        width: usize,
        bisulfite: bool,
        unique: bool,
    ) -> Result<Self, Fault> {
        let mut sequence =
            ReferenceSequenceFileFactory::getReferenceSequenceFile(path.to_string_lossy())
                .map_err(|e| exception(ch, e.getClassName(), e.getMessage().map(str::to_owned)))?;
        let mut totals = [0i32; 101];
        while let Some(mut s) = sequence
            .nextSequence()
            .map_err(|e| exception(ch, e.getClassName(), e.getMessage().map(str::to_owned)))?
        {
            if width == 0 && s.getBases().len() > 1 {
                return Err(exception(
                    ch,
                    "java.lang.ArithmeticException",
                    Some("/ by zero".into()),
                ));
            }
            s.getBasesMut().make_ascii_uppercase();
            windows(s.getBases(), width, |_, gc| {
                if gc >= 0 {
                    let n = &mut totals[gc as usize];
                    *n = n.wrapping_add(1);
                }
            });
        }
        let mut counts = vec![Counts::new("ALL")];
        if unique {
            counts.push(Counts::new("UNIQUE"));
        }
        Ok(Self {
            width,
            windows: totals,
            bisulfite,
            counts,
            warnings: 0,
            index: -1,
            reference: vec![],
            bins: vec![],
        })
    }

    pub fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        r: &SAMRecord,
        reference: Option<&[u8]>,
    ) -> Result<(), Fault> {
        if self.warnings < 100 && r.getReadLength() == 0 {
            runtime::log(
                ch,
                CLASS,
                runtime::Level::Warning,
                None,
                &[
                    Value::str("Omitting read "),
                    Value::str(r.getReadName().unwrap_or("null")),
                    Value::str(" with '*' in SEQ field."),
                ],
            )?;
            self.warnings += 1;
            if self.warnings == 100 {
                runtime::log(
                    ch,
                    CLASS,
                    runtime::Level::Warning,
                    None,
                    &[Value::str(
                        "There are more than 100 reads with '*' in SEQ field in file.",
                    )],
                )?;
            }
            return Ok(());
        }
        let first = !r.getReadPairedFlag()
            || r.getFirstOfPairFlag()
                .map_err(|e| pair_error(ch, e.into()))?;
        let take = if r.getDuplicateReadFlag() { 1 } else { 2 };
        for c in self.counts.iter_mut().take(take) {
            c.clusters = c.clusters.wrapping_add(i64::from(first));
            c.aligned = c.aligned.wrapping_add(i64::from(!r.getReadUnmappedFlag()));
        }
        if r.getReadUnmappedFlag() {
            return Ok(());
        }
        let index = r
            .getReferenceIndex()
            .map_err(|e| pair_error(ch, e.into()))?;
        if self.index != index || self.bins.is_empty() {
            self.index = index;
            self.reference = reference
                .ok_or_else(|| Fault::Internal("missing reference".into()))?
                .to_ascii_uppercase();
            self.bins = vec![0; self.reference.len() + 1];
            windows(&self.reference, self.width, |i, gc| self.bins[i] = gc);
        }
        let pos = if r.getReadNegativeStrandFlag() {
            r.getAlignmentEnd()
                .map_err(|e| pair_error(ch, e.into()))?
                .wrapping_sub(self.width as i32)
        } else {
            r.getAlignmentStart()
        };
        if pos <= 0 {
            return Ok(());
        }
        let gc = *self
            .bins
            .get(pos as usize)
            .ok_or_else(|| bounds(ch, pos as usize, self.bins.len()))?;
        if gc < 0 {
            return Ok(());
        }
        let mismatches =
            SequenceUtil::countMismatchesWithBisulfite(r, &self.reference, self.bisulfite)
                .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
        let cigar = r.getCigar().map_err(|e| pair_error(ch, e.into()))?;
        let errors = mismatches
            .wrapping_add(SequenceUtil::countInsertedBases(cigar))
            .wrapping_add(SequenceUtil::countDeletedBases(cigar));
        for c in self.counts.iter_mut().take(take) {
            let b = &mut c.bins[gc as usize];
            b.starts = b.starts.wrapping_add(1);
            b.bases = b.bases.wrapping_add(i64::from(r.getReadLength()));
            b.errors = b.errors.wrapping_add(i64::from(errors));
        }
        Ok(())
    }
    pub fn reports<T: Transport>(&self, ch: &mut Channel<T>) -> Result<(Report, Report), Fault> {
        let mut detail = Report::default();
        let mut summary = Report::default();
        for c in &self.counts {
            c.rows(
                ch,
                &self.windows,
                self.width as i32,
                &mut detail,
                &mut summary,
            )?;
        }
        Ok((detail, summary))
    }
}
