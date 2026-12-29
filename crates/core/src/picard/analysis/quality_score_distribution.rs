/*
 * The MIT License
 *
 * Copyright (c) 2009 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

#![allow(non_snake_case)]
use super::single_pass_sam_program::{
    CycleOutput, SinglePassCollector, assert_writable, write_metrics_file,
};
use crate::helpers::{exceptions::bounds, lifecycle};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, reference::ReferenceSequence};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricHistogramKey, MetricsFile},
    util::{FormatUtil, Histogram, HistogramKey, SequenceUtil},
};
use rupicard_jdk::java::lang::throwable::JavaException;

// Picard uses java.lang.Byte keys. RuHTSJDK exposes this extension point for
// numeric histogram keys outside its built-in MetricsFile mappings.
#[derive(Clone, Copy)]
struct QualityKey(i8);
impl HistogramKey for QualityKey {
    fn histogramCompare(&self, other: &Self) -> i32 {
        self.0.histogramCompare(&other.0)
    }
    fn histogramHashCode(&self) -> i32 {
        self.0.histogramHashCode()
    }
    fn histogramText(&self) -> String {
        self.0.histogramText()
    }
    fn histogramNumber(&self) -> Option<f64> {
        self.0.histogramNumber()
    }
}
impl MetricHistogramKey for QualityKey {
    fn className() -> &'static str {
        "java.lang.Byte"
    }
    fn parseKey(_formatter: &FormatUtil, value: &str) -> Result<Self, String> {
        value
            .parse::<i8>()
            .map(Self)
            .map_err(|_| format!("For input string: \"{value}\""))
    }
}
pub struct QualityScoreDistribution<'a> {
    pub options: CycleOutput<'a>,
    pub INCLUDE_NO_CALLS: bool,
    qCounts: [i64; 128],
    oqCounts: [i64; 128],
    plotSubtitle: String,
}
impl<'a> QualityScoreDistribution<'a> {
    pub fn new(options: CycleOutput<'a>, include_no_calls: bool) -> Self {
        Self {
            options,
            INCLUDE_NO_CALLS: include_no_calls,
            qCounts: [0; 128],
            oqCounts: [0; 128],
            plotSubtitle: String::new(),
        }
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        self.options.validate()
    }
}
fn count(counts: &mut [i64; 128], quality: u8) -> Result<(), JavaException> {
    let index = quality as i8;
    let value = counts
        .get_mut(index as usize)
        .ok_or_else(|| bounds(i32::from(index), 128))?;
    *value = value.wrapping_add(1);
    Ok(())
}
use super::single_pass_sam_program::{BatchProgram, Counts, Plan, Totals};
impl BatchProgram for QualityScoreDistribution<'_> {
    // Equivalence: EQP-METRIC-BATCHES
    fn plan(&mut self, _reference: Option<&std::sync::Arc<ReferenceSequence>>) -> Option<Plan> {
        let include = self.INCLUDE_NO_CALLS;
        let aligned = self.options.aligned_only;
        let pf = self.options.pf_only;
        Some(Plan::new(
            move || {
                Ok(QualityScoreDistribution::new(
                    CycleOutput::counts_only(aligned, pf),
                    include,
                ))
            },
            |local, r| local.acceptRead(r, None),
            |local| Totals::Quality(Box::new([local.qCounts, local.oqCounts])),
        ))
    }
    // Equivalence: EQP-METRIC-BATCHES
    fn merge(&mut self, counts: Counts) -> NativeResult<()> {
        let Totals::Quality(values) = counts.0 else {
            unreachable!("plan and owner agree")
        };
        let [q, oq] = *values;
        for i in 0..128 {
            self.qCounts[i] = self.qCounts[i].wrapping_add(q[i]);
            self.oqCounts[i] = self.oqCounts[i].wrapping_add(oq[i]);
        }
        Ok(())
    }
}
impl SinglePassCollector for QualityScoreDistribution<'_> {
    fn batch_program(&mut self) -> Option<&mut dyn BatchProgram> {
        Some(self)
    }
    fn setup(&mut self, header: &SAMFileHeader, _samFile: &str) -> NativeResult<()> {
        assert_writable(self.options.output)?;
        self.plotSubtitle = self.options.subtitle(header)?;
        Ok(())
    }
    // Equivalence: EQP-MEAN-QUALITY
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        if self.options.skip(rec) {
            return Ok(());
        }
        let bases = rec.tryGetReadBases()?.unwrap_or_default();
        let quals = rec.tryGetBaseQualities()?.unwrap_or_default();
        let oq = rec.getOriginalBaseQualities()?;
        // The loop below for the common case. With at least as many bases as qualities the access
        // to `bases` cannot fail, and without original qualities nothing else is counted.
        if oq.is_none() && !self.INCLUDE_NO_CALLS && bases.len() >= quals.len() {
            for (&q, &base) in quals.iter().zip(bases) {
                if !SequenceUtil::isNoCall(base) {
                    count(&mut self.qCounts, q)?;
                }
            }
            return Ok(());
        }
        for (i, &q) in quals.iter().enumerate() {
            if self.INCLUDE_NO_CALLS
                || !SequenceUtil::isNoCall(
                    *bases.get(i).ok_or_else(|| bounds(i as i32, bases.len()))?,
                )
            {
                count(&mut self.qCounts, q)?;
                if let Some(original) = &oq {
                    count(
                        &mut self.oqCounts,
                        *original
                            .get(i)
                            .ok_or_else(|| bounds(i as i32, original.len()))?,
                    )?;
                }
            }
        }
        Ok(())
    }
    fn finish(&mut self) -> NativeResult<()> {
        let mut q = Histogram::withLabels("QUALITY", "COUNT_OF_Q");
        let mut oq = Histogram::withLabels("QUALITY", "COUNT_OF_OQ");
        for i in 0..128 {
            let key = QualityKey(i as i8);
            if self.qCounts[i] > 0 {
                q.incrementBy(key, self.qCounts[i] as f64);
            }
            if self.oqCounts[i] > 0 {
                oq.incrementBy(key, self.oqCounts[i] as f64);
            }
        }
        let mut metrics = MetricsFile::<QualityKey>::new();
        for header in self.options.headers.getHeaders() {
            metrics.addHeader(header.clone());
        }
        let empty = q.isEmpty() && oq.isEmpty();
        metrics.addHistogram(q);
        if !oq.isEmpty() {
            metrics.addHistogram(oq);
        }
        let output = write_metrics_file(&metrics, self.options.output)?;
        if empty {
            if self.options.chart.is_some() {
                lifecycle::log("QualityScoreDistribution")
                    .warn(["No valid bases found in input file. No plot will be produced."]);
            }
        } else {
            self.options.plot(
                output,
                &self.plotSubtitle,
                "qualityScoreDistribution.R",
                "qualityScoreDistribution.R",
            )?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn collector(include_no_calls: bool) -> QualityScoreDistribution<'static> {
        QualityScoreDistribution::new(CycleOutput::counts_only(false, false), include_no_calls)
    }
    fn read(bases: &[u8], quals: &[u8]) -> SAMRecord {
        let mut record = SAMRecord::new(None);
        record.setReadBases(bases.to_vec());
        record.setBaseQualities(quals.to_vec());
        record
    }
    /// Java's loop, one base after the other.
    fn java_loop(
        counts: &mut [i64; 128],
        include: bool,
        bases: &[u8],
        quals: &[u8],
    ) -> Result<(), String> {
        for (&base, &quality) in bases.iter().zip(quals) {
            if include || !SequenceUtil::isNoCall(base) {
                count(counts, quality).map_err(|e| e.to_string())?;
            }
        }
        Ok(())
    }

    #[test]
    fn failures_preserve_every_prior_count() {
        for len in 0..=40 {
            for bad in 0..=len {
                for invalid in [128, 200, 255] {
                    let quals: Vec<_> = (0..len)
                        .map(|i| if i == bad { invalid } else { i as u8 * 5 % 128 })
                        .collect();
                    let bases = vec![b'A'; len];
                    let mut expected = [0; 128];
                    let failure = java_loop(&mut expected, false, &bases, &quals);
                    assert_eq!(failure.is_err(), bad < len);
                    let mut actual = collector(false);
                    let result = actual.acceptRead(&read(&bases, &quals), None);
                    assert_eq!(result.map_err(|e| e.to_string()), failure);
                    assert_eq!(actual.qCounts, expected);
                }
            }
        }
    }

    #[test]
    fn no_calls_preserve_masked_errors_and_partial_counts() {
        let symbols = b"=ACMGRSVTWYHKDBN.n";
        for include in [false, true] {
            let mut expected = [0; 128];
            let mut actual = collector(include);
            for a in symbols {
                for b in symbols {
                    for quals in [
                        [0, 127],
                        [127, 127],
                        [128, 20],
                        [20, 128],
                        [255, 128],
                        [128, 255],
                    ] {
                        for len in [1, 2] {
                            let (bases, quals) = (&[*a, *b][..len], &quals[..len]);
                            let failure = java_loop(&mut expected, include, bases, quals);
                            let result = actual.acceptRead(&read(bases, quals), None);
                            assert_eq!(result.map_err(|e| e.to_string()), failure);
                            assert_eq!(actual.qCounts, expected);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn counts_match_across_tail_lengths_and_wrap() {
        let mut actual = collector(false);
        actual.qCounts[37] = i64::MAX - 1;
        let mut expected = actual.qCounts;
        for len in [
            0, 1, 2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 127, 128, 129, 151, 255, 256, 257, 1024,
        ] {
            for constant in [true, false] {
                let quals: Vec<_> = (0..len)
                    .map(|i| if constant { 37 } else { (i % 128) as u8 })
                    .collect();
                let bases = vec![b'C'; len];
                java_loop(&mut expected, false, &bases, &quals).unwrap();
                actual.acceptRead(&read(&bases, &quals), None).unwrap();
                assert_eq!(actual.qCounts, expected);
            }
        }
        assert!(actual.qCounts[37] < 0);
    }

    #[test]
    fn no_call_masks_invalid_quality_and_failure_preserves_earlier_counts() {
        let mut collector = collector(false);
        let first = read(b"ACGT", &[0, 20, 30, 127]);
        collector.acceptRead(&first, None).unwrap();
        let second = read(b"ANn.CGT", &[20, 128, 255, 254, 30, 128, 127]);
        let error = collector.acceptRead(&second, None).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("Index -128 out of bounds for length 128")
        );
        assert_eq!(collector.qCounts[20], 2);
        assert_eq!(collector.qCounts[30], 2);
        assert_eq!(collector.qCounts[127], 1);
        assert_eq!(collector.qCounts.iter().sum::<i64>(), 6);
    }
}
