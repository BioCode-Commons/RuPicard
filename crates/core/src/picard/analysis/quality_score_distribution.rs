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
use super::single_pass_sam_program::{CycleOutput, SinglePassCollector};
use super::single_pass_sam_program::{PackedCollector, PackedQuality, QualityProjection};
use crate::picard::analysis::single_pass_sam_program::MetricsRead;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, reference::ReferenceSequence};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricHistogramKey, MetricsFile},
    util::{FormatUtil, Histogram, HistogramKey, IOUtil, SequenceUtil},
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
    qCounts: [[i64; 128]; 4],
    oqCounts: [i64; 128],
    paired: Box<[[u16; 4]; 4096]>,
    words: usize,
    plotSubtitle: String,
}
impl<'a> QualityScoreDistribution<'a> {
    pub fn new(options: CycleOutput<'a>, include_no_calls: bool) -> Self {
        Self {
            options,
            INCLUDE_NO_CALLS: include_no_calls,
            qCounts: [[0; 128]; 4],
            oqCounts: [0; 128],
            paired: Box::new([[0; 4]; 4096]),
            words: 0,
            plotSubtitle: String::new(),
        }
    }
    // Consecutive bases frequently have identical quality scores. Separate
    // counters break the chain of dependent writes to that single bin.
    // Only the pre-checked path can use these masked array indices.
    fn count_checked(&mut self, values: &[u8]) {
        let (chunks, tail) = values.as_chunks::<4>();
        for chunk in chunks {
            for (lane, &quality) in self.qCounts.iter_mut().zip(chunk) {
                let bin = &mut lane[usize::from(quality & 127)];
                *bin = bin.wrapping_add(1);
            }
        }
        for &quality in tail {
            let bin = &mut self.qCounts[0][usize::from(quality & 127)];
            *bin = bin.wrapping_add(1);
        }
    }
    // A pair contributes once to each marginal, including equal scores.
    // Fold into the Java long counters before testing their sign.
    fn flush_pairs(&mut self) {
        if self.words == 0 {
            return;
        }
        let counts = &mut self.qCounts[0];
        for (key, lanes) in self.paired.iter_mut().enumerate() {
            let total = lanes.iter().map(|&n| i64::from(n)).sum::<i64>();
            counts[key & 63] = counts[key & 63].wrapping_add(total);
            counts[key >> 6] = counts[key >> 6].wrapping_add(total);
            *lanes = [0; 4];
        }
        self.words = 0;
    }

    fn quality_count(&self, index: usize) -> i64 {
        // Combine the Java long counts before the sign check and conversion
        // to floating point. Repeated calls must not consume pending counts.
        let mut total = self
            .qCounts
            .iter()
            .fold(0_i64, |sum, lane| sum.wrapping_add(lane[index]));
        // A read before finish (including after an invalid quality) must
        // see both positions of every pending pair. Equal scores count twice.
        if self.words != 0 && index < 64 {
            for other in 0..64 {
                for &value in self.paired[(other << 6) | index]
                    .iter()
                    .chain(&self.paired[(index << 6) | other])
                {
                    total = total.wrapping_add(i64::from(value));
                }
            }
        }
        total
    }
    // The sign of each Java byte is its top bit. Validate eight qualities
    // per word before their counter updates. If a sign bit is set, resume
    // the scalar loop at this word to retain the first error and all prior
    // counts. No assumption about alignment or byte order is required.
    fn count_packed(&mut self, qualities: &[u8]) -> NativeResult<()> {
        const SIGN_BITS: u64 = 0x8080_8080_8080_8080;
        let (words, tail) = qualities.as_chunks::<8>();
        // Each word increments at most one counter per lane. Reserving
        // the full batch keeps the bound valid on errors and short tails.
        const LIMIT: usize = u16::MAX as usize;
        let batch = words.len() <= LIMIT;
        if batch {
            if words.len() > LIMIT - self.words {
                self.flush_pairs();
            }
            self.words += words.len();
        }
        for word in words {
            let x = u64::from_le_bytes(*word);
            if batch && x & 0xc0c0_c0c0_c0c0_c0c0 == 0 {
                // Four independent 12-bit keys for qualities in 0..64.
                let keys = (x & 0x003f_003f_003f_003f) | ((x >> 2) & 0x0fc0_0fc0_0fc0_0fc0);
                for lane in [0, 1, 2, 3] {
                    let key = ((keys >> (lane * 16)) & 4095) as usize;
                    self.paired[key][lane] += 1;
                }
                continue;
            }
            if x & SIGN_BITS != 0 {
                for &q in word {
                    count(&mut self.qCounts[0], q)?;
                }
                unreachable!("a negative byte must fail the bounds check")
            }
            for (i, &q) in word.iter().enumerate() {
                let bin = &mut self.qCounts[i % 4][usize::from(q & 127)];
                *bin = bin.wrapping_add(1);
            }
        }
        for &q in tail {
            count(&mut self.qCounts[0], q)?;
        }
        Ok(())
    }
    // The reader already checked the scalar tag list. A pending quality
    // slice also proves the packed bases have not been exposed or edited.
    // An OQ tag, a missing quality array or an uncertain layout falls back
    // to the ordinary getters, including their original error order.
    fn final_qualities(rec: &SAMRecord) -> Option<(&[u8], &[u8])> {
        let quals = rec.pending_bam_qualities()?;
        if quals.is_empty() || !rec.pending_bam_tags_absent(&[i16::from_le_bytes(*b"OQ")]) {
            return None;
        }
        let raw = rec.getVariableBinaryRepresentation()?;
        let tags = usize::try_from(rec.getAttributesBinarySize()).ok()?;
        let end = raw.len().checked_sub(tags)?.checked_sub(quals.len())?;
        let start = end.checked_sub(quals.len().div_ceil(2))?;
        Some((raw.get(start..end)?, quals))
    }

    // In packed BAM the only no-call is nibble 15. A nonzero unused
    // tail nibble can enter the checked loop but never contributes a base.
    fn accumulate_packed(&mut self, packed: &[u8], quals: &[u8]) -> NativeResult<()> {
        let has_no_calls = !self.INCLUDE_NO_CALLS
            && packed.iter().fold(false, |found, &byte| {
                found | (byte >= 0xf0) | ((byte & 15) == 15)
            });
        if !has_no_calls {
            return self.count_packed(quals);
        }
        // Keep the same first invalid quality and the same partial counts.
        for (i, &quality) in quals.iter().enumerate() {
            let byte = packed[i / 2];
            let code = if i & 1 == 0 { byte >> 4 } else { byte & 15 };
            if self.INCLUDE_NO_CALLS || code != 15 {
                count(&mut self.qCounts[0], quality)?;
            }
        }
        Ok(())
    }

    fn accumulate(&mut self, bases: &[u8], quals: &[u8], oq: Option<&[u8]>) -> NativeResult<()> {
        // Select the common BAM path once per record. Keep the checked
        // loop for short base arrays so the first failing index is unchanged.
        if oq.is_none() && !self.INCLUDE_NO_CALLS && bases.len() >= quals.len() {
            // Reject any signed negative quality or no-call before touching
            // counters. On a clean read the index is always in 0..128.
            let checked = quals.iter().zip(bases).fold(false, |slow, (&q, &base)| {
                slow | (q >= 128) | SequenceUtil::isNoCall(base)
            });
            if !checked {
                self.count_checked(quals);
                return Ok(());
            }
            for (&q, &base) in quals.iter().zip(bases) {
                if !SequenceUtil::isNoCall(base) {
                    count(&mut self.qCounts[0], q)?;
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
                count(&mut self.qCounts[0], q)?;
                if let Some(original) = oq {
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
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        self.options.validate()
    }
}
fn bounds(index: i32, length: usize) -> JavaException {
    JavaException {
        class: "java.lang.ArrayIndexOutOfBoundsException",
        message: Some(format!("Index {index} out of bounds for length {length}").into()),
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
impl PackedCollector for QualityScoreDistribution<'_> {
    fn accept_packed(&mut self, read: &PackedQuality<'_>) -> NativeResult<()> {
        self.accumulate_packed(read.packed, read.qualities)
    }
}
impl SinglePassCollector for QualityScoreDistribution<'_> {
    fn accepts_final_qualities(&self) -> bool {
        true
    }
    fn accepts_ordered_bam(&self) -> bool {
        true
    }
    fn quality_projection(&mut self) -> Option<QualityProjection<'_>> {
        Some(QualityProjection { collector: self })
    }
    fn setup(&mut self, header: &SAMFileHeader, _samFile: &str) -> NativeResult<()> {
        IOUtil::assertFileIsWritable(self.options.output)?;
        // Picard only replaces the subtitle for a single read group.
        // Recheck chart writability on every setup, including reused collectors.
        let subtitle = self.options.subtitle(header)?;
        if header.getReadGroups().len() == 1 {
            self.plotSubtitle = subtitle;
        }
        Ok(())
    }
    fn acceptRead(
        &mut self,
        rec: &SAMRecord,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.accept_cached(&MetricsRead::new(rec), _reference)
    }
    fn accept_cached(
        &mut self,
        read: &MetricsRead<'_>,
        _reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        let rec = read.record;
        if self.options.skip(rec) {
            return Ok(());
        }
        if read.final_quality_scan
            && read.is_fresh()
            && let Some((bases, quals)) = Self::final_qualities(rec)
        {
            return self.accumulate_packed(bases, quals);
        }
        let tags = read.tags_with_bases();
        let bases = tags
            .and_then(|t| t.bases)
            .or_else(|| rec.getReadBases())
            .unwrap_or_default();
        let quals = tags
            .and_then(|t| t.qualities)
            .or_else(|| rec.getBaseQualities())
            .unwrap_or_default();
        let oq = if tags.is_none() {
            rec.getOriginalBaseQualities()
                .map_err(super::histogram_generator::record_error)?
        } else {
            None
        };
        self.accumulate(bases, quals, oq.as_deref())
    }
    fn finish(&mut self) -> NativeResult<()> {
        self.flush_pairs();
        let mut q = Histogram::withLabels("QUALITY", "COUNT_OF_Q");
        let mut oq = Histogram::withLabels("QUALITY", "COUNT_OF_OQ");
        for i in 0..128 {
            let key = QualityKey(i as i8);
            let total = self.quality_count(i);
            if total > 0 {
                q.incrementBy(key, total as f64);
            }
            if self.oqCounts[i] > 0 {
                oq.incrementBy(key, self.oqCounts[i] as f64);
            }
        }
        let mut metrics = MetricsFile::<QualityKey>::new();
        for header in self.options.headers.getHeaders() {
            metrics.addHeader(header.clone());
        }
        let plot = !q.isEmpty() || !oq.isEmpty();
        metrics.addHistogram(q);
        if !oq.isEmpty() {
            metrics.addHistogram(oq);
        }
        metrics.writeFile(self.options.output)?;
        if self.options.chart.is_some() && !plot {
            ruhtsjdk::htsjdk::samtools::util::Log::getInstance(
                "picard.analysis.QualityScoreDistribution",
            )
            .warn(["No valid bases found in input file. No plot will be produced."]);
        } else if plot {
            self.options.plot(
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

    fn collector() -> QualityScoreDistribution<'static> {
        QualityScoreDistribution::new(
            CycleOutput {
                input: "input",
                output: "output",
                chart: None,
                aligned_only: false,
                pf_only: false,
                headers: MetricsFile::new(),
            },
            false,
        )
    }

    #[test]
    fn chunk_failures_preserve_every_prior_count() {
        for len in 0..=40 {
            for bad in 0..=len {
                for invalid in [128, 200, 255] {
                    let quals: Vec<_> = (0..len)
                        .map(|i| {
                            if i == bad {
                                invalid
                            } else {
                                (i * 5 % 128) as u8
                            }
                        })
                        .collect();
                    let mut expect = collector();
                    let mut trial = collector();
                    let a = expect.accumulate(&vec![b'A'; len], &quals, None);
                    let b = trial.count_packed(&quals);
                    assert_eq!(
                        a.err().map(|e| e.to_string()),
                        b.err().map(|e| e.to_string())
                    );
                    for i in 0..128 {
                        assert_eq!(expect.quality_count(i), trial.quality_count(i));
                    }
                }
            }
        }
    }
    #[test]
    fn chunk_totals_wrap_before_sign_check_and_output() {
        let mut fast = collector();
        let mut scalar = [0_i64; 128];
        fast.qCounts[0][37] = i64::MAX - 1;
        scalar[37] = i64::MAX - 1;
        for len in [7, 8, 9, 15, 16, 17, 149, 150, 151, 152, 153, 1027] {
            let values = vec![37; len];
            fast.count_packed(&values).unwrap();
            for q in values {
                count(&mut scalar, q).unwrap();
            }
            assert_eq!(fast.quality_count(37), scalar[37]);
        }
    }
    #[test]
    fn packed_no_calls_preserve_masked_errors_and_partial_counts() {
        let symbols = b"=ACMGRSVTWYHKDBN";
        for include in [false, true] {
            let mut expected = collector();
            let mut actual = collector();
            expected.INCLUDE_NO_CALLS = include;
            actual.INCLUDE_NO_CALLS = include;
            for code in 0_u8..=255 {
                let bases = [symbols[(code >> 4) as usize], symbols[(code & 15) as usize]];
                for len in [1, 2] {
                    for quals in [
                        [0, 127],
                        [127, 127],
                        [128, 20],
                        [20, 128],
                        [255, 128],
                        [128, 255],
                    ] {
                        let a = expected.accumulate(&bases[..len], &quals[..len], None);
                        let b = actual.accumulate_packed(&[code], &quals[..len]);
                        assert_eq!(
                            a.err().map(|e| e.to_string()),
                            b.err().map(|e| e.to_string())
                        );
                        for k in 0..128 {
                            assert_eq!(expected.quality_count(k), actual.quality_count(k));
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn checked_counts_match_scalar_counts_across_tail_lengths() {
        let mut fast = collector();
        let mut scalar = [0_i64; 128];
        for len in [
            0, 1, 2, 3, 4, 5, 7, 8, 127, 128, 129, 151, 255, 256, 257, 1024,
        ] {
            for constant in [true, false] {
                let values: Vec<u8> = (0..len)
                    .map(|i| if constant { 37 } else { (i % 128) as u8 })
                    .collect();
                fast.count_checked(&values);
                for q in values {
                    count(&mut scalar, q).unwrap();
                }
                for (i, &value) in scalar.iter().enumerate() {
                    assert_eq!(fast.quality_count(i), value);
                }
            }
        }
    }

    #[test]
    fn checked_and_scalar_counts_wrap_before_sign_and_float_conversion() {
        let mut fast = collector();
        fast.qCounts[0][17] = i64::MAX - 2;
        fast.count_checked(&[17; 4]);
        assert_eq!(fast.quality_count(17), i64::MIN + 1);
        assert_eq!(fast.quality_count(17), i64::MIN + 1);
        count(&mut fast.qCounts[0], 17).unwrap();
        assert_eq!(fast.quality_count(17), i64::MIN + 2);
        count(&mut fast.qCounts[0], 17).unwrap();
        assert_eq!(fast.qCounts[0][17], i64::MIN);
        assert_eq!(fast.quality_count(17), i64::MIN + 3);
        fast.qCounts[0][17] = -3;
        assert_eq!(fast.quality_count(17), 0);
    }

    #[test]
    fn no_call_masks_invalid_quality_and_failure_preserves_earlier_counts() {
        let options = CycleOutput {
            input: "input",
            output: "output",
            chart: None,
            aligned_only: false,
            pf_only: false,
            headers: MetricsFile::new(),
        };
        let mut collector = QualityScoreDistribution::new(options, false);
        let mut record = SAMRecord::new(None);
        record.setReadBases(b"ACGT".to_vec());
        record.setBaseQualities(vec![0, 20, 30, 127]);
        collector.acceptRead(&record, None).unwrap();
        record.setReadBases(b"ANn.CGT".to_vec());
        record.setBaseQualities(vec![20, 128, 255, 254, 30, 128, 127]);
        let error = collector.acceptRead(&record, None).unwrap_err();
        assert!(
            error
                .to_string()
                .contains("Index -128 out of bounds for length 128")
        );
        assert_eq!(collector.quality_count(20), 2);
        assert_eq!(collector.quality_count(30), 2);
        assert_eq!(collector.quality_count(127), 1);
        assert_eq!((0..128).map(|k| collector.quality_count(k)).sum::<i64>(), 6);
    }
}
