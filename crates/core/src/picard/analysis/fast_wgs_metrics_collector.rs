//! Native implementation of picard.analysis.FastWgsMetricsCollector.
#![allow(non_snake_case)]
/*
 * The MIT License
 *
 * Copyright (c) 2016 The Broad Institute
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

use super::{
    abstract_wgs_metrics_collector::{
        AbstractWgsMetricsCollector, WgsIntervals, WgsPolicy, bump, impl_collector,
    },
    counter_manager::{Counter, CounterManager},
};
use crate::helpers::exceptions::{bounds, check_hash_code, null, record_error};
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequence,
    util::{AbstractLocusInfo, EdgingRecordAndOffset, EdgingRecordType, SequenceUtil},
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::collections::HashMap;

type Edge = EdgingRecordAndOffset;
type Locus = AbstractLocusInfo<Edge>;
const ARRAY_SIZE_PER_READ_LENGTH: i32 = 2000;
pub struct FastWgsMetricsCollector {
    pub base: AbstractWgsMetricsCollector,
    previousSequenceIndex: i32,
    counterManager: CounterManager,
    pileupSize: Counter,
    unfilteredDepthSize: Counter,
    readsNames: HashMap<Option<String>, Vec<Edge>>,
    batches: Option<Box<crate::helpers::wgs_threads::EdgeBatches>>,
}

/// Cloning an edge and taking its matching end event preserve the block.
/// Separate begin events for the same record remain distinct in the set.
fn same_begin(a: &Edge, b: &Edge) -> bool {
    std::ptr::eq(&**a, &**b)
}
fn byte(a: Option<&[u8]>, i: i32, msg: &'static str) -> JResult<u8> {
    let a = a.ok_or_else(|| null(msg))?;
    a.get(i as usize).copied().ok_or_else(|| bounds(i, a.len()))
}
impl FastWgsMetricsCollector {
    pub fn new(
        policy: Option<WgsPolicy>,
        coverageCap: i32,
        intervals: Option<WgsIntervals>,
    ) -> JResult<Self> {
        let base = AbstractWgsMetricsCollector::new(policy, coverageCap, intervals)?;
        let length = base.collectWgsMetrics.borrow().READ_LENGTH;
        let mut counterManager =
            CounterManager::new(length.wrapping_mul(ARRAY_SIZE_PER_READ_LENGTH), length);
        let pileupSize = counterManager.newCounter()?;
        let unfilteredDepthSize = counterManager.newCounter()?;
        Ok(Self {
            base,
            previousSequenceIndex: -1,
            counterManager,
            pileupSize,
            unfilteredDepthSize,
            readsNames: HashMap::new(),
            batches: None,
        })
    }
    pub(super) fn start_batches(&mut self) {
        self.batches = Some(Box::new(crate::helpers::wgs_threads::EdgeBatches::new(
            &self.base,
            self.pileupSize.clone(),
            self.unfilteredDepthSize.clone(),
        )));
    }

    fn finish_batches(&mut self) {
        if let Some(batches) = &mut self.batches {
            batches.finish(&mut self.base);
        }
    }

    pub fn addInfo(
        &mut self,
        info: Option<&Locus>,
        r: Option<&ReferenceSequence>,
        referenceBaseN: bool,
    ) -> JResult<()> {
        let info=info.ok_or_else(||null("Cannot invoke \"htsjdk.samtools.util.AbstractLocusInfo.getSequenceIndex()\" because \"info\" is null"))?;
        if self.previousSequenceIndex != info.getSequenceIndex() {
            self.finish_batches();
        }
        self.prepareCollector(info)?;
        if let Some(batches) = &mut self.batches
            && !batches.begin_locus(&mut self.base, info.getPosition())
        {
            self.finish_batches();
            self.batches = None;
        }
        for record in info.getRecordAndOffsets() {
            let name = record
                .getReadName()
                .map_err(record_error)?
                .map(str::to_owned);
            if record.getType() == EdgingRecordType::BEGIN {
                let set = self.readsNames.entry(name).or_default();
                if let Some(batches) = &mut self.batches {
                    if batches
                        .begin_read(record, r, |at, min| {
                            Some(set.len() > Self::excludeByQuality(set, at, min).ok()?)
                        })
                        .is_some()
                    {
                        // Decoding a malformed tag may fail only on its first
                        // access. Propagate that failure without retrying.
                        check_hash_code(record.getRecord())?;
                        set.push(record.clone());
                        continue;
                    }
                    batches.finish(&mut self.base);
                    self.batches = None;
                }
                Self::processRecord(
                    &mut self.base,
                    &self.unfilteredDepthSize,
                    &self.pileupSize,
                    info.getPosition(),
                    r,
                    record,
                    set,
                )?;
            } else {
                self.removeRecordFromMap(record, name);
            }
        }
        if let Some(batches) = &mut self.batches {
            batches.end_locus(!referenceBaseN);
        } else if !referenceBaseN {
            let size = self.pileupSize.get(info.getPosition())?;
            let depth = size.min(self.base.coverageCap);
            if depth < size {
                self.base.basesExcludedByCapping = self
                    .base
                    .basesExcludedByCapping
                    .wrapping_add(i64::from(size.wrapping_sub(self.base.coverageCap)))
            }
            bump(&mut self.base.highQualityDepthHistogramArray, depth)?;
            bump(
                &mut self.base.unfilteredDepthHistogramArray,
                self.unfilteredDepthSize.get(info.getPosition())?,
            )?;
        }
        Ok(())
    }
    fn processRecord(
        base: &mut AbstractWgsMetricsCollector,
        unfilteredDepthSize: &Counter,
        pileupSize: &Counter,
        _position: i32,
        r: Option<&ReferenceSequence>,
        record: &Edge,
        set: &mut Vec<Edge>,
    ) -> JResult<()> {
        let mut processedLoci = base.counter;
        let qualities = record.getBaseQualities().map_err(record_error)?;
        let bases = record.getRecord().tryGetReadBases().map_err(record_error)?;
        for i in 0..record.getLength() {
            let index = i.wrapping_add(record.getRefPos());
            if base.isReferenceBaseN(index, r)? {
                continue;
            }
            let offset = i.wrapping_add(record.getOffset());
            let quality = i32::from(byte(
                qualities,
                offset,
                "Cannot load from byte/boolean array because \"qualities\" is null",
            )? as i8);
            if quality <= 2 {
                base.basesExcludedByBaseq = base.basesExcludedByBaseq.wrapping_add(1);
            } else {
                if unfilteredDepthSize.get(index)? < base.coverageCap {
                    bump(&mut base.unfilteredBaseQHistogramArray, quality)?;
                    unfilteredDepthSize.increment(index)?;
                }
                let min = base.collectWgsMetrics.borrow().MINIMUM_BASE_QUALITY;
                if quality < min
                    || SequenceUtil::isNoCall(byte(
                        bases,
                        offset,
                        "Cannot load from byte/boolean array because \"bases\" is null",
                    )?)
                {
                    base.basesExcludedByBaseq = base.basesExcludedByBaseq.wrapping_add(1);
                } else {
                    let excluded = Self::excludeByQuality(set, index, min)?;
                    if set.len() > excluded {
                        base.basesExcludedByOverlap = base.basesExcludedByOverlap.wrapping_add(1);
                    } else {
                        pileupSize.increment(index)?;
                    }
                }
            }
            processedLoci = processedLoci.wrapping_add(1);
            if base.isTimeToStop(processedLoci) {
                break;
            }
        }
        // Picard adds the record to a HashSet.
        check_hash_code(record.getRecord())?;
        if !set.iter().any(|x| same_begin(x, record)) {
            set.push(record.clone())
        }
        Ok(())
    }
    fn removeRecordFromMap(&mut self, record: &Edge, name: Option<String>) {
        if let Some(set) = self.readsNames.get_mut(&name) {
            if set.len() == 1 {
                self.readsNames.remove(&name);
            } else if let Some(start) = record.getStart() {
                set.retain(|x| !same_begin(x, start))
            }
        }
    }
    fn prepareCollector(&mut self, info: &Locus) -> JResult<()> {
        if self.previousSequenceIndex != info.getSequenceIndex() {
            self.readsNames.clear();
            self.counterManager.clear();
            self.previousSequenceIndex = info.getSequenceIndex();
        }
        self.counterManager.checkOutOfBounds(info.getPosition())
    }
    fn excludeByQuality(set: &[Edge], position: i32, min: i32) -> JResult<usize> {
        let mut bsq = 0;
        for record in set {
            if position.wrapping_sub(record.getRefPos()) >= record.getLength()
                || i32::from(record.getBaseQualityAt(position).map_err(record_error)?) < min
            {
                bsq += 1;
            }
        }
        Ok(bsq)
    }
}
impl_collector!(FastWgsMetricsCollector, Locus);

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{BAMRecordCodec, SAMFileHeader, SAMSequenceRecord};

    #[test]
    fn a_batch_leaves_every_error_to_the_direct_path() {
        crate::helpers::wgs_threads::tests::a_guard_leaves_every_error(|record| {
            let policy = Some(WgsPolicy::default());
            let mut c = FastWgsMetricsCollector::new(policy, 500, None).unwrap();
            c.start_batches();
            let FastWgsMetricsCollector { base, batches, .. } = &mut c;
            let batches = batches.as_mut().unwrap();
            assert!(batches.begin_locus(base, 1));
            let reference = ReferenceSequence::new("c", 0, b"A".repeat(500));
            let Ok(edge) = Edge::createBeginRecord(record.clone(), 0, 2, 1) else {
                return record;
            };
            batches.begin_read(&edge, Some(&reference), |_, _| Some(false));
            record
        });
    }

    /// Observed with Picard and VALIDATION_STRINGENCY=SILENT.
    #[test]
    fn a_damaged_record_fails_like_its_getters() {
        let mut header = SAMFileHeader::new();
        let sequence = SAMSequenceRecord::new("c", 2).unwrap();
        header.addSequence(sequence.clone()).unwrap();
        let header = std::sync::Arc::new(header);
        let array = "java.lang.ArrayIndexOutOfBoundsException";
        for (name, length, class, message) in [
            (
                2,
                4,
                array,
                "arraycopy: last source index 12 out of bounds for byte[9]",
            ),
            (
                200,
                2,
                "java.lang.StringIndexOutOfBoundsException",
                "offset 0, count 199, length 9",
            ),
        ] {
            // Name, 2M, two bases and qualities.
            let mut data = b"r\0".to_vec();
            data.extend_from_slice(&32_i32.to_le_bytes());
            data.extend_from_slice(&[0x11, 30, 30]);
            let mut frame = (32 + data.len() as i32).to_le_bytes().to_vec();
            for field in [0_i32, 0, (60 << 8) | name, 1, length, -1, -1, 0] {
                frame.extend_from_slice(&field.to_le_bytes());
            }
            frame.extend_from_slice(&data);
            for threads in [false, true] {
                let record = BAMRecordCodec::decode_spill(&mut frame.as_slice(), &header);
                let record = record.unwrap().unwrap();
                let mut locus = Locus::new(sequence.clone(), 1);
                locus.add(Edge::createBeginRecord(record, 0, 2, 1).unwrap());
                let reference = ReferenceSequence::new("c", 0, b"AA".to_vec());
                let mut c =
                    FastWgsMetricsCollector::new(Some(WgsPolicy::default()), 2, None).unwrap();
                if threads {
                    c.start_batches();
                }
                let failure = c.addInfo(Some(&locus), Some(&reference), false);
                let failure = failure.unwrap_err();
                assert_eq!(failure.class, class);
                assert_eq!(failure.message, Some(message.into()));
            }
        }
    }

    #[test]
    fn begin_propagates_first_tag_failure() {
        let mut header = SAMFileHeader::new();
        let sequence = SAMSequenceRecord::new("c", 2).unwrap();
        header.addSequence(sequence.clone()).unwrap();
        // Name, 2M, two bases and qualities, then an unterminated Z tag.
        let mut data = b"r\0".to_vec();
        data.extend_from_slice(&32_i32.to_le_bytes());
        data.extend_from_slice(&[0x11, 30, 30]);
        data.extend_from_slice(b"ZZZx");
        // Read a BAM frame lazily so the first tag access happens in addInfo.
        let mut frame = (32 + data.len() as i32).to_le_bytes().to_vec();
        for field in [0_i32, 0, (60 << 8) | 2, 1, 2, -1, -1, 0] {
            frame.extend_from_slice(&field.to_le_bytes());
        }
        frame.extend_from_slice(&data);
        let record =
            BAMRecordCodec::decode_spill(&mut frame.as_slice(), &std::sync::Arc::new(header))
                .unwrap()
                .unwrap();
        let mut locus = Locus::new(sequence, 1);
        locus.add(Edge::createBeginRecord(record, 0, 2, 1).unwrap());
        let reference = ReferenceSequence::new("c", 0, b"AA".to_vec());
        let mut c = FastWgsMetricsCollector::new(Some(WgsPolicy::default()), 2, None).unwrap();
        c.start_batches();
        let failure = c
            .addInfo(Some(&locus), Some(&reference), false)
            .unwrap_err();
        assert_eq!(failure.class, "htsjdk.samtools.SAMFormatException");
        assert_eq!(
            failure.message,
            Some("Null-terminated string tag value is not null terminated.".into())
        );
    }
}
