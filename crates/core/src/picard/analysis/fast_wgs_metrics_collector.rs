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
        AbstractWgsMetricsCollector, WgsIntervals, WgsPolicy, bounds, bump, error, impl_collector,
        null,
    },
    counter_manager::{Counter, CounterManager},
};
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
        })
    }
    pub fn addInfo(
        &mut self,
        info: Option<&Locus>,
        r: Option<&ReferenceSequence>,
        referenceBaseN: bool,
    ) -> JResult<()> {
        let info=info.ok_or_else(||null("Cannot invoke \"htsjdk.samtools.util.AbstractLocusInfo.getSequenceIndex()\" because \"info\" is null"))?;
        self.prepareCollector(info)?;
        for record in info.getRecordAndOffsets() {
            let name = record.getReadName().map(str::to_owned);
            if record.getType() == EdgingRecordType::BEGIN {
                let set = self.readsNames.entry(name).or_default();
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
        if !referenceBaseN {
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
        let qualities = record.getBaseQualities();
        let bases = record.getRecord().getReadBases();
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
                || i32::from(record.getBaseQualityAt(position).map_err(|m| {
                    error(
                        if m.starts_with("Cannot ") {
                            "java.lang.NullPointerException"
                        } else {
                            "java.lang.IllegalArgumentException"
                        },
                        m,
                    )
                })?) < min
            {
                bsq += 1;
            }
        }
        Ok(bsq)
    }
}
impl_collector!(FastWgsMetricsCollector, Locus);
