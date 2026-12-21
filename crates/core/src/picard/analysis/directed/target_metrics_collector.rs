//! Port of `picard/analysis/directed/TargetMetricsCollector.java` (owner: T18).

use ruhtsjdk::htsjdk::samtools::{
    CigarOperator, SAMRecord, SAMRecordError, SAMUtils,
    reference::ReferenceSequenceFile,
    util::{Histogram, Interval, IntervalList, OverlapDetector, SequenceUtil},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    arguments::{self, Target},
    functions,
    runtime::{self, Level},
};

use super::collect_targeted_metrics::Settings;
use super::collect_targeted_metrics::pending_target::{Metrics, Output, THRESHOLDS, Table};
use crate::helpers::hts_records::exception;
use crate::picard::analysis::theoretical_sensitivity;
use crate::picard::picard_exception::picard_exception;

const CLASS: &str = "picard.analysis.directed.TargetMetricsCollector";

struct Coverage {
    interval: Interval,
    gc: Option<f64>,
    high: Vec<i32>,
    unfiltered: Vec<i32>,
    reads: i64,
}

impl Coverage {
    fn contig(&self) -> &str {
        self.interval.getContig().unwrap_or_default()
    }
    fn name(&self) -> &str {
        self.interval.getName().unwrap_or("null")
    }

    fn record(&mut self, offset: usize, quality: usize, high: bool, m: &mut Metrics, cap: usize) {
        let depth = &mut self.unfiltered[offset];
        if *depth < i32::MAX - 1 {
            *depth += 1;
        }
        if *depth as usize <= cap {
            m.qualities[quality] += 1;
        }
        m.uncapped[quality] += 1;
        if high && self.high[offset] < i32::MAX - 1 {
            self.high[offset] += 1;
        }
    }
}

// Read the constant list from the pinned carrier. Only a boolean is
// observable from AdapterUtility, so duplicate kmers need no set ordering.
struct Adapters(Vec<[u8; 16]>);

impl Adapters {
    fn load<T: Transport>(ch: &mut Channel<T>) -> Result<Self, Fault> {
        let Value::List(seqs) = arguments::field_get(
            ch,
            Target::Static,
            "picard.analysis.AdapterUtility",
            "DEFAULT_ADAPTER_SEQUENCE",
        )?
        else {
            return Err(Fault::Internal("missing default adapters".into()));
        };
        let mut kmers = Vec::new();
        for seq in seqs {
            let Value::Str(seq) = seq else {
                return Err(Fault::Internal("non-string adapter".into()));
            };
            for kmer in seq.to_string_lossy().as_bytes().windows(16) {
                if kmer.iter().filter(|&&b| b == b'N').count() <= 1 {
                    kmers.push(std::array::from_fn(|i| kmer[i]));
                    kmers.push(std::array::from_fn(|i| {
                        SequenceUtil::complement(kmer[15 - i])
                    }));
                }
            }
        }
        Ok(Self(kmers))
    }

    fn matches(&self, read: &SAMRecord) -> bool {
        if read.getMappingQuality() != 0 {
            return false;
        }
        let bases = read.getReadBases().unwrap_or_default();
        if bases.len() < 16 {
            return false;
        }
        let prefix: [u8; 16] = std::array::from_fn(|i| {
            if read.getReadNegativeStrandFlag() {
                SequenceUtil::complement(bases[bases.len() - 1 - i])
            } else {
                bases[i]
            }
        });
        self.0.iter().any(|kmer| {
            kmer.iter()
                .zip(prefix)
                .filter(|&(&b, r)| !SequenceUtil::basesEqual(b, r))
                .take(2)
                .count()
                <= 1
        })
    }
}

fn detector(intervals: &[Interval], distance: i32) -> Result<OverlapDetector<usize>, Fault> {
    let mut index = OverlapDetector::new(-distance, 0);
    index
        .addAll(&(0..intervals.len()).collect::<Vec<_>>(), intervals)
        .map_err(Fault::Internal)?;
    Ok(index)
}

pub(super) struct Collector {
    settings: Settings,
    probes: IntervalList,
    probe_index: OverlapDetector<usize>,
    target_index: OverlapDetector<usize>,
    coverage: Vec<Coverage>,
    original_count: usize,
    adapters: Adapters,
    pub metrics: Metrics,
}

impl Collector {
    pub fn new<T: Transport>(
        ch: &mut Channel<T>,
        settings: Settings,
        name: JavaString,
        targets: &IntervalList,
        probes: &IntervalList,
        mut reference: Option<Box<dyn ReferenceSequenceFile>>,
    ) -> Result<Self, Fault> {
        let probes = probes.uniqued().map_err(Fault::Internal)?;
        let probe_index = detector(probes.getIntervals(), settings.near)?;
        let unique = targets.uniqued().map_err(Fault::Internal)?;
        let target_index = detector(unique.getIntervals(), 0)?;
        let metrics = Metrics {
            name,
            probe_size: Interval::countBases(probes.getIntervals()),
            target_size: Interval::countBases(unique.getIntervals()),
            genome: probes
                .getHeader()
                .getSequenceDictionary()
                .getSequences()
                .iter()
                .map(|s| i64::from(s.getSequenceLength()))
                .sum(),
            qualities: vec![0; 127],
            uncapped: vec![0; 127],
            depths: vec![0; settings.cap],
            ..Metrics::default()
        };
        let mut coverage = Vec::new();
        for interval in unique.getIntervals() {
            let length = usize::try_from(interval.length())
                .map_err(|_| Fault::Internal("negative interval length".into()))?;
            let gc = if let Some(fasta) = &mut reference {
                let sequence = fasta
                    .getSubsequenceAt(
                        interval.getContig().unwrap_or_default(),
                        interval.getStart().into(),
                        interval.getEnd().into(),
                    )
                    .map_err(|e| {
                        exception(ch, e.getClassName(), e.getMessage().map(str::to_owned))
                    })?
                    .ok_or_else(|| Fault::Internal("reference subsequence unavailable".into()))?;
                Some(SequenceUtil::calculateGc(sequence.getBases()))
            } else {
                None
            };
            coverage.push(Coverage {
                interval: interval.clone(),
                gc,
                high: vec![0; length],
                unfiltered: vec![0; length],
                reads: 0,
            });
        }
        Ok(Self {
            settings,
            probes,
            probe_index,
            target_index,
            coverage,
            original_count: targets.getIntervals().len(),
            adapters: Adapters::load(ch)?,
            metrics,
        })
    }

    pub fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &mut SAMRecord,
    ) -> Result<(), Fault> {
        if rec.isSecondaryAlignment() {
            return Ok(());
        }
        let record_error = |ch: &mut Channel<T>, e: SAMRecordError| {
            exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
        };
        let primary = !rec.getSupplementaryAlignmentFlag();
        let mapped = !rec.getReadUnmappedFlag();
        let paired = rec.getReadPairedFlag()
            && mapped
            && !rec.getMateUnmappedFlag().map_err(|e| record_error(ch, e))?
            && primary;
        let blocks = if mapped {
            rec.getAlignmentBlocks().map_err(|e| record_error(ch, e))?
        } else {
            &[]
        };
        let aligned = i64::from(
            blocks
                .iter()
                .fold(0i32, |n, b| n.wrapping_add(b.getLength())),
        );
        let m = &mut self.metrics;
        let unique = !rec.getDuplicateReadFlag();
        if primary {
            m.reads += 1;
        }
        if rec.getReadFailsVendorQualityCheckFlag() {
            return Ok(());
        }
        if primary {
            m.pf += 1;
            m.bases += i64::from(rec.getReadLength());
            m.unique += i64::from(unique);
            m.unique_mapped += i64::from(unique && mapped);
        }
        if !mapped {
            return Ok(());
        }
        m.aligned += aligned;
        if unique {
            m.unique_aligned += aligned;
        }
        let read = Interval::new(
            rec.getReferenceName(),
            rec.getAlignmentStart(),
            rec.getAlignmentEnd().map_err(|e| record_error(ch, e))?,
        );
        let targets = self.target_index.getOverlaps(&read);
        let probes = self.probe_index.getOverlaps(&read);
        // All probe and target intervals are uniqued. Probe intersections
        // add independently. At most one target can own a given position.
        if probes.is_empty() {
            m.off += aligned;
        } else {
            if paired && rec.getFirstOfPairFlag().map_err(|e| record_error(ch, e))? {
                m.pairs += 1;
                m.unique_pairs += i64::from(unique);
            }
            let mut on = 0;
            for index in probes {
                let probe = &self.probes.getIntervals()[index];
                for b in blocks {
                    let start = b.getReferenceStart().max(probe.getStart());
                    let end = b
                        .getReferenceStart()
                        .wrapping_add(b.getLength() - 1)
                        .min(probe.getEnd());
                    on += (i64::from(end) - i64::from(start) + 1).max(0);
                }
            }
            m.on += on;
            m.near += aligned - on;
        }
        if !unique {
            m.duplicates += aligned;
            return Ok(());
        }
        if self.adapters.matches(rec) {
            m.adapters += aligned;
            return Ok(());
        }
        let s = &self.settings;
        if rec.getMappingQuality() < s.mapq {
            m.low_mapq += aligned;
            return Ok(());
        }

        let clipped;
        let read = if s.clip {
            let n = SAMUtils::getNumOverlappingAlignedBasesToClip(rec)
                .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
            clipped = SAMUtils::clipOverlappingAlignedBasesBy(rec, n, true)
                .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
            m.overlap += f64::from(n);
            if clipped.getReadUnmappedFlag() {
                return Ok(());
            }
            clipped.as_ref()
        } else {
            &*rec
        };
        let qualities = read.getBaseQualities().unwrap_or_default();
        let mut offset = 0;
        let mut pos = read.getAlignmentStart();
        // CIGAR traversal is monotone. Remember only the last target for
        // which this read has already contributed high-quality coverage.
        let mut counted = None;
        for elem in read
            .getCigar()
            .map_err(|e| record_error(ch, e))?
            .getCigarElements()
        {
            let op = elem.getOperator();
            let length = elem.getLength();
            if !op.isAlignment() && !(s.indels && op.isIndel()) {
                if op.consumesReadBases() {
                    offset += length as usize;
                }
                if op.consumesReferenceBases() {
                    pos = pos.wrapping_add(length);
                }
                continue;
            }
            for _ in 0..length {
                let Some(&q) = qualities.get(offset) else {
                    return Err(bounds(ch, offset, qualities.len()));
                };
                let q = i32::from(q as i8);
                let high = q >= s.baseq;
                let hit = targets.iter().copied().find(|&idx| {
                    let i = &self.coverage[idx].interval;
                    i.getStart() <= pos && pos <= i.getEnd()
                });
                if !high {
                    m.low_baseq += 1.;
                } else if hit.is_none() {
                    m.off_target += 1.;
                } else {
                    m.on_target += 1;
                    m.paired_bases += i64::from(paired);
                }
                if q > 2
                    && op != CigarOperator::I
                    && let Some(idx) = hit
                {
                    let c = &mut self.coverage[idx];
                    if q >= 127 {
                        return Err(bounds(ch, q as usize, 127));
                    }
                    c.record(
                        (pos - c.interval.getStart()) as usize,
                        q as usize,
                        high,
                        m,
                        s.cap,
                    );
                    if high && counted != Some(idx) {
                        c.reads += 1;
                        counted = Some(idx);
                    }
                }
                offset += usize::from(op.consumesReadBases());
                pos = pos.wrapping_add(i32::from(op.consumesReferenceBases()));
            }
        }
        Ok(())
    }

    pub fn finish<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        let s = &self.settings;
        let m = &mut self.metrics;
        let mut zero = 0;
        let mut total = 0i64;
        let mut min = i32::MAX;
        let mut max = 0;
        let mut at_least = [0i32; THRESHOLDS.len()];
        for c in &self.coverage {
            zero += usize::from(c.high.iter().all(|&x| x == 0));
            for &d in &c.high {
                total += i64::from(d);
                min = min.min(d);
                max = max.max(d);
                if d as usize >= m.high.len() {
                    m.high.resize(d as usize + 1, 0);
                }
                m.high[d as usize] += 1;
                for (threshold, count) in THRESHOLDS.iter().zip(&mut at_least) {
                    if d < *threshold {
                        break;
                    }
                    *count = count.wrapping_add(1);
                }
            }
            for &d in &c.unfiltered {
                let bin = (d as usize).min(s.cap);
                if bin == m.depths.len() {
                    m.depths.push(0);
                }
                m.depths[bin] += 1;
            }
        }
        let mut hist = Histogram::new();
        for (i, &n) in m.high.iter().enumerate() {
            hist.incrementBy(i as i32, n as f64);
        }
        m.mean = total as f64 / m.target_size as f64;
        m.median = hist.getMedian().map_err(Fault::Internal)?;
        m.max = max;
        m.min = min.min(max);
        m.fold80 = m.mean
            / hist
                .getPercentile(0.2)
                .map_err(|msg| exception(ch, "java.lang.IllegalStateException", Some(msg)))?;
        m.zero = zero as f64 / self.original_count as f64;
        for (fraction, n) in m.fractions.iter_mut().zip(at_least) {
            *fraction = f64::from(n) / f64::from(m.target_size as i32);
        }
        let bases = m
            .depths
            .iter()
            .enumerate()
            .map(|(d, &n)| d as i64 * n)
            .sum::<i64>();
        if bases != m.qualities.iter().sum::<i64>() {
            return Err(picard_exception(
                ch,
                &JavaString::of(
                    "numbers of bases in the base quality histogram and the coverage histogram are not equal",
                ),
            ));
        }
        m.het = theoretical_sensitivity::het_snp_sensitivity(
            ch,
            &s.caps,
            &m.depths,
            &m.qualities,
            s.sample_size,
            3.,
        )?;
        m.het_q = functions::phred_scores(ch, &s.caps, &[1. - m.het])?[0];
        if self.coverage.first().is_some_and(|c| c.gc.is_some()) {
            self.gc_metrics(ch)?;
        }
        if let Some(path) = &self.settings.per_base {
            let mut table = Table::open(ch, path, Output::Base)?;
            table.line("chrom\tpos\ttarget\tcoverage")?;
            for c in &self.coverage {
                for (i, &depth) in c.high.iter().enumerate() {
                    table.row([
                        Value::str(c.contig()),
                        Value::Int(c.interval.getStart().wrapping_add(i as i32)),
                        Value::str(c.name()),
                        Value::Int(depth),
                    ])?;
                }
            }
            table.finish()?;
        }
        Ok(())
    }

    fn gc_metrics<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        runtime::log(
            ch,
            CLASS,
            Level::Info,
            None,
            &[Value::str("Calculating GC metrics")],
        )?;
        let mut out = None;
        let mut logger = None;
        if let Some(path) = &self.settings.per_target {
            let mut table = Table::open(ch, path, Output::Target)?;
            table.line("chrom\tstart\tend\tlength\tname\t%gc\tmean_coverage\tnormalized_coverage\tmin_normalized_coverage\tmax_normalized_coverage\tmin_coverage\tmax_coverage\tpct_0x\tread_count")?;
            out = Some(table);
        } else {
            logger = Some(ch);
        }
        let m = &mut self.metrics;
        let mut targets = [0i64; 101];
        let mut aligned = [0i64; 101];
        for c in &self.coverage {
            let len = c.interval.length();
            if len <= 0 {
                let msg = format!("interval of length zero found: {} skipped.", c.interval);
                if let Some(table) = &mut out {
                    table.warning(CLASS, &msg)?;
                } else {
                    let log = logger
                        .as_deref_mut()
                        .ok_or_else(|| Fault::Internal("no GC logger".into()))?;
                    runtime::log(log, CLASS, Level::Warning, None, &[Value::str(&msg)])?;
                }
                continue;
            }
            let gc = c.gc.ok_or_else(|| Fault::Internal("missing GC".into()))?;
            let bin = (gc * 100.).round() as usize;
            let total = c.high.iter().map(|&d| i64::from(d)).sum::<i64>();
            targets[bin] += i64::from(len);
            aligned[bin] += total;
            if let Some(table) = &mut out {
                let mean = total as f64 / f64::from(len);
                let min = c.high.iter().min().copied().unwrap_or_default();
                let max = c.high.iter().max().copied().unwrap_or_default();
                let zero = c.high.iter().filter(|&&x| x == 0).count();
                table.row([
                    Value::str(c.contig()),
                    Value::Int(c.interval.getStart()),
                    Value::Int(c.interval.getEnd()),
                    Value::Int(len),
                    Value::str(c.name()),
                    Value::double(gc),
                    Value::double(mean),
                    Value::double(mean / m.mean),
                    Value::double(f64::from(min) / m.mean),
                    Value::double(f64::from(max) / m.mean),
                    Value::Int(min),
                    Value::Int(max),
                    Value::double(zero as f64 / f64::from(len)),
                    Value::Long(c.reads),
                ])?;
            }
        }
        if let Some(table) = out {
            table.finish()?;
        }
        let total_target = targets.iter().sum::<i64>() as f64;
        let total_bases = aligned.iter().sum::<i64>() as f64;
        for i in 0..=100 {
            let drop = (aligned[i] as f64 / total_bases - targets[i] as f64 / total_target) * 100.;
            if drop < 0. {
                if i <= 50 {
                    m.at_dropout += drop.abs();
                }
                if i >= 50 {
                    m.gc_dropout += drop.abs();
                }
            }
        }
        Ok(())
    }
}

fn bounds<T: Transport>(ch: &mut Channel<T>, index: usize, length: usize) -> Fault {
    match runtime::format(
        ch,
        "Index %d out of bounds for length %d",
        &[Value::Long(index as i64), Value::Long(length as i64)],
    ) {
        Ok(msg) => exception(
            ch,
            "java.lang.ArrayIndexOutOfBoundsException",
            Some(msg.to_string_lossy()),
        ),
        Err(f) => f,
    }
}
