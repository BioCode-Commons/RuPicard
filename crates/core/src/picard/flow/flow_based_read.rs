//! Flow probability matrix and boundary spreading from picard.flow.FlowBasedRead.
use super::{
    flow_based_argument_collection::FlowBasedArgumentCollection,
    flow_based_key_codec::FlowBasedKeyCodec,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord, SAMUtils};
use std::sync::LazyLock;

// Reuse the same base-10 conversion for each signed Java byte value.
static PROB: LazyLock<[f64; 256]> =
    LazyLock::new(|| std::array::from_fn(|q| 10.0f64.powf(-f64::from(q as i8) / 10.0)));
fn java_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}
fn bounds(i: usize, n: usize) -> String {
    format!("ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {n}")
}

// Keep the same signed-byte probability table. Each call only needs the
// bases with a nonzero delta or the two neighbors of a zero-length flow.
#[derive(Clone, Copy)]
struct QualityView<'a> {
    bytes: &'a [u8],
    table: &'static [f64; 256],
}
impl QualityView<'_> {
    #[inline]
    fn get(self, i: usize) -> NativeResult<f64> {
        let byte = self
            .bytes
            .get(i)
            .ok_or_else(|| bounds(i, self.bytes.len()))?;
        Ok(self.table[usize::from(*byte)])
    }
}

pub struct FlowBasedRead<'a> {
    record: &'a SAMRecord,
    key: Vec<i32>,
    max_hmer: i32,
    minimum: f64,
    // Store each flow contiguously, keeping the exact ascending hmer summation order.
    matrix: Vec<f64>,
    valid_key: bool,
    args: FlowBasedArgumentCollection,
}
#[allow(non_snake_case)]
impl<'a> FlowBasedRead<'a> {
    pub const MAX_CLASS: i32 = 12;
    pub const MAX_CLASS_READ_GROUP_TAG: &'static str = "mc";
    const MINIMAL_CALL_PROB: f64 = 0.1;
    pub fn new(
        record: &'a SAMRecord,
        order: Option<&str>,
        max_hmer: i32,
        args: FlowBasedArgumentCollection,
    ) -> NativeResult<Self> {
        let mut read = Self {
            record,
            key: Vec::new(),
            max_hmer,
            minimum: 0.,
            matrix: Vec::new(),
            valid_key: false,
            args,
        };
        if !record.hasAttribute("tp")? {
            return Err("read missing flow matrix attribute: tp".into());
        }
        read.readFlowMatrix(order)?;
        let (left, right) = if record.getReadUnmappedFlag() {
            (true, true)
        } else {
            let cigar = record.getCigar()?;
            let first = cigar
                .getFirstCigarElement()
                .ok_or("NullPointerException: first CIGAR element is null")?;
            let last = cigar
                .getLastCigarElement()
                .ok_or("NullPointerException: last CIGAR element is null")?;
            (
                first.getOperator() == CigarOperator::HARD_CLIP && first.getLength() > 0,
                last.getOperator() == CigarOperator::HARD_CLIP && last.getLength() > 0,
            )
        };
        if left {
            read.spreadFlowLengthProbsAcrossCountsAtFlow(Self::findFirstNonZero(&read.key))?;
        }
        if right {
            read.spreadFlowLengthProbsAcrossCountsAtFlow(Self::findLastNonZero(&read.key))?;
        }
        read.validateSequence();
        Ok(read)
    }
    fn width(&self) -> usize {
        self.max_hmer as usize + 1
    }
    fn spreadFlowLengthProbsAcrossCountsAtFlow(&mut self, flow: i32) -> NativeResult<()> {
        if flow < 0 {
            return Ok(());
        }
        let i = flow as usize;
        let call = self.key[i] as usize;
        if call == 0 {
            return Err("Boundary key value should not be zero for the spreading".into());
        }
        let width = self.width();
        if call >= width {
            return Ok(());
        }
        let slice = &mut self.matrix[i * width + call..(i + 1) * width];
        let mut total = 0.;
        for &p in slice.iter() {
            total += p;
        }
        let fill = java_max(total / slice.len() as f64, self.minimum);
        slice.fill(fill);
        Ok(())
    }
    fn readFlowMatrix(&mut self, order: Option<&str>) -> NativeResult<()> {
        let floor = if self.args.filling_value == 0. {
            self.estimateFillingValue()
        } else {
            self.args.filling_value
        };
        self.minimum = floor / f64::from(self.getMaxHmer());
        self.key = FlowBasedKeyCodec::baseArrayToKey(
            self.record.getReadBases().unwrap_or_default(),
            order.ok_or("NullPointerException: flowOrder is null")?,
        )?;
        let rows = self.max_hmer.wrapping_add(1);
        if rows < 0 {
            return Err(format!("NegativeArraySizeException: {rows}").into());
        }
        let size = (rows as usize)
            .checked_mul(self.key.len())
            .ok_or("OutOfMemoryError: Java heap space")?;
        self.matrix
            .try_reserve_exact(size)
            .map_err(|_| "OutOfMemoryError: Java heap space")?;
        self.matrix.resize(size, self.minimum);
        let quals = self.record.getBaseQualities().unwrap_or_default();
        let tp = self
            .record
            .getSignedByteArrayAttribute("tp")?
            .ok_or("read missing flow matrix attribute: tp")?
            .toVec();
        // Picard decodes t0 even if the ignore flag is true. Its length check compares to tp.
        let t0 = SAMUtils::fastqToPhred(self.record.getStringAttribute("t0")?)?
            .filter(|_| !self.args.ignore_t0_tag);
        let table = &*PROB;
        let mut zero = None;
        if let Some(t) = &t0 {
            if t.len() != tp.len() {
                return Err(format!(
                    "Illegal read len(t0)!=len(qual): {}",
                    self.getReadName().unwrap_or("null")
                )
                .into());
            }
            if t.len() < quals.len() {
                return Err(bounds(t.len(), t.len()).into());
            }
            zero = Some(QualityView {
                bytes: &t[..quals.len()],
                table,
            });
        }
        let probs = QualityView {
            bytes: quals,
            table,
        };
        let mut offset = 0;
        let mut needs_clip = false;
        for i in 0..self.key.len() {
            let run = self.key[i] as usize;
            if run > 0 {
                needs_clip |= self.parseSingleHmer(probs, &tp, i, run, offset)?;
            } else if let Some(zero) = zero {
                self.parseZeroQuals(zero, i, offset, floor)?;
            }
            if rows == 0 {
                return Err(bounds(0, 0).into());
            }
            let start = i * rows as usize;
            let max = self.max_hmer as usize;
            let mut error = 0.;
            for &v in &self.matrix[start..start + max] {
                error += v;
            }
            self.matrix[start + run.min(max)] = java_max(Self::MINIMAL_CALL_PROB, 1. - error);
            offset += run;
        }
        // Untouched cells start at the floor. Zero-length flows apply
        // java_max, and clipProbs excludes the called class and last column.
        // Only an explicit alternative can lower a cell. Delay any clipping
        // until after summation and replacement of the called probability.
        if needs_clip {
            self.applyFilteringFlowMatrix();
        }
        Ok(())
    }
    fn parseSingleHmer(
        &mut self,
        probs: QualityView<'_>,
        tp: &[u8],
        flow: usize,
        call: usize,
        offset: usize,
    ) -> NativeResult<bool> {
        let mut needs_clip = false;
        for i in offset..offset + call {
            let delta = *tp.get(i).ok_or_else(|| bounds(i, tp.len()))? as i8;
            if delta == 0 {
                continue;
            }
            let loc = (call as i32)
                .wrapping_add(i32::from(delta))
                .min(self.max_hmer)
                .max(0) as usize;
            if self.max_hmer < 0 {
                return Err(bounds(0, 0).into());
            }
            let idx = flow * self.width() + loc;
            let p = probs.get(i)?;
            needs_clip |= p < self.minimum;
            if self.matrix[idx] == self.minimum {
                self.matrix[idx] = p;
            } else {
                self.matrix[idx] += p;
            }
        }
        Ok(needs_clip)
    }
    fn parseZeroQuals(
        &mut self,
        probs: QualityView<'_>,
        flow: usize,
        offset: usize,
        floor: f64,
    ) -> NativeResult<()> {
        if offset == 0 || offset == probs.bytes.len() {
            return Ok(());
        }
        let p = probs.get(offset - 1)?.min(probs.get(offset)?);
        if self.max_hmer < 1 {
            return Err(bounds(1, (self.max_hmer + 1) as usize).into());
        }
        let idx = flow * self.width() + 1;
        self.matrix[idx] = java_max(self.matrix[idx], if p <= floor { self.minimum } else { p });
        Ok(())
    }
    fn estimateFillingValue(&self) -> f64 {
        let q = self
            .record
            .getBaseQualities()
            .unwrap_or_default()
            .iter()
            .map(|&v| v as i8)
            .max()
            .unwrap_or(0);
        PROB[if q <= 0 { 40 } else { q as usize }]
    }
    pub fn getMaxHmer(&self) -> i32 {
        self.max_hmer
    }
    pub fn getNFlows(&self) -> i32 {
        self.key.len() as i32
    }
    fn validateSequence(&mut self) {
        for &n in &self.key {
            if n > self.max_hmer.wrapping_sub(1) {
                self.valid_key = false;
            }
        }
        // Intentional: the unconditional final assignment is in Picard 3.5.0.
        self.valid_key = true;
    }
    pub fn isValid(&self) -> bool {
        self.valid_key
    }
    // The collector consumes all classes in order. Borrow one complete row
    // so the bounds checks stay outside its inner summation loop.
    pub(crate) fn probability_row(&self, flow: i32) -> NativeResult<&[f64]> {
        if flow < 0 || flow >= self.getNFlows() || self.max_hmer < 0 {
            return Err("ArrayIndexOutOfBoundsException: flow matrix".into());
        }
        let width = self.width();
        let start = flow as usize * width;
        Ok(&self.matrix[start..start + width])
    }
    pub fn getProb(&self, flow: i32, hmer: i32) -> NativeResult<f64> {
        let hmer = hmer.min(self.max_hmer);
        if hmer < 0 || flow < 0 || flow >= self.getNFlows() {
            return Err("ArrayIndexOutOfBoundsException: flow matrix".into());
        }
        let p = self.matrix[flow as usize * self.width() + hmer as usize];
        Ok(if p <= 1. { p } else { 1. })
    }
    fn findFirstNonZero(key: &[i32]) -> i32 {
        key.iter().position(|&n| n != 0).map_or(-1, |i| i as i32)
    }
    fn findLastNonZero(key: &[i32]) -> i32 {
        key.iter().rposition(|&n| n != 0).map_or(-1, |i| i as i32)
    }
    pub fn getKey(&self) -> &[i32] {
        &self.key
    }
    fn applyFilteringFlowMatrix(&mut self) {
        self.clipProbs();
    }
    fn clipProbs(&mut self) {
        if self.max_hmer < 1 {
            return;
        }
        let width = self.width();
        for (col, &key) in self.matrix.chunks_exact_mut(width).zip(&self.key) {
            for (h, p) in col[..width - 1].iter_mut().enumerate() {
                if *p <= self.minimum && key != h as i32 {
                    *p = self.minimum;
                }
            }
        }
    }
    pub fn getReadName(&self) -> Option<&str> {
        self.record.getReadName()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lazy_quality_values_and_bounds_match_eager_table() {
        let bytes: Vec<_> = (0..=255u8).collect();
        let vec: Vec<_> = bytes.iter().map(|&b| PROB[b as usize]).collect();
        for n in [0, 1, 2, 31, 128, 255, 256] {
            let view = QualityView {
                bytes: &bytes[..n],
                table: &PROB,
            };
            for (i, &p) in vec[..n].iter().enumerate() {
                assert_eq!(view.get(i).unwrap().to_bits(), p.to_bits());
            }
            for i in [n, n + 1] {
                assert_eq!(view.get(i).unwrap_err().to_string(), bounds(i, n));
            }
        }
    }

    #[test]
    fn skip_clip_only_when_full_scan_has_no_effect() {
        let rec = SAMRecord::new(None);
        let bytes: Vec<_> = (0..=255u8).collect();
        let view = QualityView {
            bytes: &bytes,
            table: &PROB,
        };
        for min in [-1.0, -0.0, 0.0, 1e-15, 1e-4, 1.0, f64::INFINITY, f64::NAN] {
            for delta in [0, 1, 2, 255, 128] {
                for i in 0..bytes.len() {
                    let mut read = FlowBasedRead {
                        record: &rec,
                        key: vec![1],
                        max_hmer: 3,
                        minimum: min,
                        matrix: vec![min; 4],
                        valid_key: false,
                        args: FlowBasedArgumentCollection::default(),
                    };
                    let tp = [delta; 256];
                    let needed = read.parseSingleHmer(view, &tp, 0, 1, i).unwrap();
                    let original = read.matrix.clone();
                    read.applyFilteringFlowMatrix();
                    if !needed {
                        assert!(
                            read.matrix
                                .iter()
                                .zip(&original)
                                .all(|(a, b)| a.to_bits() == b.to_bits())
                        );
                    }
                    assert_eq!(needed, delta != 0 && PROB[i] < min);
                }
            }
        }
    }
}
