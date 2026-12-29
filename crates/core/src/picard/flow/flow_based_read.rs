//! Flow probability matrix and boundary spreading from picard.flow.FlowBasedRead.
use super::{
    flow_based_argument_collection::FlowBasedArgumentCollection,
    flow_based_key_codec::FlowBasedKeyCodec,
};
use crate::helpers::{exceptions, jvm_heap};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{CigarOperator, SAMRecord, SAMUtils};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::sync::LazyLock;

// Reuse the same base-10 conversion for each signed Java byte value.
static PROB: LazyLock<[f64; 256]> = LazyLock::new(|| {
    std::array::from_fn(|q| rupicard_jdk::java::lang::math::pow(10.0, -f64::from(q as i8) / 10.0))
});
fn java_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.max(b)
    }
}
fn bounds(i: usize, n: usize) -> JavaException {
    exceptions::bounds(i as i32, n)
}
fn missing_matrix() -> JavaException {
    exceptions::picard_error("read missing flow matrix attribute: tp")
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
    // The probabilities of all flows for the length 0, then for 1, and so on, as in Java. So the sum
    // over the lengths, in their order, can be taken for several flows at a time.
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
            return Err(missing_matrix().into());
        }
        read.readFlowMatrix(order)?;
        let (left, right) = if record.getReadUnmappedFlag() {
            (true, true)
        } else {
            let cigar = record.getCigar()?;
            let (Some(first), Some(last)) =
                (cigar.getFirstCigarElement(), cigar.getLastCigarElement())
            else {
                return Err(exceptions::null(
                    r#"Cannot invoke "htsjdk.samtools.CigarElement.getOperator()" because the return value of "htsjdk.samtools.Cigar.getFirstCigarElement()" is null"#,
                )
                .into());
            };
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
    fn spreadFlowLengthProbsAcrossCountsAtFlow(&mut self, flow: i32) -> NativeResult<()> {
        if flow < 0 {
            return Ok(());
        }
        let i = flow as usize;
        let call = self.key[i] as usize;
        if call == 0 {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "Boundary key value should not be zero for the spreading",
            )
            .into());
        }
        let last = self.max_hmer as usize;
        if call > last {
            return Ok(());
        }
        let flows = self.key.len();
        let mut total = 0.;
        for length in call..=last {
            total += self.matrix[length * flows + i];
        }
        let fill = java_max(total / (last - call + 1) as f64, self.minimum);
        for length in call..=last {
            self.matrix[length * flows + i] = fill;
        }
        Ok(())
    }
    fn readFlowMatrix(&mut self, order: Option<&str>) -> NativeResult<()> {
        let floor = if self.args.filling_value == 0. {
            self.estimateFillingValue()?
        } else {
            self.args.filling_value
        };
        self.minimum = floor / f64::from(self.getMaxHmer());
        self.key = FlowBasedKeyCodec::baseArrayToKey(
            self.record.tryGetReadBases()?.unwrap_or_default(),
            order.ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "flowOrder is null")
            })?,
        )?;
        // In Java each row is an array of its own. A reference to it takes at least four bytes.
        let row = 4 + size_of::<f64>() * self.key.len();
        let rows = jvm_heap::array_length(self.max_hmer.wrapping_add(1), row)?;
        let size = rows * self.key.len();
        self.matrix
            .try_reserve_exact(size)
            .map_err(|_| exceptions::error("java.lang.OutOfMemoryError", "Java heap space"))?;
        self.matrix.resize(size, self.minimum);
        let quals = self.record.tryGetBaseQualities()?.unwrap_or_default();
        let tp = self
            .record
            .getSignedByteArrayAttribute("tp")?
            .ok_or_else(missing_matrix)?
            .toVec();
        // Picard decodes t0 even if the ignore flag is true. Its length check compares to tp.
        let t0 = SAMUtils::fastqToPhred(self.record.getStringAttribute("t0")?)?
            .filter(|_| !self.args.ignore_t0_tag);
        let table = &*PROB;
        let mut zero = None;
        if let Some(t) = &t0 {
            if t.len() != tp.len() {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!(
                        "Illegal read len(t0)!=len(qual): {}",
                        self.record.tryGetReadName()?.unwrap_or("null")
                    ),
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
            offset += run;
        }
        // The cells of a flow depend on no other flow, so all of them are known here.
        let mut errors = vec![0.; self.key.len()];
        self.add_probabilities(self.max_hmer as usize, |p| p, &mut errors);
        for (i, (&run, error)) in self.key.iter().zip(errors).enumerate() {
            let length = run.min(self.max_hmer) as usize;
            self.matrix[length * self.key.len() + i] =
                java_max(Self::MINIMAL_CALL_PROB, 1. - error);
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
            let idx = loc * self.key.len() + flow;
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
        let idx = self.key.len() + flow;
        self.matrix[idx] = java_max(self.matrix[idx], if p <= floor { self.minimum } else { p });
        Ok(())
    }
    fn estimateFillingValue(&self) -> NativeResult<f64> {
        let q = self
            .record
            .tryGetBaseQualities()?
            .unwrap_or_default()
            .iter()
            .map(|&v| v as i8)
            .max()
            .unwrap_or(0);
        Ok(PROB[if q <= 0 { 40 } else { q as usize }])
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
    // Equivalence: EQP-FLOW-SCORES
    /// Adds to the sum of each flow its probabilities for the lengths below `end`, in their order.
    fn add_probabilities(&self, end: usize, value: impl Fn(f64) -> f64, sums: &mut [f64]) {
        for row in self.matrix.chunks_exact(self.key.len().max(1)).take(end) {
            for (sum, &p) in sums.iter_mut().zip(row) {
                *sum += value(p);
            }
        }
    }
    pub fn getProb(&self, flow: usize, hmer: i32) -> f64 {
        let length = hmer.min(self.max_hmer) as usize;
        Self::at_most_one(self.matrix[length * self.key.len() + flow])
    }
    fn at_most_one(p: f64) -> f64 {
        if p <= 1. { p } else { 1. }
    }
    /// For each flow the sum of `getProb` over all lengths, and that of the length in the key.
    pub(crate) fn sums_and_called(&self) -> (Vec<f64>, impl Iterator<Item = f64>) {
        let mut sums = vec![0.; self.key.len()];
        self.add_probabilities(usize::MAX, Self::at_most_one, &mut sums);
        let called = self.key.iter().enumerate();
        (sums, called.map(|(flow, &run)| self.getProb(flow, run)))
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
        let rows = self.matrix.chunks_exact_mut(self.key.len().max(1));
        for (length, row) in (0..self.max_hmer).zip(rows) {
            for (p, &key) in row.iter_mut().zip(&self.key) {
                if *p <= self.minimum && key != length {
                    *p = self.minimum;
                }
            }
        }
    }
    pub fn getReadName(&self) -> NativeResult<Option<&str>> {
        Ok(self.record.tryGetReadName()?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::SAMTagValue;

    /// The value of the `mc` attribute of a read group can be any number.
    #[test]
    fn the_matrix_can_have_too_many_rows_for_an_array() {
        let mut record = SAMRecord::new(None);
        record.setReadString("ACGT");
        record.setBaseQualityString("IIII").unwrap();
        let probabilities = SAMTagValue::ByteArray(vec![1; 4].into());
        record.setAttribute("tp", Some(probabilities)).unwrap();
        for max_hmer in [i32::MAX - 2, i32::MAX - 1] {
            let args = FlowBasedArgumentCollection::new();
            let error = FlowBasedRead::new(&record, Some("TGCA"), max_hmer, args).err();
            let text = "java.lang.OutOfMemoryError: Requested array size exceeds VM limit";
            assert_eq!(error.unwrap().to_string(), text);
        }
    }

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
                assert_eq!(
                    view.get(i).unwrap_err().to_string(),
                    bounds(i, n).to_string()
                );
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
