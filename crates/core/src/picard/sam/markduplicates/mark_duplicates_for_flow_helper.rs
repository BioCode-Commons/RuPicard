//! Port of picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java.
//! Duplicate selection on flow-based reads. The host owns both sorters
//! and the output indices, as in MarkDuplicates.

use super::{
    mark_duplicates_for_flow_argument_collection::{
        FLOW_DUPLICATE_SELECTION_STRATEGY as Strategy,
        MarkDuplicatesForFlowArgumentCollection as Arguments,
    },
    mark_duplicates_helper::{MarkDuplicatesHelper, SharedReadEnds},
    util::{
        disk_based_read_ends_for_mark_duplicates_map::Record,
        read_ends_for_mark_duplicates::ReadEndsForMarkDuplicates as Ends,
    },
};
use crate::helpers::exceptions::{Outcome, error, illegal_argument, null, record_error};
use crate::helpers::lifecycle::log;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{cell::RefCell, rc::Rc, sync::Arc};

/// A streaming interface to the standard MarkDuplicates implementation.
/// Each cleanup must also clear its sorter. finish_indices starts iteration
/// over duplicate indices, then optional optical indices, then seals the
/// representative indices when the caller requested set membership tags.
pub trait FlowHost: MarkDuplicatesHelper {
    fn flow_arguments(&self) -> &Arguments;
    fn sort_indices_for_duplicates(&mut self, optical: bool) -> Outcome<()>;
    fn pairs_have_next(&mut self) -> Outcome<bool>;
    fn cleanup_pairs(&mut self) -> Outcome<()>;
    fn next_fragment(&mut self) -> Outcome<Option<SharedReadEnds>>;
    fn mark_duplicate_fragments(
        &mut self,
        chunk: &[SharedReadEnds],
        contains_pairs: bool,
    ) -> Outcome<()>;
    fn cleanup_fragments(&mut self) -> Outcome<()>;
    fn finish_indices(&mut self) -> Outcome<()>;
}

pub struct MarkDuplicatesForFlowHelper<'a> {
    md: &'a mut dyn FlowHost,
}

fn end(r: &Record) -> &Ends {
    match r {
        Record::Plain(e) => e,
        Record::Barcoded(e) => &e.read,
    }
}
fn end_mut(r: &mut Record) -> &mut Ends {
    match r {
        Record::Plain(e) => e,
        Record::Barcoded(e) => &mut e.read,
    }
}
fn checked(bytes: &[u8], i: i32) -> JResult<u8> {
    bytes.get(i as usize).copied().ok_or_else(|| {
        error(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", bytes.len()),
        )
    })
}
fn quality(qualities: Option<&[u8]>, i: i32) -> JResult<i32> {
    let q = qualities
        .ok_or_else(|| null(r#"Cannot load from byte/boolean array because "quals" is null"#))?;
    Ok(i32::from(checked(q, i)? as i8))
}

#[allow(non_snake_case)]
impl MarkDuplicatesHelper for MarkDuplicatesForFlowHelper<'_> {
    fn generateDuplicateIndexes(
        &mut self,
        use_barcodes: bool,
        index_optical_duplicates: bool,
    ) -> Outcome<()> {
        self.md
            .sort_indices_for_duplicates(index_optical_duplicates)?;
        if self.md.pairs_have_next()? {
            return Err(illegal_argument("Flow based code does not support paired reads").into());
        }
        self.md.cleanup_pairs()?;
        log("MarkDuplicatesForFlowHelper")
            .info(["Traversing fragment information and detecting duplicates."]);
        let mut chunk: Vec<SharedReadEnds> = Vec::with_capacity(200);
        let mut first = 0usize;
        let (mut min1, mut max1) = (i32::MAX, i32::MIN);
        let (mut min2, mut max2) = (i32::MAX, i32::MIN);
        let (mut pairs, mut frags) = (false, false);
        while let Some(next) = self.md.next_fragment()? {
            let same = !chunk.is_empty()
                && self.areComparableForDuplicatesWithEndSignificance(
                    &chunk[first].borrow(),
                    &next.borrow(),
                    use_barcodes,
                    min2,
                    max2,
                    min1,
                    max1,
                )?;
            if !same {
                if chunk.len() > 1 && frags {
                    self.md.mark_duplicate_fragments(&chunk, pairs)?;
                }
                chunk.clear();
            }
            let (c1, c2, paired) = {
                let item = next.borrow();
                let e = end(&item);
                (e.read1_coordinate, e.read2_coordinate, e.isPaired())
            };
            chunk.push(next);
            if same {
                pairs |= paired;
                frags |= !paired;
                // In Picard a zero end cannot expand either coordinate interval.
                if c2 != Self::END_INSIGNIFICANT_VALUE {
                    min2 = min2.min(c2);
                    max2 = max2.max(c2);
                    min1 = min1.min(c1);
                    max1 = max1.max(c1);
                    if end(&chunk[first].borrow()).read2_coordinate == Self::END_INSIGNIFICANT_VALUE
                    {
                        first = chunk.len() - 1;
                    }
                }
            } else {
                first = 0;
                (min1, max1) = (c1, c1);
                (min2, max2) = if c2 != Self::END_INSIGNIFICANT_VALUE {
                    (c2, c2)
                } else {
                    (i32::MAX, i32::MIN)
                };
                pairs = paired;
                frags = !paired;
            }
        }
        // The final call is unconditional, including the empty case.
        self.md.mark_duplicate_fragments(&chunk, pairs)?;
        self.md.cleanup_fragments()?;
        log("MarkDuplicatesForFlowHelper").info(["Sorting list of duplicate records."]);
        self.md.finish_indices()
    }

    fn buildReadEnds(
        &mut self,
        header: Option<&SAMFileHeader>,
        index: i64,
        rec: Option<Rc<RefCell<SAMRecord>>>,
        use_barcodes: bool,
    ) -> Outcome<Option<SharedReadEnds>> {
        let ends = self
            .md
            .buildReadEnds(header, index, rec.clone(), use_barcodes)?;
        let handle=rec.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadPairedFlag()" because "rec" is null"#))?;
        let r = handle.borrow();
        if r.getReadPairedFlag() && !r.getMateUnmappedFlag().map_err(record_error)? {
            return Err(illegal_argument(format!(
                "FLOW_MODE does not support paired reads. offending read: {}",
                r.toString().map_err(record_error)?
            ))
            .into());
        }
        let args = self.md.flow_arguments();
        let start = Self::getReadEndCoordinate(&r, !r.getReadNegativeStrandFlag(), true, args)?;
        let e = ends.as_ref().ok_or_else(|| {
            null(r#"Cannot assign field "read1Coordinate" because "ends" is null"#)
        })?;
        end_mut(&mut e.borrow_mut()).read1_coordinate = start;
        if args.FLOW_USE_END_IN_UNPAIRED_READS {
            let finish =
                Self::getReadEndCoordinate(&r, r.getReadNegativeStrandFlag(), false, args)?;
            end_mut(&mut e.borrow_mut()).read2_coordinate = finish;
        }
        let finish = end(&e.borrow()).read2_coordinate;
        let score = self.computeFlowDuplicateScore(Some(&r), finish)?;
        end_mut(&mut e.borrow_mut()).score = score;
        Ok(ends)
    }

    fn getReadDuplicateScore(
        &mut self,
        rec: Option<Rc<RefCell<SAMRecord>>>,
        paired_ends: Option<SharedReadEnds>,
    ) -> JResult<i16> {
        if !self.md.flow_arguments().FLOW_MODE {
            return self.md.getReadDuplicateScore(rec, paired_ends);
        }
        let e = paired_ends.ok_or_else(|| {
            null(r#"Cannot read field "read2Coordinate" because "pairedEnds" is null"#)
        })?;
        let finish = end(&e.borrow()).read2_coordinate;
        let r = rec.as_ref().map(|x| x.borrow());
        self.computeFlowDuplicateScore(r.as_deref(), finish)
    }
}

#[allow(non_snake_case)]
impl<'a> MarkDuplicatesForFlowHelper<'a> {
    const END_INSIGNIFICANT_VALUE: i32 = 0;
    const ATTR_DUPLICATE_SCORE: &'static str = "ForFlowDuplicateScore";
    pub const DIST_FROM_END: i32 = 10;
    pub const CLIPPING_TAG_NAME: &'static str = "tm";
    pub const CLIPPING_TAG_CONTAINS_A: [char; 1] = ['A'];
    pub const CLIPPING_TAG_CONTAINS_AQ: [char; 2] = ['A', 'Q'];
    pub const CLIPPING_TAG_CONTAINS_QZ: [char; 2] = ['Q', 'Z'];

    pub fn new(md: &'a mut dyn FlowHost) -> JResult<Self> {
        let result = Self { md };
        result.validateFlowParameteres()?;
        Ok(result)
    }
    fn validateFlowParameteres(&self) -> JResult<()> {
        let args = self.md.flow_arguments();
        if args.FLOW_UNPAIRED_END_UNCERTAINTY != 0 && !args.FLOW_USE_END_IN_UNPAIRED_READS {
            return Err(illegal_argument(
                "Invalid parameter combination. UNPAIRED_END_UNCERTAINTY can not be specified when USE_END_IN_UNPAIRED_READS not specified",
            ));
        }
        Ok(())
    }

    pub fn areComparableForDuplicates(
        &self,
        lhs: &Record,
        rhs: &Record,
        compare_read2: bool,
        use_barcodes: bool,
    ) -> JResult<bool> {
        let (a, b) = (end(lhs), end(rhs));
        if a.library_id != b.library_id {
            return Ok(false);
        }
        if use_barcodes {
            let (Record::Barcoded(l), Record::Barcoded(r)) = (lhs, rhs) else {
                return Err(error(
                    "java.lang.ClassCastException",
                    "class picard.sam.markduplicates.util.ReadEndsForMarkDuplicates cannot be cast to class picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesWithBarcodes (picard.sam.markduplicates.util.ReadEndsForMarkDuplicates and picard.sam.markduplicates.util.ReadEndsForMarkDuplicatesWithBarcodes are in unnamed module of loader 'app')",
                ));
            };
            if (l.barcode, l.read_one_barcode, l.read_two_barcode)
                != (r.barcode, r.read_one_barcode, r.read_two_barcode)
            {
                return Ok(false);
            }
        }
        Ok(a.read1_reference_index == b.read1_reference_index
            && a.orientation == b.orientation
            && (!compare_read2
                || (a.read2_reference_index == b.read2_reference_index
                    && a.read2_coordinate == b.read2_coordinate)))
    }
    #[allow(clippy::too_many_arguments)]
    fn areComparableForDuplicatesWithEndSignificance(
        &self,
        lhs: &Record,
        rhs: &Record,
        barcodes: bool,
        min2: i32,
        max2: i32,
        min1: i32,
        max1: i32,
    ) -> JResult<bool> {
        if !self.areComparableForDuplicates(lhs, rhs, false, barcodes)? {
            return Ok(false);
        }
        let (a, b) = (end(lhs), end(rhs));
        let args = self.md.flow_arguments();
        Ok(Self::endCoorInRangeWithUncertainty(
            min1,
            max1,
            b.read1_coordinate,
            args.FLOW_UNPAIRED_START_UNCERTAINTY,
        ) && (!Self::endCoorSignificant(a.read2_coordinate, b.read2_coordinate)
            || Self::endCoorInRangeWithUncertainty(
                min2,
                max2,
                b.read2_coordinate,
                args.FLOW_UNPAIRED_END_UNCERTAINTY,
            )))
    }
    fn endCoorSignificant(a: i32, b: i32) -> bool {
        a != Self::END_INSIGNIFICANT_VALUE && b != Self::END_INSIGNIFICANT_VALUE
    }
    fn endCoorInRangeWithUncertainty(lo: i32, hi: i32, x: i32, u: i32) -> bool {
        x >= lo.wrapping_sub(u) && x <= hi.wrapping_add(u)
    }

    pub fn getFlowSumOfBaseQualities(rec: &SAMRecord, threshold: i32) -> JResult<i32> {
        let quals = rec.tryGetBaseQualities().map_err(record_error)?;
        let bases = rec
            .tryGetReadBases()
            .map_err(record_error)?
            .ok_or_else(|| null(r#"Cannot read the array length because "bases" is null"#))?;
        let (mut score, mut last, mut effective) = (0i32, 0u8, 0);
        for j in 0..bases.len() {
            let i = if rec.getReadNegativeStrandFlag() {
                bases.len() - 1 - j
            } else {
                j
            };
            let base = bases[i];
            if base != last {
                effective = quality(quals, i as i32)?;
            }
            if effective >= threshold {
                score = score.wrapping_add(effective);
            }
            last = base;
        }
        Ok(score)
    }
    pub fn getFlowSumOfBaseQualitiesNearEnds(rec: &SAMRecord, dist: i32) -> JResult<i32> {
        let quals = rec.tryGetBaseQualities().map_err(record_error)?;
        let bases = rec
            .tryGetReadBases()
            .map_err(record_error)?
            .ok_or_else(|| null(r#"Cannot read the array length because "bases" is null"#))?;
        let n = bases.len() as i32;
        let dist = dist.min(n);
        let mut score = 100;
        let mut inside = false;
        let mut i = 0;
        while i < dist || inside {
            let base = checked(bases, i)?;
            inside = i != n - 1 && base == checked(bases, i + 1)?;
            score = score.min(quality(quals, i)?);
            i += 1;
        }
        let mut i = n - 1;
        while i > (n - 1).wrapping_sub(dist) || inside {
            let base = checked(bases, i)?;
            inside = i != 0 && base == checked(bases, i - 1)?;
            score = score.min(quality(quals, i)?);
            i -= 1;
        }
        Ok(score)
    }
    fn computeFlowDuplicateScore(&self, rec: Option<&SAMRecord>, finish: i32) -> JResult<i16> {
        if finish == Self::END_INSIGNIFICANT_VALUE {
            return Ok(-1);
        }
        let rec=rec.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getTransientAttribute(Object)" because "rec" is null"#))?;
        if let Some(v) = rec.getTransientAttribute(Self::ATTR_DUPLICATE_SCORE) {
            if let Some(s) = v.downcast_ref::<i16>() {
                return Ok(*s);
            }
            let class = if v.is::<i32>() {
                "java.lang.Integer"
            } else if v.is::<String>() || v.is::<&str>() {
                "java.lang.String"
            } else if v.is::<i64>() {
                "java.lang.Long"
            } else if v.is::<bool>() {
                "java.lang.Boolean"
            } else if v.is::<i8>() {
                "java.lang.Byte"
            } else if v.is::<f64>() {
                "java.lang.Double"
            } else if v.is::<f32>() {
                "java.lang.Float"
            } else {
                "java.lang.Object"
            };
            return Err(error(
                "java.lang.ClassCastException",
                format!(
                    "class {class} cannot be cast to class java.lang.Short ({class} and java.lang.Short are in module java.base of loader 'bootstrap')"
                ),
            ));
        }
        let args = self.md.flow_arguments();
        let raw = match args.FLOW_DUP_STRATEGY {
            Some(Strategy::FLOW_QUALITY_SUM_STRATEGY) => {
                Self::getFlowSumOfBaseQualities(rec, args.FLOW_EFFECTIVE_QUALITY_THRESHOLD)?
            }
            Some(Strategy::FLOW_END_QUALITY_STRATEGY) => {
                Self::getFlowSumOfBaseQualitiesNearEnds(rec, Self::DIST_FROM_END)?
            }
            None => {
                return Err(illegal_argument(
                    "Unknown flow duplicate selection strategy: null",
                ));
            }
        };
        let mut score = raw.min(i32::from(i16::MAX / 2)) as i16;
        if rec.getReadFailsVendorQualityCheckFlag() {
            score = score.wrapping_add(i16::MIN / 2);
        }
        rec.setTransientAttribute(Self::ATTR_DUPLICATE_SCORE, Some(Arc::new(score)));
        Ok(score)
    }

    pub fn getReadEndCoordinate(
        rec: &SAMRecord,
        start_end: bool,
        certain: bool,
        args: &Arguments,
    ) -> JResult<i32> {
        let mut order = FlowOrder::new(rec)?;
        let unclipped = if start_end {
            rec.getUnclippedStart()
        } else {
            rec.getUnclippedEnd()
        }
        .map_err(record_error)?;
        let alignment = if start_end {
            rec.getAlignmentStart()
        } else {
            rec.getAlignmentEnd().map_err(record_error)?
        };
        if !order.isValid() {
            return Ok(unclipped);
        }
        if args.FLOW_USE_UNPAIRED_CLIPPED_END {
            return Ok(alignment);
        }
        if certain && args.FLOW_SKIP_FIRST_N_FLOWS != 0 {
            let bases = rec
                .tryGetReadBases()
                .map_err(record_error)?
                .ok_or_else(|| {
                    null(if start_end {
                        r#"Cannot load from byte/boolean array because "bases" is null"#
                    } else {
                        r#"Cannot read the array length because "bases" is null"#
                    })
                })?;
            let n = bases.len() as i32;
            let at = |i: i32| checked(bases, if start_end { i } else { n - 1 - i });
            let mut base = at(0)?;
            let mut left = args.FLOW_SKIP_FIRST_N_FLOWS;
            // Keep the cyclic search exactly as in the reference, including
            // the lack of a fallback for a missing base in a nonempty order.
            while order.current()? != base {
                order.advance();
                left = left.wrapping_sub(1);
            }
            let mut size = 1;
            while size < n {
                let next = at(size)?;
                if next != base {
                    left = left.wrapping_sub(1);
                    if left <= 0 {
                        break;
                    }
                    base = next;
                    order.advance();
                    while order.current()? != base {
                        order.advance();
                        left = left.wrapping_sub(1);
                    }
                    if left <= 0 {
                        break;
                    }
                }
                size += 1;
            }
            return Ok(unclipped.wrapping_add(if start_end { size } else { -size }));
        }
        let known = if args.FLOW_Q_IS_KNOWN_END {
            Self::isAdapterClipped(rec)?
        } else {
            Self::isAdapterClippedWithQ(rec)?
        };
        if !known && !certain && Self::isQualityClipped(rec)? {
            return Ok(Self::END_INSIGNIFICANT_VALUE);
        }
        Ok(unclipped)
    }
    pub fn isAdapterClipped(r: &SAMRecord) -> JResult<bool> {
        Self::clippingTagContainsAny(r, &Self::CLIPPING_TAG_CONTAINS_A)
    }
    pub fn isAdapterClippedWithQ(r: &SAMRecord) -> JResult<bool> {
        Self::clippingTagContainsAny(r, &Self::CLIPPING_TAG_CONTAINS_AQ)
    }
    pub fn isQualityClipped(r: &SAMRecord) -> JResult<bool> {
        Self::clippingTagContainsAny(r, &Self::CLIPPING_TAG_CONTAINS_QZ)
    }
    fn clippingTagContainsAny(r: &SAMRecord, chars: &[char]) -> JResult<bool> {
        Ok(r.getStringAttribute(Self::CLIPPING_TAG_NAME)
            .map_err(|e| record_error(e.into()))?
            .is_some_and(|s| s.contains(chars)))
    }
}

struct FlowOrder<'a> {
    order: Option<&'a [u8]>,
    index: usize,
}
#[allow(non_snake_case)]
impl<'a> FlowOrder<'a> {
    fn new(rec: &'a SAMRecord) -> JResult<Self> {
        let own = rec
            .getReadGroup()
            .map_err(record_error)?
            .and_then(|g| g.getFlowOrder());
        let value=match own{
            Some(s)=>Some(s),
            None=>rec.getHeader().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMFileHeader.getReadGroups()" because "header" is null"#))?
                .getReadGroups().iter().find_map(|rg|rg.getFlowOrder()),
        };
        Ok(Self {
            order: value.map(str::as_bytes),
            index: 0,
        })
    }
    fn isValid(&self) -> bool {
        self.order.is_some()
    }
    fn advance(&mut self) {
        self.index += 1;
        if self.index >= self.order.unwrap_or_default().len() {
            self.index = 0;
        }
    }
    fn current(&self) -> JResult<u8> {
        checked(self.order.unwrap_or_default(), self.index as i32)
    }
}
