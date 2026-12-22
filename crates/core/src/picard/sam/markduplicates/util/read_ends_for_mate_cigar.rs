//! Port of `picard/sam/markduplicates/util/ReadEndsForMateCigar.java` (owner: T17).

use ruhtsjdk::htsjdk::samtools::{
    Cigar, SAMFileHeader, SAMRecord, SAMRecordError, SAMUtils, SAMUtilsError, util::CoordMath,
};

use super::{
    optical_duplicate_finder::OpticalDuplicateFinder,
    physical_location_for_mate_cigar_set::{PhysicalLocationForMateCigarSet, ReadEndSet},
    read_ends::ReadEnds,
    sam_record_with_ordinal_and_set_duplicate_read_flag::SamRecordWithOrdinalAndSetDuplicateReadFlag,
};
use crate::picard::sam::util::physical_location::DelegatesLocation;
use ruhtsjdk::htsjdk::samtools::SAMTagValue;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    ops::{Deref, DerefMut},
    rc::Rc,
};

/// MarkDuplicatesWithMateCigarIterator supplies this concrete SamRecordWithOrdinal.
/// Retain the wrapper as well as the record so setRecord is visible to all reads.
pub type MateOrdinal = Rc<RefCell<SamRecordWithOrdinalAndSetDuplicateReadFlag>>;
pub type MateLocationSet = Rc<RefCell<PhysicalLocationForMateCigarSet<ReadEndsForMateCigar>>>;
pub type MateReadSet = Rc<RefCell<ReadEndSet<ReadEndsForMateCigar>>>;

pub struct ReadEndsForMateCigar {
    pub ends: ReadEnds,
    pub has_unmapped: i8,
    pub sam_record_with_ordinal: Option<MateOrdinal>,
    location_set: Option<MateLocationSet>,
}

impl Deref for ReadEndsForMateCigar {
    type Target = ReadEnds;
    fn deref(&self) -> &ReadEnds {
        &self.ends
    }
}
impl DerefMut for ReadEndsForMateCigar {
    fn deref_mut(&mut self) -> &mut ReadEnds {
        &mut self.ends
    }
}
impl DelegatesLocation for ReadEndsForMateCigar {}

fn npe(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}
fn picard(message: &str) -> JavaException {
    JavaException {
        class: "picard.PicardException",
        message: Some(message.into()),
    }
}
fn from_record(e: SAMRecordError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}
fn from_utils(e: SAMUtilsError) -> JavaException {
    match e {
        SAMUtilsError::Record(e) => from_record(e),
        e => JavaException {
            class: e.className(),
            message: Some(e.getMessage().into()),
        },
    }
}

#[allow(non_snake_case)]
impl ReadEndsForMateCigar {
    pub fn new<'h, 'f>(
        header: impl Into<Option<&'h SAMFileHeader>>,
        sam_record_with_ordinal: impl Into<Option<MateOrdinal>>,
        optical_duplicate_finder: impl Into<Option<&'f mut OpticalDuplicateFinder>>,
        library_id: i16,
    ) -> JResult<Self> {
        Self::with_mate_cigar(
            header,
            sam_record_with_ordinal,
            optical_duplicate_finder,
            library_id,
            None,
        )
    }

    pub(crate) fn with_mate_cigar<'h, 'f>(
        header: impl Into<Option<&'h SAMFileHeader>>,
        sam_record_with_ordinal: impl Into<Option<MateOrdinal>>,
        optical_duplicate_finder: impl Into<Option<&'f mut OpticalDuplicateFinder>>,
        library_id: i16,
        mate_cigar: Option<&Cigar>,
    ) -> JResult<Self> {
        let mut result = Self {
            ends: ReadEnds::default(),
            has_unmapped: 0,
            sam_record_with_ordinal: sam_record_with_ordinal.into(),
            location_set: None,
        };
        let handle=result.getRecord()?.ok_or_else(||npe(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReferenceIndex()" because "record" is null"#))?;
        let r = handle.borrow();
        result.read1_reference_index = r.getReferenceIndex().map_err(from_record)?;
        let reverse = r.getReadNegativeStrandFlag();
        result.read1_coordinate = if reverse {
            r.getUnclippedEnd()
        } else {
            r.getUnclippedStart()
        }
        .map_err(from_record)?;
        if r.getReadUnmappedFlag() {
            return Err(picard("Found an unexpected unmapped read"));
        }
        if r.getReadPairedFlag() && !r.getMateUnmappedFlag().map_err(from_record)? {
            result.read2_reference_index = r.getMateReferenceIndex().map_err(from_record)?;
            let mate_reverse = r.getMateNegativeStrandFlag().map_err(from_record)?;
            result.read2_coordinate = match (mate_cigar, mate_reverse) {
                (Some(cigar), true) => {
                    let end =
                        CoordMath::getEnd(r.getMateAlignmentStart(), cigar.getReferenceLength());
                    SAMUtils::getUnclippedEnd(end, cigar)
                }
                (Some(cigar), false) => {
                    SAMUtils::getUnclippedStart(r.getMateAlignmentStart(), cigar)
                }
                (None, true) => SAMUtils::getMateUnclippedEnd(&r).map_err(from_utils)?,
                (None, false) => SAMUtils::getMateUnclippedStart(&r).map_err(from_utils)?,
            };
            result.orientation = ReadEnds::getOrientationByte(reverse, mate_reverse);
            result.orientation_for_optical_duplicates =
                if r.getFirstOfPairFlag().map_err(from_record)? {
                    result.orientation
                } else {
                    ReadEnds::getOrientationByte(mate_reverse, reverse)
                };
        } else {
            result.orientation = if reverse { ReadEnds::R } else { ReadEnds::F };
        }
        result.library_id = library_id;
        if r.getReadUnmappedFlag()
            || (r.getReadPairedFlag() && r.getMateUnmappedFlag().map_err(from_record)?)
        {
            result.has_unmapped = 1;
        }
        let finder=optical_duplicate_finder.into().ok_or_else(||npe(r#"Cannot invoke "picard.sam.markduplicates.util.OpticalDuplicateFinder.addLocationInformation(String, picard.sam.util.PhysicalLocation)" because "opticalDuplicateFinder" is null"#))?;
        let name = r.getReadName().ok_or_else(|| {
            npe(r#"Cannot invoke "String.equals(Object)" because "readName" is null"#)
        })?;
        if finder.parser.addLocationInformation(name, &mut result)? {
            result.read_group = 0;
            let id = match r.getAttribute("RG").map_err(|e| from_record(e.into()))? {
                None => None,
                Some(SAMTagValue::String(s)) => Some(s.as_str()),
                Some(v) => {
                    let class = v.className();
                    return Err(JavaException{class:"java.lang.ClassCastException",message:Some(format!("class {class} cannot be cast to class java.lang.String ({class} and java.lang.String are in module java.base of loader 'bootstrap')").into())});
                }
            };
            let groups=header.into().ok_or_else(||npe(r#"Cannot invoke "htsjdk.samtools.SAMFileHeader.getReadGroups()" because "header" is null"#))?.getReadGroups();
            if let Some(id) = id {
                for group in groups {
                    let group_id=group.getReadGroupId().ok_or_else(||npe(r#"Cannot invoke "String.equals(Object)" because the return value of "htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()" is null"#))?;
                    if group_id == id {
                        break;
                    }
                    result.read_group = result.read_group.wrapping_add(1);
                }
            }
        }
        Ok(result)
    }

    /// The Java copy constructor intentionally leaves the optical orientation,
    /// duplicate bit and location set at their superclass or field defaults.
    pub fn copy<'a>(
        other: impl Into<Option<&'a Self>>,
        ordinal: impl Into<Option<MateOrdinal>>,
    ) -> JResult<Self> {
        let other = other
            .into()
            .ok_or_else(|| npe(r#"Cannot read field "readGroup" because "other" is null"#))?;
        Ok(Self {
            ends: ReadEnds {
                location: other.location,
                read_group: other.read_group,
                read1_reference_index: other.read1_reference_index,
                read1_coordinate: other.read1_coordinate,
                read2_reference_index: other.read2_reference_index,
                read2_coordinate: other.read2_coordinate,
                orientation: other.orientation,
                library_id: other.library_id,
                ..ReadEnds::default()
            },
            has_unmapped: other.has_unmapped,
            sam_record_with_ordinal: ordinal.into(),
            location_set: None,
        })
    }
    pub fn getSamRecordIndex(&self) -> Option<MateOrdinal> {
        self.sam_record_with_ordinal.clone()
    }
    pub fn getRecord(&self) -> JResult<Option<Rc<RefCell<SAMRecord>>>> {
        let ordinal=self.sam_record_with_ordinal.as_ref().ok_or_else(||npe(r#"Cannot invoke "htsjdk.samtools.util.SamRecordWithOrdinal.getRecord()" because "this.samRecordWithOrdinal" is null"#))?;
        Ok(ordinal.borrow().getRecord())
    }
    pub fn getRecordReadName(&self) -> JResult<Option<String>> {
        let handle=self.getRecord()?.ok_or_else(||npe(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadName()" because the return value of "htsjdk.samtools.util.SamRecordWithOrdinal.getRecord()" is null"#))?;
        Ok(handle.borrow().getReadName().map(str::to_owned))
    }
    pub fn isPaired(&self) -> JResult<bool> {
        let handle=self.getRecord()?.ok_or_else(||npe(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadPairedFlag()" because the return value of "picard.sam.markduplicates.util.ReadEndsForMateCigar.getRecord()" is null"#))?;
        Ok(handle.borrow().getReadPairedFlag())
    }
    pub fn getReadEndSetForOpticalDuplicates(&mut self) -> JResult<MateReadSet> {
        let locations = self
            .location_set
            .as_ref()
            .ok_or_else(|| picard("Already called getReadEndSetForOpticalDuplicates"))?;
        let members = locations.borrow().getReadEnds();
        self.location_set = None;
        Ok(members)
    }
    pub fn getLocationSet(&self) -> Option<MateLocationSet> {
        self.location_set.clone()
    }
    pub fn removeLocationSet(&mut self) -> Option<MateLocationSet> {
        self.location_set.take()
    }
    pub fn setLocationSet(&mut self, location_set: impl Into<Option<MateLocationSet>>) {
        self.location_set = location_set.into();
    }
}
