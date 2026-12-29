//! Port of picard/sam/markduplicates/UmiUtil.java (owner: T15).
#![allow(non_snake_case)]

use crate::helpers::exceptions;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue, SAMUtils, SAMUtilsError};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::ThrowableRef};
use std::borrow::Cow;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReadStrand {
    TOP,
    BOTTOM,
    UNKNOWN,
}
pub struct UmiUtil;
type Checked<T> = Result<T, ThrowableRef>;
fn exception(class: &'static str, message: Option<String>) -> ThrowableRef {
    match message {
        Some(message) => exceptions::error(class, message).into(),
        None => exceptions::without_message(class).into(),
    }
}
fn null(message: &str) -> ThrowableRef {
    exception("java.lang.NullPointerException", Some(message.into()))
}
fn strand_error(e: SAMUtilsError) -> ThrowableRef {
    let message = match &e {
        SAMUtilsError::Record(r) => r.getMessageOrNull().map(str::to_owned),
        _ => Some(e.getMessage()),
    };
    exception(e.className(), message)
}
impl UmiUtil {
    pub const DUPLEX_UMI_DELIMITER: &'static str = "-";
    pub const TOP_STRAND_DUPLEX: &'static str = "/A";
    pub const BOTTOM_STRAND_DUPLEX: &'static str = "/B";
    pub const CONTIG_SEPARATOR: &'static str = ":";
    pub const UMI_NAME_SEPARATOR: &'static str = "/";
    pub const INFERRED_UMI_TRANSIENT_TAG: &'static str = "inferredUmi";
    pub const ALLOWED_UMI: &'static str = "^[ATCGNatcgn-]*$";

    pub fn getTopStrandNormalizedUmi(
        record: Option<&SAMRecord>,
        tag: Option<&str>,
        duplex: bool,
    ) -> Checked<Option<String>> {
        Self::normalized_umi(record, tag, duplex).map(|value| value.map(Cow::into_owned))
    }

    pub(super) fn normalized_umi<'a>(
        record: Option<&'a SAMRecord>,
        tag: Option<&str>,
        duplex: bool,
    ) -> Checked<Option<Cow<'a, str>>> {
        let Some(tag) = tag else { return Ok(None) };
        let rec=record.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getStringAttribute(String)" because "record" is null"#))?;
        let Some(umi) = rec
            .getStringAttribute(tag)
            .map_err(|e| exception(e.className(), e.getMessageOrNull().map(str::to_owned)))?
        else {
            return Ok(None);
        };
        if !umi.bytes().all(|b| b"ATCGNatcgn-".contains(&b)) {
            return Err(exception(
                "picard.PicardException",
                Some(format!(
                    "UMI found with illegal characters.  UMIs must match the regular expression {}.",
                    Self::ALLOWED_UMI
                )),
            ));
        }
        if duplex {
            // String.split discards trailing empty substrings. The Java
            // diagnostic mentions equal lengths, but the check is arity only.
            let mut parts = umi.trim_end_matches('-').split('-');
            let pair = (parts.next(), parts.next(), parts.next());
            let (Some(left), Some(right), None) = pair else {
                return Err(exception(
                    "picard.PicardException",
                    Some(format!(
                        "Duplex UMIs must be of the form X-Y where X and Y are equal length UMIs, for example AT-GA.  Found UMI, {umi}"
                    )),
                ));
            };
            if Self::getStrand(Some(rec))? == ReadStrand::BOTTOM {
                return Ok(Some(Cow::Owned(format!("{right}-{left}"))));
            }
        }
        Ok(Some(Cow::Borrowed(umi)))
    }
    pub fn getStrand(record: Option<&SAMRecord>) -> Checked<ReadStrand> {
        let rec=record.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadUnmappedFlag()" because "rec" is null"#))?;
        let read = || -> Result<ReadStrand, SAMUtilsError> {
            if rec.getReadUnmappedFlag() || rec.getMateUnmappedFlag()? {
                return Ok(ReadStrand::UNKNOWN);
            }
            let reference = rec.getReferenceIndex()?;
            let mate = rec.getMateReferenceIndex()?;
            let earlier = if reference != mate {
                reference < mate
            } else {
                let pos = if rec.getReadNegativeStrandFlag() {
                    rec.getUnclippedEnd()?
                } else {
                    rec.getUnclippedStart()?
                };
                let other = if rec.getMateNegativeStrandFlag()? {
                    SAMUtils::getMateUnclippedEnd(rec)?
                } else {
                    SAMUtils::getMateUnclippedStart(rec)?
                };
                pos <= other
            };
            Ok(if rec.getFirstOfPairFlag()? == earlier {
                ReadStrand::TOP
            } else {
                ReadStrand::BOTTOM
            })
        };
        read().map_err(strand_error)
    }
    pub fn setMolecularIdentifier(
        record: Option<&mut SAMRecord>,
        assigned: Option<&str>,
        tag: Option<&str>,
        duplex: bool,
    ) -> Checked<()> {
        let Some(tag) = tag else { return Ok(()) };
        let rec = record.ok_or_else(|| {
            null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getContig()" because "rec" is null"#)
        })?;
        let contig = rec.getContig().unwrap_or("null");
        let start = if rec.getReadNegativeStrandFlag() {
            rec.getAlignmentStart()
        } else {
            rec.getMateAlignmentStart()
        };
        let mut id = format!(
            "{contig}{}{}{}{}",
            Self::CONTIG_SEPARATOR,
            start,
            Self::UMI_NAME_SEPARATOR,
            assigned.unwrap_or("null")
        );
        if duplex {
            id.push_str(match Self::getStrand(Some(rec))? {
                ReadStrand::TOP => Self::TOP_STRAND_DUPLEX,
                ReadStrand::BOTTOM => Self::BOTTOM_STRAND_DUPLEX,
                ReadStrand::UNKNOWN => "",
            });
        }
        rec.setAttribute(tag, SAMTagValue::String(id))
            .map_err(|e| exception(e.className(), e.getMessageOrNull().map(str::to_owned)))
    }
    pub fn getUmiLength(umi: Option<&JStr>) -> Checked<i32> {
        let units = umi
            .ok_or_else(|| null(r#"Cannot invoke "String.length()" because "umi" is null"#))?
            .as_units();
        Ok(units.iter().filter(|&&v| v != 45).count() as i32)
    }
}
#[cfg(test)]
mod umi_tests {
    use super::*;
    #[test]
    fn null_tags_skip_record_access() {
        assert!(matches!(
            UmiUtil::getTopStrandNormalizedUmi(None, None, true),
            Ok(None)
        ));
        assert!(UmiUtil::setMolecularIdentifier(None, None, None, true).is_ok());
    }
    #[test]
    fn length_counts_code_units_except_hyphens() {
        assert_eq!(
            UmiUtil::getUmiLength(Some(&JStr::from("A---T-𐐀"))).ok(),
            Some(4)
        );
        assert!(UmiUtil::getUmiLength(None).is_err());
    }
}
