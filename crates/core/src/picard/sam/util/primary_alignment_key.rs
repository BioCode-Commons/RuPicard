//! Primary alignment identity and query-name ordering.
//!
//! In Java the enum component of `hashCode` is an identity hash, which differs
//! between processes. It is unobservable: the only collections of these keys
//! are the LinkedHashMaps of SamComparison, which iterate in insertion order
//! and find a key by `equals`. The ordinal takes its place here.
#![allow(non_snake_case)]
use crate::helpers::exceptions::{self, null};
use ruhtsjdk::htsjdk::samtools::SAMRecord;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::{
    any::Any,
    hash::{Hash, Hasher},
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[repr(u8)]
enum PairStatus {
    Unpaired,
    First,
    Second,
}

/// Native Eq and Hash allow lookup of valid SAM keys. Use equals and
/// compareTo for Java behavior on malformed records with null read names.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PrimaryAlignmentKey {
    pairStatus: PairStatus,
    readName: Option<JStr>,
}
impl PrimaryAlignmentKey {
    pub fn new(rec: Option<&SAMRecord>) -> JResult<Self> {
        let rec=rec.ok_or_else(||null("Cannot invoke \"htsjdk.samtools.SAMRecord.isSecondaryOrSupplementary()\" because \"rec\" is null"))?;
        let pairStatus = Self::status(rec)?;
        Ok(Self {
            pairStatus,
            readName: rec
                .tryGetReadName()
                .map_err(exceptions::record_error)?
                .map(JStr::from),
        })
    }

    fn status(rec: &SAMRecord) -> JResult<PairStatus> {
        if rec.isSecondaryOrSupplementary() {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                JStr::from("PrimaryAligmentKey cannot be a secondary or suplementary alignment"),
            ));
        }
        Ok(if !rec.getReadPairedFlag() {
            PairStatus::Unpaired
        } else if rec
            .getSecondOfPairFlag()
            .expect("paired flag checked on the same immutable record")
        {
            PairStatus::Second
        } else {
            PairStatus::First
        })
    }

    pub fn hashCode(&self) -> i32 {
        let name = self.readName.as_ref().map_or(0, JStr::hashCode);
        31_i32
            .wrapping_add(name)
            .wrapping_mul(31)
            .wrapping_add(self.pairStatus as i32)
    }
    pub fn equals(&self, o: Option<&dyn Any>) -> JResult<bool> {
        let Some(that) = o.and_then(|v| v.downcast_ref::<Self>()) else {
            return Ok(false);
        };
        if std::ptr::eq(self, that) {
            return Ok(true);
        }
        self.compareTo(Some(that)).map(|cmp| cmp == 0)
    }
    pub fn compareTo(&self, that: Option<&Self>) -> JResult<i32> {
        let that =
            that.ok_or_else(|| null("Cannot read field \"readName\" because \"that\" is null"))?;
        let left = self
            .readName
            .as_ref()
            .ok_or_else(|| {
                null("Cannot invoke \"String.compareTo(String)\" because \"this.readName\" is null")
            })?
            .as_units();
        let right = that
            .readName
            .as_ref()
            .ok_or_else(|| null("Cannot read field \"value\" because \"<parameter1>\" is null"))?
            .as_units();
        for (a, b) in left.iter().zip(right) {
            if a != b {
                return Ok(i32::from(*a) - i32::from(*b));
            }
        }
        if left.len() != right.len() {
            return Ok((left.len() as i32).wrapping_sub(right.len() as i32));
        }
        Ok(self.pairStatus as i32 - that.pairStatus as i32)
    }
}
impl Hash for PrimaryAlignmentKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        state.write_i32(self.hashCode());
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;
    fn record(name: Option<&str>, flags: i32) -> SAMRecord {
        let mut r = SAMRecord::new(None);
        r.setFlags(flags);
        r.setReadName(name);
        r
    }
    fn key(name: &str, flags: i32) -> PrimaryAlignmentKey {
        PrimaryAlignmentKey::new(Some(&record(Some(name), flags))).unwrap()
    }
    #[test]
    fn all_flags_and_invalid_records() {
        assert_eq!(
            PrimaryAlignmentKey::new(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        for flags in 0..4096 {
            let result = PrimaryAlignmentKey::new(Some(&record(Some("name"), flags)));
            if flags & 0x900 != 0 {
                assert_eq!(
                    result.unwrap_err().class,
                    "java.lang.IllegalArgumentException"
                );
            } else {
                let expected = if flags & 1 == 0 {
                    0
                } else if flags & 128 != 0 {
                    2
                } else {
                    1
                };
                assert_eq!(result.unwrap().pairStatus as i32, expected);
            }
        }
    }
    #[test]
    fn ordering_uses_code_units_and_exact_differences() {
        let a = key("name", 0);
        assert_eq!(a.compareTo(Some(&key("name", 129))).unwrap(), -2);
        assert_eq!(a.compareTo(Some(&key("namespace", 0))).unwrap(), -5);
        assert_eq!(a.compareTo(Some(&key("A", 1))).unwrap(), 45);
        assert_eq!(
            key("😀", 0).compareTo(Some(&key("\u{e000}", 0))).unwrap(),
            0xd83d - 0xe000
        );
    }
    #[test]
    fn null_name_distinguishes_aliases_from_copies() {
        let a = PrimaryAlignmentKey::new(Some(&record(None, 0))).unwrap();
        assert!(a.equals(Some(&a)).unwrap());
        assert!(!a.equals(None).unwrap());
        assert!(!a.equals(Some(&42)).unwrap());
        assert_eq!(
            a.equals(Some(&a.clone())).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_ne!(
            a.compareTo(None).unwrap_err().message,
            a.compareTo(Some(&a)).unwrap_err().message
        );
    }
    #[test]
    fn snapshot_is_independent_of_record_mutation() {
        let mut source = record(Some("original"), 65);
        let a = PrimaryAlignmentKey::new(Some(&source)).unwrap();
        source.setReadName("changed");
        source.setFlags(129);
        let b = key("original", 1);
        assert!(a.equals(Some(&b)).unwrap());
        assert_eq!(a.hashCode(), b.hashCode());
    }
    #[test]
    fn wrapping_java_name_component_and_colliding_lookups() {
        for flags in [0, 65, 129] {
            let a = key("Aa", flags);
            let b = key("BB", flags);
            assert_eq!(a.hashCode(), b.hashCode());
            let mut map = HashMap::from([(a, 1), (b, 2)]);
            assert_eq!(map.remove(&key("BB", flags)), Some(2));
            assert_eq!(map.remove(&key("Aa", flags)), Some(1));
            let long = "ab😀".repeat(78);
            assert_eq!(
                key(&long, flags)
                    .hashCode()
                    .wrapping_sub(key("", flags).hashCode()),
                JStr::from(long.as_str()).hashCode().wrapping_mul(31)
            );
        }
    }
}
