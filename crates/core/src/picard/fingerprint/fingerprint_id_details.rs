//! Port of picard/fingerprint/FingerprintIdDetails.java (owner: U-FP).
#![allow(non_snake_case)]

use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;
use rupicard_jdk::java::lang::{
    integer,
    j_str::JStr,
    object::{JavaEq, JavaHash},
    throwable::{JResult, JavaException},
};
use std::{
    any::Any,
    hash::{Hash, Hasher},
    sync::{Arc, LazyLock},
};

pub type Text = Arc<JStr>;
fn text(s: &str) -> Text {
    Arc::new(JStr::from(s))
}
fn null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(JStr::from(message)),
    }
}

// The question mark and the empty string are shared Java string literals.
// Integer.valueOf caches the standard boxed range, including the -1 default.
static UNKNOWN: LazyLock<Text> = LazyLock::new(|| text("?"));
static EMPTY: LazyLock<Text> = LazyLock::new(|| text(""));
static MULTIPLE: LazyLock<Text> =
    LazyLock::new(|| text(FingerprintIdDetails::multipleValuesString));
fn boxed(value: i32) -> Arc<i32> {
    static SMALL: LazyLock<[Arc<i32>; 256]> =
        LazyLock::new(|| std::array::from_fn(|i| Arc::new(i as i32 - 128)));
    if (-128..=127).contains(&value) {
        SMALL[(value + 128) as usize].clone()
    } else {
        Arc::new(value)
    }
}

#[derive(Debug, Default, Clone)]
pub struct FingerprintIdDetails {
    pub platformUnit: Option<Text>,
    pub runBarcode: Option<Text>,
    pub runLane: Option<Arc<i32>>,
    pub molecularBarcode: Option<Text>,
    pub library: Option<Text>,
    pub file: Option<Text>,
    pub sample: Option<Text>,
    pub group: Option<Text>,
}

impl FingerprintIdDetails {
    #[allow(non_upper_case_globals)]
    pub const multipleValuesString: &'static str = "<MULTIPLE_VALUES>";

    pub fn new() -> Self {
        Self::default()
    }

    pub fn from_platform_unit(platformUnit: Option<Text>, file: Option<Text>) -> Self {
        let mut value = Self::new();
        value.getPlatformUnitDetails(platformUnit.as_deref());
        value.platformUnit = platformUnit;
        value.file = file;
        value
    }

    pub fn from_group(rg: Option<&SAMReadGroupRecord>, file: Option<Text>) -> JResult<Self> {
        let rg = rg.ok_or_else(|| {
 null(r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getPlatformUnit()" because "rg" is null"#)
 })?;
        let mut value = Self::from_platform_unit(rg.getPlatformUnit().map(text), file);
        value.sample = rg.getSample().map(text);
        value.library = rg.getLibrary().map(text);
        Ok(value)
    }

    pub fn equals(&self, other: Option<&dyn Any>) -> bool {
        other
            .and_then(|o| o.downcast_ref::<Self>())
            .is_some_and(|that| self == that)
    }

    pub fn hashCode(&self) -> i32 {
        [
            self.runBarcode.java_hash(),
            self.runLane.java_hash(),
            self.molecularBarcode.java_hash(),
            self.library.java_hash(),
            self.file.java_hash(),
            self.sample.java_hash(),
        ]
        .into_iter()
        .fold(self.platformUnit.java_hash(), |acc, n| {
            acc.wrapping_mul(31).wrapping_add(n)
        })
    }

    pub fn merge(&mut self, other: Option<&Self>) -> JResult<&mut Self> {
        let other = other
            .ok_or_else(|| null(r#"Cannot read field "platformUnit" because "other" is null"#))?;
        let merge_text = |a: &Option<Text>, b: &Option<Text>| {
            Self::equalValueOrElse(a, b, Some(MULTIPLE.clone()))
        };
        self.platformUnit = merge_text(&self.platformUnit, &other.platformUnit);
        self.runBarcode = merge_text(&self.runBarcode, &other.runBarcode);
        self.runLane = Self::equalValueOrElse(&self.runLane, &other.runLane, Some(boxed(i32::MIN)));
        self.library = merge_text(&self.library, &other.library);
        self.file = merge_text(&self.file, &other.file);
        self.sample = merge_text(&self.sample, &other.sample);
        self.molecularBarcode = merge_text(&self.molecularBarcode, &other.molecularBarcode);
        Ok(self)
    }

    /// A self-merge keeps every reference, including prior conflict markers.
    pub fn merge_self(&mut self) -> &mut Self {
        self
    }

    fn equalValueOrElse<T: PartialEq + Clone>(
        lhs: &Option<T>,
        rhs: &Option<T>,
        orElse: Option<T>,
    ) -> Option<T> {
        match (lhs, rhs) {
            (_, None) => lhs.clone(),
            (None, _) => rhs.clone(),
            (Some(l), Some(r)) if l == r => lhs.clone(),
            _ => orElse,
        }
    }

    pub fn getPlatformUnit(&self) -> Option<Text> {
        self.platformUnit.clone()
    }

    pub fn getSample(&self) -> Option<Text> {
        self.sample.clone()
    }

    fn getPlatformUnitDetails(&mut self, puString: Option<&JStr>) {
        self.runBarcode = Some(UNKNOWN.clone());
        self.runLane = Some(boxed(-1));
        self.molecularBarcode = Some(UNKNOWN.clone());
        let Some(pu) = puString else { return };
        // String.split("\\.") discards *all* trailing empty parts and
        // preserves leading and interior empty parts. Work in UTF-16 so
        // malformed surrogates elsewhere in the tag survive unchanged.
        let units = pu.as_units();
        let dot = b'.' as u16;
        let Some(end) = units.iter().rposition(|&u| u != dot) else {
            return;
        };
        let mut parts = units[..=end].split(|&u| u == dot);
        let Some(barcode) = parts.next() else { return };
        let Some(lane) = parts.next() else { return };
        let molecular = parts.next();
        if parts.next().is_some() {
            return;
        }
        let part = |value: &[u16]| {
            if value.is_empty() {
                EMPTY.clone()
            } else {
                Arc::new(JStr::from_slice(value))
            }
        };
        self.runBarcode = Some(part(barcode));
        self.molecularBarcode = Some(part(molecular.unwrap_or_default()));
        if let Ok(n) = integer::parseInt(&JStr::from_slice(lane)) {
            self.runLane = Some(boxed(n));
        }
    }
}

impl PartialEq for FingerprintIdDetails {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self, other)
            || (self.platformUnit == other.platformUnit
                && self.runBarcode == other.runBarcode
                && self.runLane == other.runLane
                && self.molecularBarcode == other.molecularBarcode
                && self.library == other.library
                && self.file == other.file
                && self.sample == other.sample)
    }
}
impl Eq for FingerprintIdDetails {}
impl JavaHash for FingerprintIdDetails {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}
impl JavaEq for FingerprintIdDetails {
    fn java_equals(&self, other: &Self) -> bool {
        self == other
    }
}
impl Hash for FingerprintIdDetails {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.hashCode().hash(state)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn default_and_missing_pu_are_distinct() {
        let default = FingerprintIdDetails::new();
        let missing = FingerprintIdDetails::from_platform_unit(None, None);
        assert_eq!(default.hashCode(), 0);
        assert_ne!(default, missing);
        assert_eq!(missing.runLane.as_deref(), Some(&-1));
        assert!(Arc::ptr_eq(
            missing.runBarcode.as_ref().unwrap(),
            missing.molecularBarcode.as_ref().unwrap()
        ));
    }
    #[test]
    fn private_parser_resets_only_three_fields() {
        let mut id = FingerprintIdDetails::from_platform_unit(Some(text("a.+３.x..")), None);
        assert_eq!(*id.runLane.as_ref().unwrap().as_ref(), 3);
        assert_eq!(id.molecularBarcode, Some(text("x")));
        id.getPlatformUnitDetails(Some(&JStr::from(".2147483648..")));
        assert_eq!(id.runLane.as_deref(), Some(&-1));
        assert_eq!(id.runBarcode, Some(text("")));
        assert_eq!(id.molecularBarcode, Some(text("")));
        assert_eq!(id.platformUnit, Some(text("a.+３.x..")));
        id.getPlatformUnitDetails(None);
        assert_eq!(id.runBarcode, Some(text("?")));
    }
    #[test]
    fn group_ignored_conflict_and_references() {
        let mut l = FingerprintIdDetails::from_platform_unit(Some(text("F.1011.A")), None);
        let r = FingerprintIdDetails::from_platform_unit(Some(text("F.1011.A")), None);
        l.group = Some(text("sample"));
        assert_eq!(l, r);
        let before = l.clone();
        assert_eq!(l.hashCode(), r.hashCode());
        l.merge(Some(&r)).unwrap();
        assert!(Arc::ptr_eq(
            l.runLane.as_ref().unwrap(),
            before.runLane.as_ref().unwrap()
        ));
        let s = FingerprintIdDetails::from_platform_unit(Some(text("S.3.B")), None);
        l.merge(Some(&s)).unwrap();
        assert_eq!(l.runLane.as_deref(), Some(&i32::MIN));
        assert_eq!(l.platformUnit, Some(text("<MULTIPLE_VALUES>")));
        assert_eq!(l.group, Some(text("sample")));
        let old = l.clone();
        l.merge(None).unwrap_err();
        assert_eq!(l, old);
        assert_eq!(
            FingerprintIdDetails::equalValueOrElse(&Some(0), &Some(1), None),
            None
        );
    }
}
