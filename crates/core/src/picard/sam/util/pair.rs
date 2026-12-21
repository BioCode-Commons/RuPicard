//! Port of `picard/sam/util/Pair.java` (owner: U-SAMUTIL).

use rupicard_jdk::java::lang::{
    j_str::JStr,
    object::JavaHash,
    throwable::{JResult, JavaException},
};
use std::{any::Any, fmt};

/// Values stored by Picard are Java Comparables. String comparisons must
/// return the actual UTF-16 difference, including its magnitude.
pub trait Component: Eq {
    fn compare_component(&self, other: Option<&Self>) -> JResult<i32>;
    fn append_to(&self, out: &mut JStr);
}

fn null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

fn required<T>(value: Option<&T>) -> JResult<&T> {
    value.ok_or_else(|| null(r#"Cannot read field "value" because "<parameter1>" is null"#))
}

impl Component for i32 {
    fn compare_component(&self, other: Option<&Self>) -> JResult<i32> {
        Ok(self.cmp(required(other)?) as i32)
    }
    fn append_to(&self, out: &mut JStr) {
        out.push_str(&self.to_string());
    }
}

impl Component for JStr {
    fn compare_component(&self, other: Option<&Self>) -> JResult<i32> {
        let other = required(other)?;
        for (&a, &b) in self.as_units().iter().zip(other.as_units()) {
            if a != b {
                return Ok(i32::from(a) - i32::from(b));
            }
        }
        Ok(self.length() - other.length())
    }
    fn append_to(&self, out: &mut JStr) {
        out.push_jstr(self);
    }
}

impl Component for String {
    fn compare_component(&self, other: Option<&Self>) -> JResult<i32> {
        JStr::from(self).compare_component(Some(&JStr::from(required(other)?)))
    }
    fn append_to(&self, out: &mut JStr) {
        out.push_str(self);
    }
}

/// Java permits null elements. Non-null stratification keys can use Ord
/// directly. Use compareTo for nullable pairs, as mismatched nulls throw.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Pair<X, Y> {
    left: Option<X>,
    right: Option<Y>,
}

#[allow(non_snake_case)]
impl<X, Y> Pair<X, Y> {
    pub fn new(left: Option<X>, right: Option<Y>) -> Self {
        Self { left, right }
    }
    pub fn getLeft(&self) -> Option<&X> {
        self.left.as_ref()
    }
    pub fn getRight(&self) -> Option<&Y> {
        self.right.as_ref()
    }

    pub fn equals(&self, other: Option<&dyn Any>) -> bool
    where
        X: Eq + 'static,
        Y: Eq + 'static,
    {
        other.and_then(|o| o.downcast_ref::<Self>()) == Some(self)
    }

    pub fn hashCode(&self) -> i32
    where
        X: JavaHash,
        Y: JavaHash,
    {
        // The original uses Objects.hash despite the comment about XOR.
        31_i32
            .wrapping_add(self.left.java_hash())
            .wrapping_mul(31)
            .wrapping_add(self.right.java_hash())
    }
    pub fn toString(&self) -> JStr
    where
        X: Component,
        Y: Component,
    {
        let mut out = JStr::new();
        self.append_to(&mut out);
        out
    }
    pub fn compareTo(&self, other: Option<&Self>) -> JResult<i32>
    where
        X: Component,
        Y: Component,
    {
        let other = other.ok_or_else(|| null(r#"Cannot read field "left" because "o" is null"#))?;
        let left = match (self.getLeft(), other.getLeft()) {
            (None, None) => 0,
            (None, Some(_)) => {
                return Err(null(
                    r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "this.left" is null"#,
                ));
            }
            (Some(a), b) => a.compare_component(b)?,
        };
        if left != 0 {
            return Ok(left);
        }
        match (self.getRight(), other.getRight()) {
            (None, None) => Ok(0),
            (None, Some(_)) => Err(null(
                r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "this.right" is null"#,
            )),
            (Some(a), b) => a.compare_component(b),
        }
    }
}

impl<X: JavaHash, Y: JavaHash> JavaHash for Pair<X, Y> {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}
impl<X: Component, Y: Component> Component for Pair<X, Y> {
    fn compare_component(&self, other: Option<&Self>) -> JResult<i32> {
        self.compareTo(other)
    }
    fn append_to(&self, out: &mut JStr) {
        if let Some(v) = self.getLeft() {
            v.append_to(out)
        } else {
            out.push_str("null")
        }
        out.push_unit(b',' as u16);
        if let Some(v) = self.getRight() {
            v.append_to(out)
        } else {
            out.push_str("null")
        }
    }
}

impl<X: fmt::Display, Y: fmt::Display> fmt::Display for Pair<X, Y> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some(v) = self.getLeft() {
            write!(f, "{v}")?
        } else {
            f.write_str("null")?
        }
        f.write_str(",")?;
        if let Some(v) = self.getRight() {
            write!(f, "{v}")
        } else {
            f.write_str("null")
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn java_nullable_comparison_and_hash() {
        let a = Pair::<i32, i32>::new(None, None);
        let b = Pair::new(Some(1), None);
        assert_eq!(a.compareTo(Some(&a)), Ok(0));
        assert_eq!(a.hashCode(), 961);
        assert_eq!(a.toString(), "null,null");
        assert!(a.equals(Some(&a)));
        assert!(!a.equals(Some(&1)));
        assert!(!a.equals(None));
        assert!(a.compareTo(Some(&b)).is_err());
        assert!(b.compareTo(Some(&a)).is_err());
        assert!(b.compareTo(None).is_err());
    }

    #[test]
    fn first_nonzero_difference_stops_comparison() {
        let a = Pair::<JStr, i32>::new(Some("az".into()), None);
        let b = Pair::new(Some("ad".into()), Some(1));
        assert_eq!(a.compareTo(Some(&b)), Ok(22));
        let c = Pair::new(Some(a), Some(JStr::from_units(vec![0xd800])));
        assert_eq!(c.toString().as_units().last(), Some(&0xd800));
    }
}
