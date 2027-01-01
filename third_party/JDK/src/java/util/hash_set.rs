// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.HashSet`: a `HashMap` with dummy values, so its order is the map's (see
//! [`super::hash_map`] for the model). Inferred from black-box observation of the reference JVM:
//! - `add` is `HashMap.put` (append to the bucket list, tree-bin rule at 8 existing keys).
//! - `addAll(c)` adds one element at a time in `c`'s order; it does not presize.
//! - `HashSet(Collection c)` is `HashSet(Math.max((int)(c.size() / .75f) + 1, 16))` followed by
//!   `addAll(c)`; `c.size()` counts duplicates.
//!
//! For generic keys an insertion that would treeify a bin fails with [`JdkUnsupported::Treeify`], and the set stays
//! failed: every later operation returns the same error (L19.2; see [`super::hash_map`]).
//!
//! Surface (B4J fix round, M3/M4): `HashSet()`, `HashSet(int)`, `HashSet(Collection)`, and the
//! `Set`/`Collection` operations `add`, `addAll`, `contains`, `iterator`, `size`, `isEmpty`.

#![allow(non_snake_case)]

use std::borrow::Borrow;

use super::hash_map::{IllegalArgumentException, LinkOrder, Table};
use crate::java::lang::object::{JavaEq, JavaHash};
use crate::java::lang::throwable::JdkUnsupported;

pub struct HashSet<K> {
    t: Table<K, ()>,
    failed: bool,
}

impl<K> Default for HashSet<K> {
    fn default() -> Self {
        Self::new()
    }
}

/// Initial capacity `HashSet(Collection c)` uses for a collection of `size` elements.
fn collectionCapacity(size: usize) -> i32 {
    let c = (size as f32 / 0.75f32) as i32;
    c.wrapping_add(1).max(16)
}

/// Non-null String keys have a known JDK ordering even when a bucket
/// becomes a tree. Borrow the source strings for the lifetime of this set.
#[derive(Default)]
pub struct BorrowedStringSet<'a>(super::hash_map::BorrowedStringValueMap<'a, ()>);

impl<'a> BorrowedStringSet<'a> {
    pub fn fromCollection(items: impl ExactSizeIterator<Item = &'a str>) -> Self {
        let mut set = Self(
            super::hash_map::BorrowedStringValueMap::withCapacity(collectionCapacity(items.len()))
                .expect("collection capacity is at least 16"),
        );
        for item in items {
            set.add(item);
        }
        set
    }

    pub fn add(&mut self, item: &'a str) -> bool {
        self.0.put(Some(item), ()).is_none()
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = &'a str> + '_ {
        self.0.keySet().map(|key| key.expect("non-null String key"))
    }
}

impl<K> HashSet<K> {
    /// `HashSet()`.
    pub fn new() -> Self {
        HashSet {
            t: Table::new(LinkOrder::Hash),
            failed: false,
        }
    }

    /// `HashSet(int initialCapacity)`.
    pub fn withCapacity(initialCapacity: i32) -> Result<Self, IllegalArgumentException> {
        Ok(HashSet {
            t: Table::withCapacity(initialCapacity, LinkOrder::Hash)?,
            failed: false,
        })
    }

    /// `size()`. Not order-dependent, but strict like every other operation once failed (L19.2).
    pub fn size(&self) -> Result<usize, JdkUnsupported> {
        self.check()?;
        Ok(self.t.size())
    }

    /// `isEmpty()`; strict like `size()`.
    pub fn isEmpty(&self) -> Result<bool, JdkUnsupported> {
        self.check()?;
        Ok(self.t.size() == 0)
    }

    /// Diagnostic (tests): the backing map's table length as its serialized form reports it.
    pub fn capacity(&self) -> usize {
        self.t.capacity()
    }

    /// Diagnostic (tests): true once an operation returned [`JdkUnsupported::Treeify`].
    pub fn isFailed(&self) -> bool {
        self.failed
    }

    fn check(&self) -> Result<(), JdkUnsupported> {
        if self.failed {
            Err(JdkUnsupported::Treeify)
        } else {
            Ok(())
        }
    }

    /// `iterator()`: elements in the JVM's order.
    pub fn iter(&self) -> Result<impl ExactSizeIterator<Item = &K> + '_, JdkUnsupported> {
        self.check()?;
        Ok(self.t.iter().map(|(k, _)| k))
    }
}

impl<K: JavaHash + JavaEq> HashSet<K> {
    /// `HashSet(Collection c)` with `c` iterated in `items`' order (`items.len()` is `c.size()`).
    pub fn fromCollection<I>(items: I) -> Result<Self, JdkUnsupported>
    where
        I: IntoIterator<Item = K>,
        I::IntoIter: ExactSizeIterator,
    {
        let it = items.into_iter();
        let mut s = match HashSet::withCapacity(collectionCapacity(it.len())) {
            Ok(s) => s,
            Err(_) => unreachable!("capacity is at least 16"),
        };
        s.addAll(it)?;
        Ok(s)
    }

    /// `add(e)`: true if it was not present. An insertion that would treeify a bin fails.
    pub fn add(&mut self, e: K) -> Result<bool, JdkUnsupported> {
        self.check()?;
        let p = self.t.put(e, ());
        if p.treeified {
            self.failed = true;
            return Err(JdkUnsupported::Treeify.raise());
        }
        Ok(p.old.is_none())
    }

    /// `addAll(c)`: true if anything was added.
    pub fn addAll<I: IntoIterator<Item = K>>(&mut self, items: I) -> Result<bool, JdkUnsupported> {
        self.check()?;
        let mut changed = false;
        for k in items {
            changed |= self.add(k)?;
        }
        Ok(changed)
    }

    /// `contains(o)`.
    pub fn contains<Q>(&self, o: &Q) -> Result<bool, JdkUnsupported>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.check()?;
        Ok(self.t.containsKey(o))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn treeify_is_a_sticky_strict_failure() {
        let mut s: HashSet<i32> = HashSet::withCapacity(64).unwrap();
        assert_eq!(s.addAll((0..8).map(|k| k * 64)), Ok(true));
        assert_eq!(s.add(512), Err(JdkUnsupported::Treeify));
        assert!(s.isFailed());
        assert!(s.iter().is_err());
        assert!(s.contains(&0).is_err());
        assert!(s.add(1).is_err());
        assert!(HashSet::fromCollection((0..9).map(|k| k * 64)).is_ok()); // 16 → 32 → 64, no tree
        assert!(HashSet::fromCollection((0..100).map(|k| k * 128)).is_err());
    }
}
