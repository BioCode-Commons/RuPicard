// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.LinkedHashSet`: insertion order (re-adding an element does not move it). Tree bins
//! do not affect linked order, so it never fails on treeification.
//!
//! Surface (B4J fix round, M3/M4): `LinkedHashSet(int)` and the `Set`/`Collection` operations
//! `add`, `addAll`, `contains`, `iterator`, `size`, `isEmpty`.

#![allow(non_snake_case)]

use std::borrow::Borrow;

use super::hash_map::{IllegalArgumentException, LinkOrder, Table};
use crate::java::lang::object::{JavaEq, JavaHash};

pub struct LinkedHashSet<K> {
    t: Table<K, ()>,
}

impl<K> LinkedHashSet<K> {
    /// `LinkedHashSet(int initialCapacity)`.
    pub fn withCapacity(c: i32) -> Result<Self, IllegalArgumentException> {
        Ok(LinkedHashSet {
            t: Table::withCapacity(c, LinkOrder::Insertion)?,
        })
    }

    /// `size()`.
    pub fn size(&self) -> usize {
        self.t.size()
    }

    /// `isEmpty()`.
    pub fn isEmpty(&self) -> bool {
        self.t.size() == 0
    }

    /// `iterator()`: insertion order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &K> + '_ {
        self.t.iter().map(|(k, _)| k)
    }
}

impl<K: JavaHash + JavaEq> LinkedHashSet<K> {
    /// `add(e)`: true if it was not present.
    pub fn add(&mut self, e: K) -> bool {
        self.t.put(e, ()).old.is_none()
    }

    /// `addAll(c)`: true if anything was added.
    pub fn addAll<I: IntoIterator<Item = K>>(&mut self, items: I) -> bool {
        let mut changed = false;
        for k in items {
            changed |= self.add(k);
        }
        changed
    }

    /// `contains(o)`.
    pub fn contains<Q>(&self, o: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.t.containsKey(o)
    }
}
