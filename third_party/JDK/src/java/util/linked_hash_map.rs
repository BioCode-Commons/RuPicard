// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.LinkedHashMap` in insertion order, as the Javadoc specifies: a new key goes to the
//! end; re-inserting an existing key does not move it; lookups do not reorder (insertion order is
//! the only order `LinkedHashMap()` gives).
//!
//! Tree bins do not affect linked order, so a linked map never fails on treeification.
//!
//! Surface (B4J fix round, M3/M4): `LinkedHashMap()` and the `Map` operations `get`, `put`,
//! `containsKey`, `computeIfAbsent`, `remove`, `clear`, `size`, `isEmpty`, `entrySet`, `keySet`,
//! `values`. Access order and `removeEldestEntry` are not offered (no mapping row).

#![allow(non_snake_case)]

use std::borrow::Borrow;

use super::hash_map::{Iter, LinkOrder, Table};
use crate::java::lang::object::{JavaEq, JavaHash};

pub struct LinkedHashMap<K, V> {
    t: Table<K, V>,
}

impl<K, V> Default for LinkedHashMap<K, V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K, V> LinkedHashMap<K, V> {
    /// `LinkedHashMap()`.
    pub fn new() -> Self {
        LinkedHashMap {
            t: Table::new(LinkOrder::Insertion),
        }
    }

    /// `size()`.
    pub fn size(&self) -> usize {
        self.t.size()
    }

    /// `isEmpty()`.
    pub fn isEmpty(&self) -> bool {
        self.t.size() == 0
    }

    /// `entrySet()` iteration (also `forEach`), in insertion order.
    pub fn entrySet(&self) -> Iter<'_, K, V> {
        self.t.iter()
    }

    /// `keySet()` iteration.
    pub fn keySet(&self) -> impl ExactSizeIterator<Item = &K> + '_ {
        self.t.iter().map(|(k, _)| k)
    }

    /// `values()` iteration.
    pub fn values(&self) -> impl ExactSizeIterator<Item = &V> + '_ {
        self.t.iter().map(|(_, v)| v)
    }
}

impl<K: JavaHash + JavaEq, V> LinkedHashMap<K, V> {
    /// `get(key)`.
    pub fn get<Q>(&self, key: &Q) -> Option<&V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.t.get(key)
    }

    /// `get(key)` for a caller that then changes the value object in place.
    pub fn getMut<Q>(&mut self, key: &Q) -> Option<&mut V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.t.getMut(key)
    }

    /// `containsKey(key)`.
    pub fn containsKey<Q>(&self, key: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.t.containsKey(key)
    }

    /// `put(key, value)`: the previous value; an existing key keeps its place.
    pub fn put(&mut self, key: K, value: V) -> Option<V> {
        self.t.put(key, value).old
    }

    /// `computeIfAbsent(key, f)`; `f` returning `None` inserts nothing.
    pub fn computeIfAbsent(&mut self, key: K, f: impl FnOnce(&K) -> Option<V>) -> Option<&mut V> {
        let (i, _) = self.t.computeIfAbsent(key, f);
        i.map(|i| self.t.valueAt(i))
    }

    /// `remove(key)`: the removed value.
    pub fn remove<Q>(&mut self, key: &Q) -> Option<V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.t.remove(key)
    }

    /// `clear()`.
    pub fn clear(&mut self) {
        self.t.clear()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Tree bins do not matter for linked order: no failure, insertion order kept.
    #[test]
    fn treeify_does_not_fail_linked() {
        let mut m: LinkedHashMap<i32, i32> = LinkedHashMap::new();
        for k in (0..40).rev() {
            m.put(k * 64, k);
        }
        let keys: Vec<i32> = m.keySet().copied().collect();
        assert_eq!(keys, (0..40).rev().map(|k| k * 64).collect::<Vec<_>>());
        assert_eq!(m.get(&64), Some(&1));
    }
}
