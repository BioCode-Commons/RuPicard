// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.LinkedHashMap` (insertion or access order) and its use as a bounded cache through
//! `removeEldestEntry`. Order is specified by the Javadoc and confirmed by black-box observation:
//! - Insertion order: a new key goes to the end; re-inserting an existing key does not move it.
//! - Access order (`accessOrder = true`): `get`, `getOrDefault`, `put`, `putIfAbsent`,
//!   `computeIfAbsent`, `computeIfPresent`, `compute`, `merge` (when the entry exists afterwards),
//!   `replace` (when the value is replaced, even by an equal value) and `putAll` (per entry) move the
//!   entry to the end. `containsKey`, a failed conditional `replace`, `Entry.setValue` and iteration
//!   do not.
//! - `removeEldestEntry(eldest)` is consulted after each insertion of a new key (not during the
//!   copy constructor or `clone`), with the size after the insertion.
//!
//! Tree bins do not affect linked order, so linked maps never need the JVM fallback.

#![allow(non_snake_case)]

use std::borrow::Borrow;

use super::hash_map::{HashMap, IllegalArgumentException, Iter, LinkOrder, RemoveEldest};
use crate::java::lang::object::{JavaEq, JavaHash};

pub struct LinkedHashMap<K, V> {
    map: HashMap<K, V>,
}

impl<K, V> Default for LinkedHashMap<K, V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K, V> LinkedHashMap<K, V> {
    fn wrap(mut map: HashMap<K, V>, access: bool) -> Self {
        map.order = if access {
            LinkOrder::Access
        } else {
            LinkOrder::Insertion
        };
        LinkedHashMap { map }
    }

    /// `LinkedHashMap()`.
    pub fn new() -> Self {
        Self::wrap(HashMap::new(), false)
    }

    /// `LinkedHashMap(int initialCapacity)`.
    pub fn withCapacity(c: i32) -> Result<Self, IllegalArgumentException> {
        Ok(Self::wrap(HashMap::withCapacity(c)?, false))
    }

    /// `LinkedHashMap(int initialCapacity, float loadFactor)`.
    pub fn withCapacityAndLoadFactor(c: i32, lf: f32) -> Result<Self, IllegalArgumentException> {
        Ok(Self::wrap(
            HashMap::withCapacityAndLoadFactor(c, lf)?,
            false,
        ))
    }

    /// `LinkedHashMap(int initialCapacity, float loadFactor, boolean accessOrder)`.
    pub fn withAccessOrder(
        c: i32,
        lf: f32,
        accessOrder: bool,
    ) -> Result<Self, IllegalArgumentException> {
        Ok(Self::wrap(
            HashMap::withCapacityAndLoadFactor(c, lf)?,
            accessOrder,
        ))
    }

    /// Install `removeEldestEntry(eldest)`: called as `f(eldestKey, eldestValue, size())`.
    /// GATK's `LRUCache` is `f = |_, _, size| size > maxCapacity`. Not carried over by `javaClone`.
    pub fn setRemoveEldestEntry(&mut self, f: RemoveEldest<K, V>) {
        self.map.removeEldest = Some(f);
    }

    pub fn isAccessOrder(&self) -> bool {
        self.map.order == LinkOrder::Access
    }
    pub fn size(&self) -> usize {
        self.map.size()
    }
    pub fn isEmpty(&self) -> bool {
        self.map.isEmpty()
    }
    pub fn iter(&self) -> Iter<'_, K, V> {
        self.map.iter()
    }
    pub fn keySet(&self) -> impl Iterator<Item = &K> + '_ {
        self.map.keySet()
    }
    pub fn values(&self) -> impl Iterator<Item = &V> + '_ {
        self.map.values()
    }
    pub fn entrySet(&self) -> Iter<'_, K, V> {
        self.map.iter()
    }
    /// The underlying table (capacity diagnostics).
    pub fn backingMap(&self) -> &HashMap<K, V> {
        &self.map
    }
}

impl<K: JavaHash + JavaEq, V> LinkedHashMap<K, V> {
    /// `LinkedHashMap(Map m)` from a source iterated in `entries`' order.
    pub fn fromOrdered<I>(entries: I) -> Self
    where
        I: IntoIterator<Item = (K, V)>,
        I::IntoIter: ExactSizeIterator,
    {
        Self::wrap(HashMap::fromOrdered(entries), false)
    }

    /// `new LinkedHashMap<>(m)` (insertion order, the source's order).
    pub fn fromMap(src: &LinkedHashMap<K, V>) -> Self
    where
        K: Clone,
        V: Clone,
    {
        Self::fromOrdered(
            src.iter()
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect::<Vec<_>>(),
        )
    }

    /// `clone()`: same order and access mode.
    pub fn javaClone(&self) -> Self
    where
        K: Clone,
        V: Clone,
    {
        LinkedHashMap {
            map: self.map.javaClone(),
        }
    }

    /// `get(key)`, with the access-order effect.
    pub fn get<Q>(&mut self, key: &Q) -> Option<&mut V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.map.getAccess(key)
    }

    /// Lookup without any access-order effect (like `containsKey` followed by reading the entry
    /// through iteration).
    pub fn peek<Q>(&self, key: &Q) -> Option<&V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.map.get(key)
    }

    pub fn containsKey<Q>(&self, key: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.map.containsKey(key)
    }

    pub fn put(&mut self, key: K, value: V) -> Option<V> {
        self.map.put(key, value)
    }
    pub fn putIfAbsent(&mut self, key: K, value: V) -> bool {
        self.map.putIfAbsent(key, value)
    }
    pub fn computeIfAbsent(&mut self, key: K, f: impl FnOnce(&K) -> Option<V>) -> Option<&mut V> {
        self.map.computeIfAbsent(key, f)
    }
    pub fn computeIfPresent<Q>(
        &mut self,
        key: &Q,
        f: impl FnOnce(&K, &V) -> Option<V>,
    ) -> Option<&mut V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.map.computeIfPresent(key, f)
    }
    pub fn compute(
        &mut self,
        key: K,
        f: impl FnOnce(&K, Option<&V>) -> Option<V>,
    ) -> Option<&mut V> {
        self.map.compute(key, f)
    }
    pub fn merge(
        &mut self,
        key: K,
        value: V,
        f: impl FnOnce(&V, V) -> Option<V>,
    ) -> Option<&mut V> {
        self.map.merge(key, value, f)
    }
    pub fn replace<Q>(&mut self, key: &Q, value: V) -> Option<V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.map.replace(key, value)
    }
    pub fn remove<Q>(&mut self, key: &Q) -> Option<V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.map.remove(key)
    }
    pub fn removeIf(&mut self, pred: impl FnMut(&K, &V) -> bool) -> usize {
        self.map.removeIf(pred)
    }
    pub fn clear(&mut self) {
        self.map.clear()
    }
    /// `putAll(m)` from a source iterated in `entries`' order.
    pub fn putAllOrdered<I>(&mut self, entries: I)
    where
        I: IntoIterator<Item = (K, V)>,
        I::IntoIter: ExactSizeIterator,
    {
        self.map.putAllOrdered(entries)
    }
}
