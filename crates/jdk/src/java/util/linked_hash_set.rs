// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.LinkedHashSet`: insertion order (re-adding an element does not move it).

#![allow(non_snake_case)]

use std::borrow::Borrow;

use super::hash_map::{HashMap, IllegalArgumentException, LinkOrder};
use crate::java::lang::object::{JavaEq, JavaHash};

pub struct LinkedHashSet<K> {
    map: HashMap<K, ()>,
}

impl<K> Default for LinkedHashSet<K> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K> LinkedHashSet<K> {
    fn wrap(mut map: HashMap<K, ()>) -> Self {
        map.order = LinkOrder::Insertion;
        LinkedHashSet { map }
    }
    /// `LinkedHashSet()`.
    pub fn new() -> Self {
        Self::wrap(HashMap::new())
    }
    /// `LinkedHashSet(int initialCapacity)`.
    pub fn withCapacity(c: i32) -> Result<Self, IllegalArgumentException> {
        Ok(Self::wrap(HashMap::withCapacity(c)?))
    }
    /// `LinkedHashSet(int initialCapacity, float loadFactor)`.
    pub fn withCapacityAndLoadFactor(c: i32, lf: f32) -> Result<Self, IllegalArgumentException> {
        Ok(Self::wrap(HashMap::withCapacityAndLoadFactor(c, lf)?))
    }
    pub fn size(&self) -> usize {
        self.map.size()
    }
    pub fn isEmpty(&self) -> bool {
        self.map.isEmpty()
    }
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &K> + '_ {
        self.map.iter().map(|(k, _)| k)
    }
}

impl<K: JavaHash + JavaEq> LinkedHashSet<K> {
    /// `LinkedHashSet(Collection c)` with `c` in `items`' order.
    pub fn fromCollection<I: IntoIterator<Item = K>>(items: I) -> Self {
        let mut s = Self::new();
        s.addAll(items);
        s
    }
    pub fn add(&mut self, e: K) -> bool {
        self.map.put(e, ()).is_none()
    }
    pub fn addAll<I: IntoIterator<Item = K>>(&mut self, items: I) -> bool {
        let mut changed = false;
        for k in items {
            changed |= self.add(k);
        }
        changed
    }
    pub fn contains<Q>(&self, o: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.map.containsKey(o)
    }
    pub fn remove<Q>(&mut self, o: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.map.remove(o).is_some()
    }
    pub fn removeIf(&mut self, mut pred: impl FnMut(&K) -> bool) -> usize {
        self.map.removeIf(|k, _| pred(k))
    }
    pub fn clear(&mut self) {
        self.map.clear()
    }
    pub fn javaClone(&self) -> Self
    where
        K: Clone,
    {
        LinkedHashSet {
            map: self.map.javaClone(),
        }
    }
}
