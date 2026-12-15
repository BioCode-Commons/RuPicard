// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.HashSet`: a `HashMap` with dummy values, so its order is the map's (see
//! [`super::HashMap`] for the model). Inferred from black-box observation of the reference JVM:
//! - `add` is `HashMap.put` (append to the bucket list, tree-bin rule at 8 existing keys).
//! - `addAll(c)` adds one element at a time in `c`'s order; it does not presize.
//! - `HashSet(Collection c)` is `HashSet(Math.max((int)(c.size() / .75f) + 1, 16))` followed by
//!   `addAll(c)`; `c.size()` counts duplicates.
//! - `clone()` clones the backing map (presized from the size, same load factor).

#![allow(non_snake_case)]

use std::borrow::Borrow;

use super::hash_map::{HashMap, IllegalArgumentException, KeyEncoder, OpLog};
use crate::java::lang::object::{JavaEq, JavaHash};

pub struct HashSet<K> {
    pub(crate) map: HashMap<K, ()>,
}

impl<K> Default for HashSet<K> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K> HashSet<K> {
    /// `HashSet()`.
    pub fn new() -> Self {
        HashSet {
            map: HashMap::new(),
        }
    }

    /// `HashSet(int initialCapacity)`.
    pub fn withCapacity(initialCapacity: i32) -> Result<Self, IllegalArgumentException> {
        Ok(HashSet {
            map: HashMap::withCapacity(initialCapacity)?,
        })
    }

    /// `HashSet(int initialCapacity, float loadFactor)`.
    pub fn withCapacityAndLoadFactor(
        initialCapacity: i32,
        loadFactor: f32,
    ) -> Result<Self, IllegalArgumentException> {
        Ok(HashSet {
            map: HashMap::withCapacityAndLoadFactor(initialCapacity, loadFactor)?,
        })
    }

    /// Initial capacity `HashSet(Collection c)` uses for a collection of `size` elements.
    pub fn collectionCapacity(size: usize) -> i32 {
        let c = (size as f32 / 0.75f32) as i32;
        c.wrapping_add(1).max(16)
    }

    pub fn enableOpLog(&mut self, encoder: KeyEncoder<K>) {
        self.map.enableOpLog(encoder)
    }
    pub fn opLog(&self) -> Option<&OpLog<K>> {
        self.map.opLog()
    }
    pub fn needsJvmFallback(&self) -> bool {
        self.map.needsJvmFallback()
    }
    pub fn treeifyEvents(&self) -> u64 {
        self.map.treeifyEvents()
    }
    pub fn size(&self) -> usize {
        self.map.size()
    }
    pub fn isEmpty(&self) -> bool {
        self.map.isEmpty()
    }
    pub fn capacity(&self) -> usize {
        self.map.capacity()
    }
    /// The backing map (for its diagnostics).
    pub fn backingMap(&self) -> &HashMap<K, ()> {
        &self.map
    }

    /// Iterate in the JVM's order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &K> + '_ {
        self.map.iter().map(|(k, _)| k)
    }
}

impl<K: JavaHash + JavaEq> HashSet<K> {
    /// `HashSet(Collection c)` with `c` iterated in `items`' order.
    pub fn fromCollection<I>(items: I) -> Self
    where
        I: IntoIterator<Item = K>,
        I::IntoIter: ExactSizeIterator,
    {
        Self::fromCollectionLogged(items, None)
    }

    /// As [`Self::fromCollection`], recording an op log from the start.
    pub fn fromCollectionLogged<I>(items: I, encoder: Option<KeyEncoder<K>>) -> Self
    where
        I: IntoIterator<Item = K>,
        I::IntoIter: ExactSizeIterator,
    {
        let it = items.into_iter();
        let cap = Self::collectionCapacity(it.len());
        let mut s = match HashSet::withCapacity(cap) {
            Ok(s) => s,
            Err(_) => unreachable!("capacity is at least 16"),
        };
        if let Some(e) = encoder {
            s.enableOpLog(e);
        }
        for k in it {
            s.add(k);
        }
        s
    }

    /// `add(e)`: true if it was not present.
    pub fn add(&mut self, e: K) -> bool {
        self.map.put(e, ()).is_none()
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
        self.map.containsKey(o)
    }

    /// `remove(o)`: true if it was present.
    pub fn remove<Q>(&mut self, o: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.map.remove(o).is_some()
    }

    /// `removeIf(pred)`.
    pub fn removeIf(&mut self, mut pred: impl FnMut(&K) -> bool) -> usize {
        self.map.removeIf(|k, _| pred(k))
    }

    /// `retainAll`-style filter: keep elements for which `keep` is true.
    pub fn retain(&mut self, mut keep: impl FnMut(&K) -> bool) -> usize {
        self.map.removeIf(|k, _| !keep(k))
    }

    /// `clear()`.
    pub fn clear(&mut self) {
        self.map.clear()
    }

    /// `clone()`.
    pub fn javaClone(&self) -> Self
    where
        K: Clone,
    {
        HashSet {
            map: self.map.javaClone(),
        }
    }

    /// `new HashSet<>(set)` from another set of this model. Its order (or, if `set` needs the JVM
    /// fallback, the flag and `set`'s log) carries over. A fresh `HashSet(Collection)` presized
    /// for `c.size()` makes `putAll`'s presizing a no-op, so this is `addAll` in `set`'s order.
    pub fn fromSet(src: &HashSet<K>) -> Self
    where
        K: Clone,
    {
        let cap = Self::collectionCapacity(src.size());
        let mut map = match HashMap::withCapacity(cap) {
            Ok(m) => m,
            Err(_) => unreachable!("capacity is at least 16"),
        };
        if let Some(l) = src.map.opLog() {
            map.enableOpLog(l.encoder());
        }
        map.putAll(&src.map);
        HashSet { map }
    }
}

impl<'a, K> IntoIterator for &'a HashSet<K> {
    type Item = &'a K;
    type IntoIter = std::iter::Map<super::hash_map::Iter<'a, K, ()>, fn((&'a K, &'a ())) -> &'a K>;
    fn into_iter(self) -> Self::IntoIter {
        fn first<'b, K>(e: (&'b K, &'b ())) -> &'b K {
            e.0
        }
        self.map.iter().map(first as fn((&'a K, &'a ())) -> &'a K)
    }
}
