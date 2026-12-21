// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.TreeMap`. Order is fully specified by the Javadoc: ascending by the comparator; keys
//! comparing equal are the same key (`put` keeps the first key and replaces the value).
//!
//! The comparator is a type implementing [`Comparator`] (Java comparators are almost always
//! stateless): `TreeMap(Comparator)` is `TreeMap::<K, V, C>::new()` with the port's comparator type
//! `C`, and `TreeMap()` over `String` or `Double` keys is `C = NaturalString` or `NaturalDouble`. Backed by
//! `std::collections::BTreeMap`, O(log n); `BTreeMap::insert` keeps the stored key on a tie, as
//! `TreeMap.put` does.
//!
//! Surface (B4J fix round, M3/M4): `TreeMap()`, `TreeMap(Comparator)`, `put`, `entrySet`, and the
//! `Map` operations `get`, `containsKey`, `computeIfAbsent`, `remove`, `clear`, `size`, `isEmpty`,
//! `keySet`, `values`, and `lastKey` of `SortedMap` (L113). Other navigation (`firstKey`, `floorKey`,
//! `pollFirstEntry`, ...), `merge` and `removeIf` are not offered (no mapping row).

#![allow(non_snake_case)]

use std::borrow::Borrow;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::marker::PhantomData;

use crate::java::lang::j_str::JStr;
use crate::java::lang::throwable::{JResult, JavaException, NO_SUCH_ELEMENT_EXCEPTION};

/// `java.util.Comparator<K>.compare`.
pub trait Comparator<K: ?Sized> {
    fn compare(a: &K, b: &K) -> Ordering;
}

/// A key ordered by `C`.
struct Keyed<K, C> {
    key: K,
    _c: PhantomData<fn() -> C>,
}

impl<K, C> Keyed<K, C> {
    fn new(key: K) -> Self {
        Keyed {
            key,
            _c: PhantomData,
        }
    }
}

/// A key or a borrowed probe, compared by `C` (lets lookups borrow instead of cloning).
trait KeyRef<K, C> {
    fn key(&self) -> &K;
}
impl<K, C> KeyRef<K, C> for Keyed<K, C> {
    fn key(&self) -> &K {
        &self.key
    }
}
struct Probe<'a, K>(&'a K);
impl<K, C> KeyRef<K, C> for Probe<'_, K> {
    fn key(&self) -> &K {
        self.0
    }
}

impl<'a, K: 'a, C: 'a> Borrow<dyn KeyRef<K, C> + 'a> for Keyed<K, C> {
    fn borrow(&self) -> &(dyn KeyRef<K, C> + 'a) {
        self
    }
}

impl<K, C: Comparator<K>> PartialEq for dyn KeyRef<K, C> + '_ {
    fn eq(&self, o: &Self) -> bool {
        C::compare(self.key(), o.key()) == Ordering::Equal
    }
}
impl<K, C: Comparator<K>> Eq for dyn KeyRef<K, C> + '_ {}
impl<K, C: Comparator<K>> PartialOrd for dyn KeyRef<K, C> + '_ {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl<K, C: Comparator<K>> Ord for dyn KeyRef<K, C> + '_ {
    fn cmp(&self, o: &Self) -> Ordering {
        C::compare(self.key(), o.key())
    }
}
impl<K, C: Comparator<K>> PartialEq for Keyed<K, C> {
    fn eq(&self, o: &Self) -> bool {
        C::compare(&self.key, &o.key) == Ordering::Equal
    }
}
impl<K, C: Comparator<K>> Eq for Keyed<K, C> {}
impl<K, C: Comparator<K>> PartialOrd for Keyed<K, C> {
    fn partial_cmp(&self, o: &Self) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl<K, C: Comparator<K>> Ord for Keyed<K, C> {
    fn cmp(&self, o: &Self) -> Ordering {
        C::compare(&self.key, &o.key)
    }
}

pub struct TreeMap<K, V, C: Comparator<K>> {
    map: BTreeMap<Keyed<K, C>, V>,
}

impl<K, V, C: Comparator<K>> Default for TreeMap<K, V, C> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K, V, C: Comparator<K>> TreeMap<K, V, C> {
    /// `TreeMap(Comparator c)` (or `TreeMap()` with a natural-order comparator type).
    pub fn new() -> Self {
        TreeMap {
            map: BTreeMap::new(),
        }
    }

    fn probe(key: &K) -> Probe<'_, K> {
        Probe(key)
    }

    /// `put(key, value)`: returns the previous value; an existing equal key is kept.
    pub fn put(&mut self, key: K, value: V) -> Option<V> {
        self.map.insert(Keyed::new(key), value)
    }
    /// `get(key)`.
    pub fn get(&self, key: &K) -> Option<&V> {
        let p = Self::probe(key);
        self.map.get(&p as &dyn KeyRef<K, C>)
    }
    /// `get(key)` for a caller that then changes the value object in place.
    pub fn getMut(&mut self, key: &K) -> Option<&mut V> {
        let p = Self::probe(key);
        self.map.get_mut(&p as &dyn KeyRef<K, C>)
    }
    /// `containsKey(key)`.
    pub fn containsKey(&self, key: &K) -> bool {
        self.get(key).is_some()
    }
    /// `remove(key)`: the removed value.
    pub fn remove(&mut self, key: &K) -> Option<V> {
        let p = Self::probe(key);
        self.map.remove(&p as &dyn KeyRef<K, C>)
    }
    /// `computeIfAbsent(key, f)`; `f` returning `None` inserts nothing.
    pub fn computeIfAbsent(&mut self, key: K, f: impl FnOnce(&K) -> Option<V>) -> Option<&mut V> {
        use std::collections::btree_map::Entry;
        match self.map.entry(Keyed::new(key)) {
            Entry::Occupied(o) => Some(o.into_mut()),
            Entry::Vacant(v) => {
                let val = f(&v.key().key)?;
                Some(v.insert(val))
            }
        }
    }
    /// `size()`.
    pub fn size(&self) -> usize {
        self.map.len()
    }
    /// `lastKey()`; an empty map throws `NoSuchElementException` without a message.
    pub fn lastKey(&self) -> JResult<&K> {
        match self.map.last_key_value() {
            Some((k, _)) => Ok(&k.key),
            None => Err(JavaException {
                class: NO_SUCH_ELEMENT_EXCEPTION,
                message: None,
            }),
        }
    }
    /// `isEmpty()`.
    pub fn isEmpty(&self) -> bool {
        self.map.is_empty()
    }
    /// `clear()`.
    pub fn clear(&mut self) {
        self.map.clear()
    }
    /// `entrySet()` iteration (also `forEach`): ascending by the comparator.
    pub fn entrySet(&self) -> impl ExactSizeIterator<Item = (&K, &V)> + '_ {
        self.map.iter().map(|(k, v)| (&k.key, v))
    }
    /// `keySet()` iteration.
    pub fn keySet(&self) -> impl Iterator<Item = &K> + '_ {
        self.map.keys().map(|k| &k.key)
    }
    /// `values()` iteration.
    pub fn values(&self) -> impl Iterator<Item = &V> + '_ {
        self.map.values()
    }
}

/// `String.compareTo` (UTF-16 code unit order).
pub struct NaturalString;
impl Comparator<String> for NaturalString {
    fn compare(a: &String, b: &String) -> Ordering {
        compareString(a, b)
    }
}
impl Comparator<JStr> for NaturalString {
    fn compare(a: &JStr, b: &JStr) -> Ordering {
        a.as_units().cmp(b.as_units())
    }
}

/// `Double.compareTo`: `-0.0 < 0.0`, and every NaN is the same, above everything else.
pub struct NaturalDouble;
impl Comparator<f64> for NaturalDouble {
    fn compare(a: &f64, b: &f64) -> Ordering {
        let canonical = |d: f64| if d.is_nan() { f64::NAN } else { d };
        canonical(*a).total_cmp(&canonical(*b))
    }
}

/// `String.compareTo` (UTF-16 code unit order, then length).
fn compareString(a: &str, b: &str) -> Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}
