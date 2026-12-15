// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.TreeMap`. Order is fully specified by the Javadoc: ascending by the comparator; keys
//! comparing equal are the same key (`put` keeps the first key and replaces the value).
//!
//! The comparator is a type implementing [`Comparator`] (Java comparators are almost always
//! stateless); the natural orderings GATK keys use are provided ([`NaturalInt`], [`NaturalLong`],
//! [`NaturalDouble`], [`NaturalString`]). Backed by `std::collections::BTreeMap`, O(log n).

#![allow(non_snake_case)]

use std::borrow::Borrow;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::marker::PhantomData;
use std::ops::Bound;

/// `java.util.Comparator<K>.compare`.
pub trait Comparator<K: ?Sized> {
    fn compare(a: &K, b: &K) -> Ordering;
}

/// A key ordered by `C`.
pub struct Keyed<K, C> {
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
pub trait KeyRef<K, C> {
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
    pub fn get(&self, key: &K) -> Option<&V> {
        let p = Self::probe(key);
        self.map.get(&p as &dyn KeyRef<K, C>)
    }
    pub fn getMut(&mut self, key: &K) -> Option<&mut V> {
        let p = Self::probe(key);
        self.map.get_mut(&p as &dyn KeyRef<K, C>)
    }
    pub fn containsKey(&self, key: &K) -> bool {
        self.get(key).is_some()
    }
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
    /// `merge(key, value, f)`; `f` returning `None` removes the key.
    pub fn merge(
        &mut self,
        key: K,
        value: V,
        f: impl FnOnce(&V, V) -> Option<V>,
    ) -> Option<&mut V> {
        use std::collections::btree_map::Entry;
        match self.map.entry(Keyed::new(key)) {
            Entry::Occupied(mut o) => match f(o.get(), value) {
                Some(v) => {
                    *o.get_mut() = v;
                    Some(o.into_mut())
                }
                None => {
                    o.remove();
                    None
                }
            },
            Entry::Vacant(v) => Some(v.insert(value)),
        }
    }
    pub fn size(&self) -> usize {
        self.map.len()
    }
    pub fn isEmpty(&self) -> bool {
        self.map.is_empty()
    }
    pub fn clear(&mut self) {
        self.map.clear()
    }
    pub fn firstKey(&self) -> Option<&K> {
        self.map.first_key_value().map(|(k, _)| &k.key)
    }
    pub fn lastKey(&self) -> Option<&K> {
        self.map.last_key_value().map(|(k, _)| &k.key)
    }
    pub fn pollFirstEntry(&mut self) -> Option<(K, V)> {
        self.map.pop_first().map(|(k, v)| (k.key, v))
    }
    pub fn pollLastEntry(&mut self) -> Option<(K, V)> {
        self.map.pop_last().map(|(k, v)| (k.key, v))
    }
    fn bounded(&self, lo: Bound<&K>, hi: Bound<&K>, last: bool) -> Option<&K> {
        let lp = match lo {
            Bound::Included(k) | Bound::Excluded(k) => Some(Probe(k)),
            Bound::Unbounded => None,
        };
        let hp = match hi {
            Bound::Included(k) | Bound::Excluded(k) => Some(Probe(k)),
            Bound::Unbounded => None,
        };
        let lb: Bound<&dyn KeyRef<K, C>> = match (lo, lp.as_ref()) {
            (Bound::Included(_), Some(p)) => Bound::Included(p as &dyn KeyRef<K, C>),
            (Bound::Excluded(_), Some(p)) => Bound::Excluded(p as &dyn KeyRef<K, C>),
            _ => Bound::Unbounded,
        };
        let hb: Bound<&dyn KeyRef<K, C>> = match (hi, hp.as_ref()) {
            (Bound::Included(_), Some(p)) => Bound::Included(p as &dyn KeyRef<K, C>),
            (Bound::Excluded(_), Some(p)) => Bound::Excluded(p as &dyn KeyRef<K, C>),
            _ => Bound::Unbounded,
        };
        let mut r = self.map.range::<dyn KeyRef<K, C>, _>((lb, hb));
        let e = if last { r.next_back() } else { r.next() };
        e.map(|(k, _)| &k.key)
    }
    /// `floorKey(key)`: greatest key `<= key`.
    pub fn floorKey(&self, key: &K) -> Option<&K> {
        self.bounded(Bound::Unbounded, Bound::Included(key), true)
    }
    /// `lowerKey(key)`: greatest key `< key`.
    pub fn lowerKey(&self, key: &K) -> Option<&K> {
        self.bounded(Bound::Unbounded, Bound::Excluded(key), true)
    }
    /// `ceilingKey(key)`: least key `>= key`.
    pub fn ceilingKey(&self, key: &K) -> Option<&K> {
        self.bounded(Bound::Included(key), Bound::Unbounded, false)
    }
    /// `higherKey(key)`: least key `> key`.
    pub fn higherKey(&self, key: &K) -> Option<&K> {
        self.bounded(Bound::Excluded(key), Bound::Unbounded, false)
    }
    /// Ascending iteration.
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = (&K, &V)> + ExactSizeIterator + '_ {
        self.map.iter().map(|(k, v)| (&k.key, v))
    }
    pub fn keySet(&self) -> impl Iterator<Item = &K> + '_ {
        self.map.keys().map(|k| &k.key)
    }
    pub fn values(&self) -> impl Iterator<Item = &V> + '_ {
        self.map.values()
    }
    /// `entrySet().removeIf(pred)`.
    pub fn removeIf(&mut self, mut pred: impl FnMut(&K, &V) -> bool) -> usize {
        let before = self.map.len();
        self.map.retain(|k, v| !pred(&k.key, v));
        before - self.map.len()
    }
}

/// `Integer.compare` (natural order of `Integer`).
pub struct NaturalInt;
impl Comparator<i32> for NaturalInt {
    fn compare(a: &i32, b: &i32) -> Ordering {
        a.cmp(b)
    }
}
/// `Long.compare`.
pub struct NaturalLong;
impl Comparator<i64> for NaturalLong {
    fn compare(a: &i64, b: &i64) -> Ordering {
        a.cmp(b)
    }
}
/// `Double.compare`.
pub struct NaturalDouble;
impl Comparator<f64> for NaturalDouble {
    fn compare(a: &f64, b: &f64) -> Ordering {
        compareDouble(a, b)
    }
}
/// `String.compareTo` (UTF-16 code unit order).
pub struct NaturalString;
impl Comparator<String> for NaturalString {
    fn compare(a: &String, b: &String) -> Ordering {
        compareString(a, b)
    }
}
impl Comparator<str> for NaturalString {
    fn compare(a: &str, b: &str) -> Ordering {
        compareString(a, b)
    }
}
impl<'s> Comparator<&'s str> for NaturalString {
    fn compare(a: &&'s str, b: &&'s str) -> Ordering {
        compareString(a, b)
    }
}

/// `Integer.compare`.
pub fn compareInt(a: &i32, b: &i32) -> Ordering {
    a.cmp(b)
}
/// `Long.compare`.
pub fn compareLong(a: &i64, b: &i64) -> Ordering {
    a.cmp(b)
}
/// `Double.compare`: `-0.0 < 0.0`, NaN equal to itself and above everything.
pub fn compareDouble(a: &f64, b: &f64) -> Ordering {
    if a < b {
        return Ordering::Less;
    }
    if a > b {
        return Ordering::Greater;
    }
    let x = crate::java::lang::object::double_to_long_bits(*a);
    let y = crate::java::lang::object::double_to_long_bits(*b);
    x.cmp(&y)
}
/// `String.compareTo` (UTF-16 code unit order, then length).
pub fn compareString(a: &str, b: &str) -> Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}
