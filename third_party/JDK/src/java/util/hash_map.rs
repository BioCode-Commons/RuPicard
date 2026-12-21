// Imported from BioCode-Commons/RuGATK 5ad05b3 staging/j2; relicensed MIT by the owner for RuPicard.
//! `java.util.HashMap` with the JVM's iteration order (Temurin 17), plus the shared core that
//! `HashSet`, `LinkedHashMap` and `LinkedHashSet` build on.
//!
//! Clean room: iteration order is not specified by the Javadoc. The model below was inferred from
//! black-box observation of the reference JVM (docs/HashMap-model.md and docs/evidence/) and is
//! verified against a real `java.util.HashMap` on random operation sequences.
//!
//! # Model
//! - Table length `n` is a power of two (`1..=2^30`), or the table is not allocated yet.
//! - A key with `hashCode()` `h` lives in bucket `(h ^ (h >>> 16)) & (n - 1)`.
//! - Iteration visits buckets `0..n`, each bucket as a list.
//! - put-style insertion of a new key (`put`, `HashSet.add`, `addAll`) appends to
//!   the end of its bucket list. Then, if the bucket held 8 or more keys before the insertion, the
//!   table doubles when `n < 64`, or the bucket becomes a tree bin when `n >= 64`. Then the size
//!   is incremented and the table doubles if `size > threshold`.
//! - compute-style insertion (`computeIfAbsent`) first doubles the table if
//!   `size > threshold` (or allocates it if absent), whether or not anything is then inserted.
//!   A new key goes to the head of its bucket list; if the bucket held 7 or more keys before, the
//!   table doubles when `n < 64` or the bucket becomes a tree bin. No threshold check follows, so
//!   the size can exceed the threshold until the next insertion.
//! - Doubling splits each bucket `j` into buckets `j` and `j + n`, keeping relative order.
//! - Threshold: on allocation and on doubling from `n < 16`, `threshold = (int)(newN * loadFactor)`
//!   (float arithmetic). On doubling from `n >= 16`, the old threshold is doubled (int shift); if
//!   that gives 0 it is recomputed as above. At `n = 2^30` the table stops growing.
//! - Removal unlinks the node; the table never shrinks; `clear()` keeps the table length.
//! - Constructors: default is 16 / 0.75 on first insertion. `HashMap(c)` allocates `tableSizeFor(c)`
//!   (next power of two `>= c`, at least 1, at most 2^30) on first insertion.
//! - The table is allocated by the first put-style or compute-style call (even one that inserts
//!   nothing), never by lookups, `remove` or `clear`.
//!
//! # Tree bins: a strict failure (L19.2)
//! Order inside a tree bin depends on red-black tree structure that is not modelled. When an
//! insertion would treeify a bin of a `HashMap` or `HashSet` (the bucket rules above with
//! `n >= 64`), that operation returns [`JdkUnsupported::Treeify`] and the map is failed for good:
//! every later operation on it (lookups, insertions, removals, `clear()`, iteration and views)
//! returns the same error, so no order or value computed after the event can reach output. The
//! event is counted ([`JdkUnsupported::occurrences`]) for the command gate, which requires it never
//! to happen on the case corpus; JVM replay of such maps is B4's. Linked maps and sets are not
//! affected (their order is the linked list) and never fail.
//!
//! Cost: buckets are always lists here, so a lookup in a bucket of `b` keys is O(b).
//!
//! # Surface (B4J fix round, M3/M4)
//! Only members that a Phase 1a J1/J2 mapping row maps here are public: `HashMap()`,
//! `HashMap(int)`, and the `Map` operations `get`, `put`, `containsKey`, `computeIfAbsent`,
//! `remove`, `clear`, `size`, `isEmpty`, `entrySet`, `keySet`, `values` (and `forEach` through
//! `entrySet`). `capacity()` and `isFailed()` are model diagnostics for the tests.

#![allow(non_snake_case)]

use std::borrow::Borrow;

use crate::java::lang::object::{JavaEq, JavaHash};
use crate::java::lang::throwable::JdkUnsupported;

const NIL: u32 = u32::MAX;
const DEFAULT_INITIAL_CAPACITY: i32 = 16;
/// Every constructor that a mapping row admits uses the default load factor.
const LOAD_FACTOR: f32 = 0.75;
const MAXIMUM_CAPACITY: i32 = 1 << 30;
/// Existing nodes in a bucket at which a put-style insertion asks for a tree bin.
const TREEIFY_EXISTING_PUT: usize = 8;
/// Existing nodes in a bucket at which a compute-style insertion asks for a tree bin.
const TREEIFY_EXISTING_COMPUTE: usize = 7;
/// Below this table length a tree-bin request doubles the table instead.
const MIN_TREEIFY_CAPACITY: usize = 64;

/// `IllegalArgumentException` from `HashMap(int)` (and the `HashSet`, `LinkedHashSet`
/// constructors that call it) with a negative capacity.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct IllegalArgumentException {
    pub initialCapacity: i32,
}

impl IllegalArgumentException {
    pub fn class_name(&self) -> &'static str {
        "java.lang.IllegalArgumentException"
    }
    /// `getMessage()`: "Illegal initial capacity: " + capacity.
    pub fn message(&self) -> String {
        format!("Illegal initial capacity: {}", self.initialCapacity)
    }
}

/// `HashMap.tableSizeFor`: the smallest power of two `>= cap`, at least 1, at most 2^30.
fn tableSizeFor(cap: i32) -> i32 {
    if cap <= 1 {
        1
    } else if cap >= MAXIMUM_CAPACITY {
        MAXIMUM_CAPACITY
    } else {
        (cap as u32).next_power_of_two() as i32
    }
}

/// `(int) f` for a non-negative float, as Java casts (truncate, saturate, NaN to 0).
fn f2i(f: f32) -> i32 {
    f as i32
}

#[inline]
fn spread(h: i32) -> u32 {
    let h = h as u32;
    h ^ (h >> 16)
}

/// Which order iteration follows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LinkOrder {
    /// `HashMap` and `HashSet`: bucket order.
    Hash,
    /// `LinkedHashMap` / `LinkedHashSet` (insertion order).
    Insertion,
}

struct Node<K, V> {
    hash: i32,
    key: K,
    value: V,
    next: u32,
    before: u32,
    after: u32,
}

/// What a lookup found.
struct Found {
    bucket: usize,
    prev: u32,
    node: u32,
    /// Nodes in the bucket before any insertion (full count when not found).
    count: usize,
}

/// The hash-table core shared by [`HashMap`], [`super::hash_set::HashSet`],
/// [`super::linked_hash_map::LinkedHashMap`] and [`super::linked_hash_set::LinkedHashSet`].
/// Its insertions report whether they asked for a tree bin on a table of 64 or more buckets
/// (`treeified`); the wrappers decide what that means.
pub(crate) struct Table<K, V> {
    table: Vec<u32>,
    nodes: Vec<Option<Node<K, V>>>,
    free: Vec<u32>,
    size: usize,
    threshold: i32,
    head: u32,
    tail: u32,
    order: LinkOrder,
}

impl<K, V> Table<K, V> {
    pub(crate) fn new(order: LinkOrder) -> Self {
        Table {
            table: Vec::new(),
            nodes: Vec::new(),
            free: Vec::new(),
            size: 0,
            threshold: 0,
            head: NIL,
            tail: NIL,
            order,
        }
    }

    /// `HashMap(int initialCapacity)` (load factor 0.75).
    pub(crate) fn withCapacity(
        initialCapacity: i32,
        order: LinkOrder,
    ) -> Result<Self, IllegalArgumentException> {
        if initialCapacity < 0 {
            return Err(IllegalArgumentException { initialCapacity });
        }
        let mut t = Self::new(order);
        t.threshold = tableSizeFor(initialCapacity.min(MAXIMUM_CAPACITY));
        Ok(t)
    }

    pub(crate) fn size(&self) -> usize {
        self.size
    }

    /// The bucket-array length as the serialized form reports it (pending length when the table is
    /// not allocated: the requested capacity, or 16).
    pub(crate) fn capacity(&self) -> usize {
        if !self.table.is_empty() {
            self.table.len()
        } else if self.threshold > 0 {
            self.threshold as usize
        } else {
            DEFAULT_INITIAL_CAPACITY as usize
        }
    }

    fn node(&self, i: u32) -> &Node<K, V> {
        match &self.nodes[i as usize] {
            Some(n) => n,
            None => unreachable!("dangling HashMap node index"),
        }
    }

    fn node_mut(&mut self, i: u32) -> &mut Node<K, V> {
        match &mut self.nodes[i as usize] {
            Some(n) => n,
            None => unreachable!("dangling HashMap node index"),
        }
    }

    fn resize(&mut self) {
        let oldCap = self.table.len();
        let oldThr = self.threshold;
        let newCap: usize;
        let mut newThr: i32 = 0;
        if oldCap > 0 {
            if oldCap >= MAXIMUM_CAPACITY as usize {
                self.threshold = i32::MAX;
                return;
            }
            newCap = oldCap << 1;
            if newCap < MAXIMUM_CAPACITY as usize && oldCap >= DEFAULT_INITIAL_CAPACITY as usize {
                newThr = oldThr.wrapping_shl(1);
            }
        } else if oldThr > 0 {
            newCap = oldThr as usize;
        } else {
            newCap = DEFAULT_INITIAL_CAPACITY as usize;
            newThr = f2i(LOAD_FACTOR * DEFAULT_INITIAL_CAPACITY as f32);
        }
        if newThr == 0 {
            let ft = newCap as f32 * LOAD_FACTOR;
            newThr = if newCap < MAXIMUM_CAPACITY as usize && ft < MAXIMUM_CAPACITY as f32 {
                f2i(ft)
            } else {
                i32::MAX
            };
        }
        self.threshold = newThr;
        let mut newTab = vec![NIL; newCap];
        if oldCap > 0 {
            let mut tails = vec![NIL; newCap];
            let mask = newCap - 1;
            let old = std::mem::take(&mut self.table);
            for &headIdx in &old {
                let mut e = headIdx;
                while e != NIL {
                    let (h, next) = {
                        let n = self.node(e);
                        (n.hash, n.next)
                    };
                    let b = spread(h) as usize & mask;
                    self.node_mut(e).next = NIL;
                    if tails[b] == NIL {
                        newTab[b] = e;
                    } else {
                        let t = tails[b];
                        self.node_mut(t).next = e;
                    }
                    tails[b] = e;
                    e = next;
                }
            }
        }
        self.table = newTab;
    }

    /// A bucket got a tree-bin request (`treeifyBin`): double a small table, else report a tree
    /// bin (true).
    fn treeifyBin(&mut self) -> bool {
        if self.table.len() < MIN_TREEIFY_CAPACITY {
            self.resize();
            false
        } else {
            true
        }
    }

    fn alloc(&mut self, node: Node<K, V>) -> u32 {
        if let Some(i) = self.free.pop() {
            self.nodes[i as usize] = Some(node);
            i
        } else {
            self.nodes.push(Some(node));
            (self.nodes.len() - 1) as u32
        }
    }

    fn link_last(&mut self, i: u32) {
        let t = self.tail;
        {
            let n = self.node_mut(i);
            n.before = t;
            n.after = NIL;
        }
        if t == NIL {
            self.head = i;
        } else {
            self.node_mut(t).after = i;
        }
        self.tail = i;
    }

    fn unlink_order(&mut self, i: u32) {
        let (b, a) = {
            let n = self.node(i);
            (n.before, n.after)
        };
        if b == NIL {
            self.head = a;
        } else {
            self.node_mut(b).after = a;
        }
        if a == NIL {
            self.tail = b;
        } else {
            self.node_mut(a).before = b;
        }
    }

    fn find<Q>(&self, hash: i32, key: &Q) -> Option<Found>
    where
        K: Borrow<Q>,
        Q: JavaEq + ?Sized,
    {
        if self.table.is_empty() {
            return None;
        }
        let b = spread(hash) as usize & (self.table.len() - 1);
        let mut prev = NIL;
        let mut e = self.table[b];
        let mut count = 0;
        while e != NIL {
            let n = self.node(e);
            if n.hash == hash && n.key.borrow().java_equals(key) {
                return Some(Found {
                    bucket: b,
                    prev,
                    node: e,
                    count,
                });
            }
            count += 1;
            prev = e;
            e = n.next;
        }
        Some(Found {
            bucket: b,
            prev,
            node: NIL,
            count,
        })
    }

    /// Unlink a found node from its bucket and the linked order, and free it.
    fn unlinkFound(&mut self, f: &Found) -> (K, V) {
        let next = self.node(f.node).next;
        if f.prev == NIL {
            self.table[f.bucket] = next;
        } else {
            self.node_mut(f.prev).next = next;
        }
        self.unlink_order(f.node);
        self.size -= 1;
        let n = match self.nodes[f.node as usize].take() {
            Some(n) => n,
            None => unreachable!("dangling HashMap node index"),
        };
        self.free.push(f.node);
        (n.key, n.value)
    }

    /// Append a new node at the end of bucket list (put-style). Returns its index.
    fn insertTail(&mut self, f: &Found, hash: i32, key: K, value: V) -> u32 {
        let i = self.alloc(Node {
            hash,
            key,
            value,
            next: NIL,
            before: NIL,
            after: NIL,
        });
        if f.prev == NIL {
            self.table[f.bucket] = i;
        } else {
            self.node_mut(f.prev).next = i;
        }
        self.link_last(i);
        i
    }

    /// Insert a new node at the head of its bucket list (compute-style). Returns its index.
    fn insertHead(&mut self, f: &Found, hash: i32, key: K, value: V) -> u32 {
        let first = self.table[f.bucket];
        let i = self.alloc(Node {
            hash,
            key,
            value,
            next: first,
            before: NIL,
            after: NIL,
        });
        self.table[f.bucket] = i;
        self.link_last(i);
        i
    }

    /// Iterate entries in the JVM's order.
    pub(crate) fn iter(&self) -> Iter<'_, K, V> {
        let (bucket, cur) = match self.order {
            LinkOrder::Hash => (0, NIL),
            LinkOrder::Insertion => (usize::MAX, self.head),
        };
        let mut it = Iter {
            map: self,
            bucket,
            cur,
            left: self.size,
        };
        if self.order == LinkOrder::Hash {
            it.advance_bucket();
        }
        it
    }
}

/// Result of a put-style insertion.
pub(crate) struct Put<V> {
    /// The previous value of an existing key (which was then replaced).
    pub(crate) old: Option<V>,
    /// The insertion asked for a tree bin on a table of 64 buckets or more.
    pub(crate) treeified: bool,
}

impl<K: JavaHash + JavaEq, V> Table<K, V> {
    pub(crate) fn get<Q>(&self, key: &Q) -> Option<&V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        match self.find(key.java_hash(), key) {
            Some(f) if f.node != NIL => Some(&self.node(f.node).value),
            _ => None,
        }
    }

    pub(crate) fn getMut<Q>(&mut self, key: &Q) -> Option<&mut V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        match self.find(key.java_hash(), key) {
            Some(f) if f.node != NIL => Some(&mut self.node_mut(f.node).value),
            _ => None,
        }
    }

    pub(crate) fn containsKey<Q>(&self, key: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        matches!(self.find(key.java_hash(), key), Some(f) if f.node != NIL)
    }

    /// `putVal(hash, key, value, onlyIfAbsent = false)`. An existing key keeps its node (and its
    /// key object) and gets the new value.
    pub(crate) fn put(&mut self, key: K, value: V) -> Put<V> {
        let hash = key.java_hash();
        if self.table.is_empty() {
            self.resize();
        }
        let f = match self.find(hash, &key) {
            Some(f) => f,
            None => unreachable!("table allocated above"),
        };
        if f.node != NIL {
            let old = std::mem::replace(&mut self.node_mut(f.node).value, value);
            return Put {
                old: Some(old),
                treeified: false,
            };
        }
        self.insertTail(&f, hash, key, value);
        let treeified = f.count >= TREEIFY_EXISTING_PUT && self.treeifyBin();
        self.size += 1;
        if self.size as i64 > self.threshold as i64 {
            self.resize();
        }
        Put {
            old: None,
            treeified,
        }
    }

    /// `computeIfAbsent(key, f)`; `f` returning `None` is a `null` result. Returns the index of the
    /// node now mapped (if any) and whether an insertion asked for a tree bin.
    pub(crate) fn computeIfAbsent(
        &mut self,
        key: K,
        f: impl FnOnce(&K) -> Option<V>,
    ) -> (Option<u32>, bool) {
        let hash = key.java_hash();
        // Pre-step of the compute family: allocate, or double while over the threshold (once).
        if self.table.is_empty() || (self.size as i64) > self.threshold as i64 {
            self.resize();
        }
        let found = match self.find(hash, &key) {
            Some(x) => x,
            None => unreachable!("table allocated above"),
        };
        if found.node != NIL {
            return (Some(found.node), false);
        }
        match f(&key) {
            None => (None, false),
            Some(v) => {
                let i = self.insertHead(&found, hash, key, v);
                let treeified = found.count >= TREEIFY_EXISTING_COMPUTE && self.treeifyBin();
                self.size += 1;
                (Some(i), treeified)
            }
        }
    }

    pub(crate) fn valueAt(&mut self, i: u32) -> &mut V {
        &mut self.node_mut(i).value
    }

    /// `remove(key)`: the removed value.
    pub(crate) fn remove<Q>(&mut self, key: &Q) -> Option<V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        let f = self.find(key.java_hash(), key)?;
        if f.node == NIL {
            return None;
        }
        Some(self.unlinkFound(&f).1)
    }

    /// `clear()`: keeps the table length.
    pub(crate) fn clear(&mut self) {
        if !self.table.is_empty() && self.size > 0 {
            for b in self.table.iter_mut() {
                *b = NIL;
            }
        }
        self.nodes.clear();
        self.free.clear();
        self.size = 0;
        self.head = NIL;
        self.tail = NIL;
    }
}

/// `java.util.HashMap` (bucket order). Every operation is fallible only through
/// [`JdkUnsupported::Treeify`] (see the module documentation).
pub struct HashMap<K, V> {
    t: Table<K, V>,
    failed: bool,
}

impl<K, V> Default for HashMap<K, V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K, V> HashMap<K, V> {
    /// `HashMap()`.
    pub fn new() -> Self {
        HashMap {
            t: Table::new(LinkOrder::Hash),
            failed: false,
        }
    }

    /// `HashMap(int initialCapacity)`.
    pub fn withCapacity(initialCapacity: i32) -> Result<Self, IllegalArgumentException> {
        Ok(HashMap {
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

    /// Diagnostic (tests): the table length as the serialized form reports it.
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

    fn fail(&mut self) -> JdkUnsupported {
        self.failed = true;
        JdkUnsupported::Treeify.raise()
    }

    /// `entrySet()` iteration (also `forEach`).
    pub fn entrySet(&self) -> Result<Iter<'_, K, V>, JdkUnsupported> {
        self.check()?;
        Ok(self.t.iter())
    }

    /// `keySet()` iteration.
    pub fn keySet(&self) -> Result<impl ExactSizeIterator<Item = &K> + '_, JdkUnsupported> {
        Ok(self.entrySet()?.map(|(k, _)| k))
    }

    /// `values()` iteration.
    pub fn values(&self) -> Result<impl ExactSizeIterator<Item = &V> + '_, JdkUnsupported> {
        Ok(self.entrySet()?.map(|(_, v)| v))
    }
}

impl<K: JavaHash + JavaEq, V> HashMap<K, V> {
    /// `get(key)`.
    pub fn get<Q>(&self, key: &Q) -> Result<Option<&V>, JdkUnsupported>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.check()?;
        Ok(self.t.get(key))
    }

    /// `get(key)` for a caller that then changes the value object in place.
    pub fn getMut<Q>(&mut self, key: &Q) -> Result<Option<&mut V>, JdkUnsupported>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.check()?;
        Ok(self.t.getMut(key))
    }

    /// `containsKey(key)`.
    pub fn containsKey<Q>(&self, key: &Q) -> Result<bool, JdkUnsupported>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.check()?;
        Ok(self.t.containsKey(key))
    }

    /// `put(key, value)`: the previous value. An insertion that would treeify a bin fails.
    pub fn put(&mut self, key: K, value: V) -> Result<Option<V>, JdkUnsupported> {
        self.check()?;
        let p = self.t.put(key, value);
        if p.treeified {
            return Err(self.fail());
        }
        Ok(p.old)
    }

    /// `computeIfAbsent(key, f)`; `f` returning `None` is a `null` result (nothing inserted).
    /// Returns the value now mapped, if any.
    pub fn computeIfAbsent(
        &mut self,
        key: K,
        f: impl FnOnce(&K) -> Option<V>,
    ) -> Result<Option<&mut V>, JdkUnsupported> {
        self.check()?;
        let (i, treeified) = self.t.computeIfAbsent(key, f);
        if treeified {
            return Err(self.fail());
        }
        Ok(i.map(|i| self.t.valueAt(i)))
    }

    /// `remove(key)`: the removed value.
    pub fn remove<Q>(&mut self, key: &Q) -> Result<Option<V>, JdkUnsupported>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.check()?;
        Ok(self.t.remove(key))
    }

    /// `clear()`. A failed map stays failed.
    pub fn clear(&mut self) -> Result<(), JdkUnsupported> {
        self.check()?;
        self.t.clear();
        Ok(())
    }
}

/// Iterator in the JVM's order.
pub struct Iter<'a, K, V> {
    map: &'a Table<K, V>,
    bucket: usize,
    cur: u32,
    left: usize,
}

impl<K, V> Iter<'_, K, V> {
    fn advance_bucket(&mut self) {
        while self.cur == NIL && self.bucket < self.map.table.len() {
            self.cur = self.map.table[self.bucket];
            self.bucket += 1;
        }
    }
}

impl<'a, K, V> Iterator for Iter<'a, K, V> {
    type Item = (&'a K, &'a V);
    fn next(&mut self) -> Option<Self::Item> {
        if self.cur == NIL {
            return None;
        }
        let n = self.map.node(self.cur);
        if self.map.order == LinkOrder::Hash {
            self.cur = n.next;
            self.advance_bucket();
        } else {
            self.cur = n.after;
        }
        self.left -= 1;
        Some((&n.key, &n.value))
    }
    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.left, Some(self.left))
    }
}

impl<K, V> ExactSizeIterator for Iter<'_, K, V> {}

#[cfg(test)]
mod tests {
    use super::*;

    /// Astra B1's reproduction: nine Integer keys in one bucket of a 64-bucket table. Java 17
    /// iterates 192,0,64,128,256,... (tree bin); the list model would give 0,64,128,... . The
    /// ninth put must fail, and so must everything after it, `clear()` included.
    #[test]
    fn treeify_is_a_sticky_strict_failure() {
        let before = JdkUnsupported::Treeify.occurrences();
        let mut m: HashMap<i32, i32> = HashMap::withCapacity(64).unwrap();
        for k in 0..8 {
            assert_eq!(m.put(k * 64, k), Ok(None));
        }
        assert!(m.entrySet().is_ok());
        assert_eq!(m.put(512, 8), Err(JdkUnsupported::Treeify));
        assert!(m.isFailed());
        assert!(JdkUnsupported::Treeify.occurrences() > before);
        assert!(m.entrySet().is_err());
        assert!(m.keySet().is_err());
        assert!(m.values().is_err());
        assert_eq!(m.get(&0), Err(JdkUnsupported::Treeify));
        assert_eq!(m.containsKey(&0), Err(JdkUnsupported::Treeify));
        assert_eq!(m.put(1, 1), Err(JdkUnsupported::Treeify));
        assert_eq!(m.remove(&0), Err(JdkUnsupported::Treeify));
        assert_eq!(m.clear(), Err(JdkUnsupported::Treeify));
        assert!(m.entrySet().is_err(), "clear() must not reset the failure");
        assert!(m.computeIfAbsent(7, |_| Some(7)).is_err());
    }

    /// compute-style insertion asks for a tree bin at 7 existing keys.
    #[test]
    fn compute_if_absent_treeify_fails() {
        let mut m: HashMap<i32, i32> = HashMap::withCapacity(64).unwrap();
        for k in 0..7 {
            assert!(m.computeIfAbsent(k * 64, |_| Some(k)).unwrap().is_some());
        }
        assert!(m.computeIfAbsent(7 * 64, |_| Some(7)).is_err());
        assert!(m.isFailed());
    }

    /// Below 64 buckets a tree-bin request doubles the table instead: no failure.
    #[test]
    fn small_table_resizes_instead() {
        let mut m: HashMap<i32, i32> = HashMap::new();
        for k in 0..10 {
            m.put(k * 64, k).unwrap();
        }
        assert!(!m.isFailed());
        assert_eq!(m.capacity(), 64);
    }

    #[test]
    fn negative_capacity() {
        let e = HashMap::<i32, i32>::withCapacity(-1).err().unwrap();
        assert_eq!(e.message(), "Illegal initial capacity: -1");
    }
}
