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
//! # Tree bins for arbitrary objects: a strict failure (L19.2)
//! The specialized maps below also model tree bins for string and integer keys.
//! Other object types can require an identity tie-breaker. When an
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
            let old = std::mem::take(&mut self.table);
            for (bucket, &headIdx) in old.iter().enumerate() {
                // Doubling adds one hash bit. Only this bucket can feed
                // either of its two successors, so two local tails suffice.
                let mut tails = [NIL; 2];
                let mut e = headIdx;
                while e != NIL {
                    let (h, next) = {
                        let n = self.node(e);
                        (n.hash, n.next)
                    };
                    let bit = spread(h) as usize & oldCap;
                    let tail = &mut tails[usize::from(bit != 0)];
                    self.node_mut(e).next = NIL;
                    if *tail == NIL {
                        newTab[bucket + bit] = e;
                    } else {
                        self.node_mut(*tail).next = e;
                    }
                    *tail = e;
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
        if self.order == LinkOrder::Hash {
            return;
        }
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
        if self.order == LinkOrder::Hash {
            return;
        }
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
        if self.order == LinkOrder::Hash && self.size != 0 {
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
            if self.left > 1 {
                self.advance_bucket();
            }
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

/// Ordered values for String-keyed maps, including iterator removals.
/// String ordering on ties uses the original UTF-16 units. This separate
/// surface keeps the strict treeification guard for arbitrary Object keys.
use crate::java::lang::j_str::JStr;

struct StringSlot<V> {
    key: Option<JStr>,
    hash: i32,
    value: V,
}
pub struct StringValueMap<V> {
    lookup: std::collections::HashMap<Option<JStr>, usize>,
    slots: Vec<Option<StringSlot<V>>>,
    free: Vec<usize>,
    bins: Vec<HashBin>,
}
impl<V> Default for StringValueMap<V> {
    fn default() -> Self {
        Self {
            lookup: Default::default(),
            slots: Vec::new(),
            free: Vec::new(),
            bins: Vec::new(),
        }
    }
}
fn string_compare<V>(slots: &[Option<StringSlot<V>>], i: usize, j: usize) -> std::cmp::Ordering {
    let a = slots[i].as_ref().unwrap();
    let b = slots[j].as_ref().unwrap();
    a.hash.cmp(&b.hash).then_with(|| {
        a.key
            .as_ref()
            .map(JStr::as_units)
            .cmp(&b.key.as_ref().map(JStr::as_units))
    })
}
impl<V> StringValueMap<V> {
    /// HashMap(Map) for a source with distinct string keys in encounter order.
    /// Size the table before inserting. Growing from the default capacity can
    /// change the iteration order when many strings occupy the same bucket.
    pub fn fromStringEntries(entries: impl ExactSizeIterator<Item = (JStr, V)>) -> Self {
        let count = entries.len();
        let mut result = Self::default();
        if count != 0 {
            let capacity = tableSizeFor(f2i(count as f32 / LOAD_FACTOR + 1.0));
            result.bins.resize_with(capacity as usize, HashBin::default);
            result.lookup.reserve(count);
            result.slots.reserve(count);
            for (key, value) in entries {
                result.put(Some(key), value);
            }
        }
        result
    }

    pub fn len(&self) -> usize {
        self.lookup.len()
    }
    pub fn is_empty(&self) -> bool {
        self.lookup.is_empty()
    }
    pub fn contains(&self, key: &Option<JStr>) -> bool {
        self.lookup.contains_key(key)
    }
    pub fn values(&self) -> impl Iterator<Item = &V> {
        self.bins.iter().flat_map(|b| {
            b.order
                .iter()
                .map(|&i| &self.slots[i].as_ref().unwrap().value)
        })
    }
    pub fn put(&mut self, key: Option<JStr>, value: V) {
        if let Some(&i) = self.lookup.get(&key) {
            self.slots[i].as_mut().unwrap().value = value;
            return;
        }
        self.insert_string(key, value, false);
    }

    /// Java HashMap.computeIfAbsent for a non-null value. A repeated key
    /// can still resize the table, even if the callback is never invoked.
    pub fn compute_if_absent(
        &mut self,
        key: Option<JStr>,
        make: impl FnOnce(&Option<JStr>) -> V,
    ) -> &mut V {
        let n = self.bins.len();
        if self.lookup.len() > n / 4 * 3 {
            self.grow_string_table();
        }
        let i = if let Some(&i) = self.lookup.get(&key) {
            i
        } else {
            let value = make(&key);
            self.insert_string(key, value, true)
        };
        &mut self.slots[i].as_mut().unwrap().value
    }

    pub fn for_each_value_mut(&mut self, mut apply: impl FnMut(&mut V)) {
        for bin in &self.bins {
            for &i in &bin.order {
                apply(&mut self.slots[i].as_mut().unwrap().value);
            }
        }
    }

    fn insert_string(&mut self, key: Option<JStr>, value: V, compute: bool) -> usize {
        let h = key.as_ref().map_or(0, JStr::hashCode) as u32;
        let hash = (h ^ (h >> 16)) as i32;
        let i = self.free.pop().unwrap_or_else(|| {
            self.slots.push(None);
            self.slots.len() - 1
        });
        self.lookup.insert(key.clone(), i);
        self.slots[i] = Some(StringSlot { key, hash, value });
        if self.bins.is_empty() {
            self.bins.resize_with(16, HashBin::default)
        }
        let n = self.bins.len();
        let bin = &mut self.bins[(hash as usize) & (n - 1)];
        let compare = |a, b| string_compare(&self.slots, a, b);
        let grow = bin.insert_distinct(i, compute, n, &compare);
        if grow || (!compute && self.lookup.len() > n / 4 * 3) {
            self.grow_string_table();
        }
        i
    }

    fn grow_string_table(&mut self) {
        let n = self.bins.len();
        if n > 0 && n < (1 << 30) {
            let compare = |a, b| string_compare(&self.slots, a, b);
            let mut next = Vec::new();
            next.resize_with(n * 2, HashBin::default);
            for (j, mut bin) in self.bins.drain(..).enumerate() {
                let Some(&first) = bin.order.first() else {
                    continue;
                };
                let side = |i: usize| n & (self.slots[i].as_ref().unwrap().hash as usize);
                let bit = side(first);
                if bin.order.iter().all(|&i| side(i) == bit) {
                    // A singleton is moved directly, even if an iterator
                    // left it as the final member of a tree bin.
                    if (2..=6).contains(&bin.order.len()) {
                        bin.tree = None;
                    }
                    next[j + bit] = bin;
                    continue;
                }
                for i in bin.order {
                    next[j + side(i)].order.push(i)
                }
                if bin.tree.is_some() {
                    for k in [j, j + n] {
                        if next[k].order.len() > 6 {
                            next[k].build_tree(&compare)
                        }
                    }
                }
            }
            self.bins = next;
        }
    }
    /// Java clear retains its allocated table and the next resize threshold.
    pub fn clear(&mut self) {
        self.lookup.clear();
        self.slots.clear();
        self.free.clear();
        for bin in &mut self.bins {
            *bin = HashBin::default();
        }
    }
    pub fn remove_from_iterator(&mut self, key: &Option<JStr>) -> Option<V> {
        self.remove_entry(key, false)
    }
    /// Ordinary key removal can promote the new tree root to the front.
    /// Iterator removal must keep the remaining traversal in its original order.
    pub fn remove(&mut self, key: &Option<JStr>) -> Option<V> {
        self.remove_entry(key, true)
    }
    fn remove_entry(&mut self, key: &Option<JStr>, movable: bool) -> Option<V> {
        let i = self.lookup.remove(key)?;
        let mask = self.bins.len() - 1;
        let slot = self.slots[i].take().unwrap();
        self.free.push(i);
        self.bins[(slot.hash as usize) & mask].remove_node(i, movable);
        Some(slot.value)
    }
}

// Only admit keys with a known JDK order for distinct keys of equal hash.
mod comparable_key {
    use super::{JavaEq, JavaHash};
    use std::cmp::Ordering;

    pub trait Key: JavaHash + JavaEq {
        fn compare_key(&self, other: &Self) -> Ordering;
    }

    impl Key for i32 {
        fn compare_key(&self, other: &Self) -> Ordering {
            self.cmp(other)
        }
    }

    // Owned Java strings compare the original UTF-16 units, including lone
    // surrogates. The null entry follows the same ordering as borrowed keys.
    impl Key for Option<super::JStr> {
        fn compare_key(&self, other: &Self) -> Ordering {
            self.cmp(other)
        }
    }

    impl Key for Option<&str> {
        fn compare_key(&self, other: &Self) -> Ordering {
            match (self, other) {
                (Some(x), Some(y)) => x.encode_utf16().cmp(y.encode_utf16()),
                _ => self.cmp(other),
            }
        }
    }
}

/// The common case uses Table's compact chains. Only tree bins need
/// additional links to reproduce the JDK's root changes and iteration order.
pub struct ComparableHashMap<K, V> {
    table: Table<K, V>,
    trees: std::collections::BTreeMap<usize, HashBin>,
}

impl<V> ComparableHashMap<i32, V> {
    /// Preserve the finished table for callers of the strict HashMap API.
    /// Tree bins already have their iteration order in the bucket chains.
    /// Future writes use the ordinary strict map rules, including its tree limit.
    pub fn into_lookup_map(self) -> HashMap<i32, V> {
        HashMap {
            t: self.table,
            failed: false,
        }
    }
}

/// Borrow the original names, including nulls, without allocating JStr keys.
pub type BorrowedStringValueMap<'a, V> = ComparableHashMap<Option<&'a str>, V>;

/// Exclusive key traversal. Java Iterator.remove changes neither the
/// remaining chain order nor the bucket array. Keep the successor index
/// before unlinking the current entry, without a snapshot of the keys.
pub struct KeyIterator<'a, K, V> {
    map: &'a mut ComparableHashMap<K, V>,
    current: Option<Found>,
    bucket: usize,
    next: u32,
    previous: u32,
    remaining: usize,
}

impl<K: comparable_key::Key + Copy, V> Iterator for KeyIterator<'_, K, V> {
    type Item = K;

    fn next(&mut self) -> Option<K> {
        if self.remaining == 0 {
            // An unsuccessful next leaves the last returned key removable.
            return None;
        }
        while self.next == NIL {
            self.next = self.map.table.table[self.bucket];
            self.bucket += 1;
            self.previous = NIL;
        }
        let id = self.next;
        let node = self.map.table.node(id);
        self.current = Some(Found {
            bucket: self.bucket - 1,
            prev: self.previous,
            node: id,
            // count is only used for insertion.
            count: 0,
        });
        self.next = node.next;
        self.previous = id;
        self.remaining -= 1;
        Some(node.key)
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.remaining, Some(self.remaining))
    }
}

impl<K: comparable_key::Key + Copy, V> ExactSizeIterator for KeyIterator<'_, K, V> {}
impl<K: comparable_key::Key + Copy, V> std::iter::FusedIterator for KeyIterator<'_, K, V> {}

impl<K: comparable_key::Key, V> KeyIterator<'_, K, V> {
    /// None corresponds to Iterator.remove without an intervening next.
    pub fn remove(&mut self) -> Option<V> {
        let f = self.current.take()?;
        self.previous = f.prev;
        Some(self.map.unlink(&f, false))
    }
}

impl<K: comparable_key::Key, V> Default for ComparableHashMap<K, V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K: comparable_key::Key, V> ComparableHashMap<K, V> {
    pub fn new() -> Self {
        Self {
            table: Table::new(LinkOrder::Hash),
            trees: Default::default(),
        }
    }

    pub fn withCapacity(initialCapacity: i32) -> Result<Self, IllegalArgumentException> {
        Ok(Self {
            table: Table::withCapacity(initialCapacity, LinkOrder::Hash)?,
            trees: Default::default(),
        })
    }

    pub fn size(&self) -> usize {
        self.table.size()
    }

    pub fn entrySet(&self) -> Iter<'_, K, V> {
        self.table.iter()
    }

    pub fn keySet(&self) -> impl ExactSizeIterator<Item = &K> {
        self.table.iter().map(|(key, _)| key)
    }

    pub fn keyIterator(&mut self) -> KeyIterator<'_, K, V>
    where
        K: Copy,
    {
        KeyIterator {
            remaining: self.size(),
            map: self,
            current: None,
            bucket: 0,
            next: NIL,
            previous: NIL,
        }
    }

    pub fn values(&self) -> impl ExactSizeIterator<Item = &V> {
        self.table.iter().map(|(_, value)| value)
    }

    pub fn containsKey(&self, key: &K) -> bool {
        self.table.containsKey(key)
    }

    pub fn get(&self, key: &K) -> Option<&V> {
        self.table.get(key)
    }

    pub fn getMut(&mut self, key: &K) -> Option<&mut V> {
        self.table.getMut(key)
    }

    fn unlink(&mut self, f: &Found, movable: bool) -> V {
        let (_, old) = self.table.unlinkFound(f);
        let b = f.bucket;
        if let Some(bin) = self.trees.get_mut(&b) {
            bin.remove_node(f.node as usize, movable);
            if bin.tree.is_none() {
                // unlinkFound already removed the entry from the chain.
                self.trees.remove(&b);
            } else if movable && self.table.table[b] as usize != bin.order[0] {
                Self::relink(&mut self.table, b, bin);
            }
        }
        old
    }

    pub fn remove(&mut self, key: &K) -> Option<V> {
        let f = self.table.find(key.java_hash(), key)?;
        (f.node != NIL).then(|| self.unlink(&f, true))
    }

    pub fn remove_from_iterator(&mut self, key: &K) -> Option<V> {
        let f = self.table.find(key.java_hash(), key)?;
        (f.node != NIL).then(|| self.unlink(&f, false))
    }

    pub fn clear(&mut self) {
        self.table.clear();
        self.trees.clear();
    }

    pub fn put(&mut self, key: K, value: V) -> Option<V> {
        self.update(key, value, false)
    }

    /// Remove a present mapping, or put a new value if absent. This is the
    /// non-null-value case of a remove followed by a put on a miss. Do the
    /// hash and chain lookup once, with the insertion rules of putVal.
    pub fn removeOrPut(&mut self, key: K, value: V) -> Option<V> {
        self.update(key, value, true)
    }

    fn update(&mut self, key: K, value: V, remove_if_present: bool) -> Option<V> {
        let hash = key.java_hash();
        if self.table.table.is_empty() {
            self.table.resize();
        }
        let f = self.table.find(hash, &key).expect("table allocated above");
        let b = f.bucket;
        if f.node != NIL {
            return Some(if remove_if_present {
                self.unlink(&f, true)
            } else {
                std::mem::replace(&mut self.table.node_mut(f.node).value, value)
            });
        }
        let id = self.table.insertTail(&f, hash, key, value);
        if let Some(bin) = self.trees.get_mut(&b) {
            let table = &self.table;
            bin.add_to_tree(id as usize, &|a, b| Self::compare(table, a, b));
            Self::relink(&mut self.table, b, bin);
        } else if f.count >= TREEIFY_EXISTING_PUT {
            if self.table.table.len() < MIN_TREEIFY_CAPACITY {
                self.grow();
            } else {
                let mut bin = HashBin::default();
                let mut node = self.table.table[b];
                while node != NIL {
                    bin.order.push(node as usize);
                    node = self.table.node(node).next;
                }
                self.install_tree(b, bin);
            }
        }
        self.table.size += 1;
        if self.table.size as i64 > self.table.threshold as i64 {
            self.grow();
        }
        None
    }

    fn compare(table: &Table<K, V>, a: usize, b: usize) -> std::cmp::Ordering {
        let left = table.node(a as u32);
        let right = table.node(b as u32);
        let h = spread(left.hash) as i32;
        h.cmp(&(spread(right.hash) as i32))
            .then_with(|| left.key.compare_key(&right.key))
    }

    fn relink(table: &mut Table<K, V>, b: usize, bin: &HashBin) {
        let mut next = NIL;
        for &id in bin.order.iter().rev() {
            table.node_mut(id as u32).next = next;
            next = id as u32;
        }
        table.table[b] = next;
    }

    fn install_tree(&mut self, b: usize, mut bin: HashBin) {
        bin.build_tree(&|a, b| Self::compare(&self.table, a, b));
        Self::relink(&mut self.table, b, &bin);
        self.trees.insert(b, bin);
    }

    fn grow(&mut self) {
        let old = self.table.table.len();
        self.table.resize();
        if old == self.table.table.len() || self.trees.is_empty() {
            return;
        }
        // Table::resize has already split each chain in encounter order.
        // A tree that stayed on one side keeps its old shape. When both
        // sides are populated, rebuild only those with more than six keys.
        for (b, bin) in std::mem::take(&mut self.trees) {
            let low = self.table.table[b] != NIL;
            let high = self.table.table[b + old] != NIL;
            if !low || !high {
                // Only chains with two or more nodes go through split.
                if bin.order.len() == 1 || bin.order.len() > 6 {
                    self.trees.insert(if low { b } else { b + old }, bin);
                }
                continue;
            }
            for slot in [b, b + old] {
                let mut next = HashBin::default();
                let mut node = self.table.table[slot];
                while node != NIL {
                    next.order.push(node as usize);
                    node = self.table.node(node).next;
                }
                if next.order.len() > 6 {
                    self.install_tree(slot, next);
                }
            }
        }
    }
}

impl HashBin {
    fn remove_node(&mut self, i: usize, movable: bool) {
        self.order.retain(|&id| id != i);
        if self.order.is_empty() {
            self.tree = None;
        } else if let Some(tree) = &mut self.tree {
            let [left, right] = tree.links[tree.root].children;
            if movable
                && (right.is_none() || left.and_then(|n| tree.links[n].children[0]).is_none())
            {
                self.tree = None;
            } else {
                tree.unlink(i);
                if movable {
                    self.promote_root();
                }
            }
        }
    }
}

/// One JDK hash bucket, storing caller-owned slot indices in iteration order.
/// The caller chooses the table capacity and compares slots by spread hash,
/// then by key. The bucket owns all tree links and balancing state.
#[derive(Default)]
pub struct HashBin {
    order: Vec<usize>,
    tree: Option<Box<StringTree>>,
}

impl HashBin {
    /// Add a distinct slot. Compute-style insertion prepends to a list,
    /// put-style insertion appends. Return true if the table must grow
    /// instead of turning this bucket into a tree.
    #[must_use]
    pub fn insert_distinct(
        &mut self,
        node: usize,
        compute: bool,
        capacity: usize,
        compare: &impl Fn(usize, usize) -> std::cmp::Ordering,
    ) -> bool {
        if self.tree.is_some() {
            self.add_to_tree(node, compare);
            return false;
        }
        let threshold = if compute {
            self.order.insert(0, node);
            TREEIFY_EXISTING_COMPUTE
        } else {
            self.order.push(node);
            TREEIFY_EXISTING_PUT
        };
        if self.order.len() <= threshold {
            return false;
        }
        if capacity < MIN_TREEIFY_CAPACITY {
            return true;
        }
        self.build_tree(compare);
        false
    }

    /// Double an append-only table using each slot's spread hash.
    /// An unsplit bucket keeps its root. Maps supporting removal handle
    /// small, unsplit trees separately after iterator removals.
    pub fn grow_append_only(
        bins: &mut Vec<Self>,
        hashes: &[i32],
        compare: &impl Fn(usize, usize) -> std::cmp::Ordering,
    ) {
        let n = bins.len();
        if n >= MAXIMUM_CAPACITY as usize {
            return;
        }
        let mut next = Vec::new();
        next.resize_with(2 * n, Self::default);
        for (j, bin) in bins.drain(..).enumerate() {
            let Some(&first) = bin.order.first() else {
                continue;
            };
            let side = |k: usize| n & hashes[k] as usize;
            let bit = side(first);
            if bin.order.iter().all(|&k| side(k) == bit) {
                next[j + bit] = bin;
                continue;
            }
            for k in bin.order {
                next[j + side(k)].order.push(k);
            }
            if bin.tree.is_some() {
                for k in [j, j + n] {
                    if next[k].order.len() > 6 {
                        next[k].build_tree(compare);
                    }
                }
            }
        }
        *bins = next;
    }

    /// Consume the bucket in JDK iteration order.
    pub fn into_order(self) -> Vec<usize> {
        self.order
    }

    fn promote_root(&mut self) {
        if let Some(tree) = &self.tree {
            let root = tree.links[tree.root].node;
            if let Some(at) = self.order.iter().position(|&n| n == root) {
                self.order[..=at].rotate_right(1);
            }
        }
    }

    fn build_tree(&mut self, compare: &impl Fn(usize, usize) -> std::cmp::Ordering) {
        let mut tree = StringTree {
            root: 0,
            links: vec![StringLink {
                node: self.order[0],
                parent: None,
                children: [None; 2],
                red: false,
            }],
        };
        for &node in &self.order[1..] {
            tree.insert(node, compare);
        }
        self.tree = Some(Box::new(tree));
        self.promote_root();
    }

    fn add_to_tree(&mut self, node: usize, compare: &impl Fn(usize, usize) -> std::cmp::Ordering) {
        if let Some(tree) = &mut self.tree {
            // In a tree bin a new key enters the iteration chain immediately
            // after its search parent, then the balanced root moves to front.
            let parent = tree.insert(node, compare);
            let at = self
                .order
                .iter()
                .position(|&n| n == parent)
                .map_or(self.order.len(), |i| i + 1);
            self.order.insert(at, node);
            self.promote_root();
        }
    }
}

// Branch indices are local to this bucket. Only StringLink::node indexes caller slots.
struct StringTree {
    root: usize,
    links: Vec<StringLink>,
}

struct StringLink {
    node: usize,
    parent: Option<usize>,
    children: [Option<usize>; 2],
    red: bool,
}

impl StringTree {
    fn insert(
        &mut self,
        node: usize,
        compare: &impl Fn(usize, usize) -> std::cmp::Ordering,
    ) -> usize {
        let mut parent = self.root;
        loop {
            let side = usize::from(compare(node, self.links[parent].node).is_gt());
            if let Some(child) = self.links[parent].children[side] {
                parent = child;
            } else {
                let child = self.links.len();
                self.links.push(StringLink {
                    node,
                    parent: Some(parent),
                    children: [None; 2],
                    red: true,
                });
                self.links[parent].children[side] = Some(child);
                self.rebalance(child);
                return self.links[parent].node;
            }
        }
    }

    /// Rotate so the child on the specified side takes its parent's place.
    fn raise(&mut self, parent: usize, child: usize, side: usize) {
        let inner = self.links[child].children[1 - side];
        self.links[parent].children[side] = inner;
        if let Some(i) = inner {
            self.links[i].parent = Some(parent);
        }
        let above = self.links[parent].parent;
        self.links[child].parent = above;
        if let Some(g) = above {
            let branch = usize::from(self.links[g].children[1] == Some(parent));
            self.links[g].children[branch] = Some(child);
        } else {
            self.root = child;
        }
        self.links[child].children[1 - side] = Some(parent);
        self.links[parent].parent = Some(child);
    }

    fn rebalance(&mut self, mut child: usize) {
        while let Some(parent) = self.links[child].parent
            && self.links[parent].red
        {
            let Some(grand) = self.links[parent].parent else {
                break;
            };
            let side = usize::from(self.links[grand].children[1] == Some(parent));
            if let Some(uncle) = self.links[grand].children[1 - side]
                && self.links[uncle].red
            {
                self.links[parent].red = false;
                self.links[uncle].red = false;
                self.links[grand].red = true;
                child = grand;
                continue;
            }
            let middle = if self.links[parent].children[side] == Some(child) {
                parent
            } else {
                self.raise(parent, child, 1 - side);
                child
            };
            self.links[middle].red = false;
            self.links[grand].red = true;
            self.raise(grand, middle, side);
            break;
        }
        self.links[self.root].red = false;
    }
}

impl StringTree {
    /// HashMap iterator removals keep the traversal chain fixed. In the
    /// search tree alone, replace a node with two children by its successor.
    fn unlink(&mut self, id: usize) {
        let mut gone = self.links.iter().position(|e| e.node == id).unwrap();
        if let [Some(_), Some(mut next)] = self.links[gone].children {
            while let Some(left) = self.links[next].children[0] {
                next = left
            }
            self.links[gone].node = self.links[next].node;
            gone = next;
        }
        let [left, right] = self.links[gone].children;
        let child = left.or(right);
        let parent = self.links[gone].parent;
        if let Some(p) = parent {
            let branch = usize::from(self.links[p].children[1] == Some(gone));
            self.links[p].children[branch] = child;
            if let Some(c) = child {
                self.links[c].parent = Some(p)
            }
            if !self.links[gone].red {
                self.fix_missing_black(p, branch)
            }
        } else if let Some(c) = child {
            self.root = c;
            self.links[c].parent = None;
            self.links[c].red = false;
        }
        // Compact the arena and repair only the edges incident on its last node.
        let old = self.links.len() - 1;
        self.links.swap_remove(gone);
        if old != gone {
            if let Some(p) = self.links[gone].parent {
                let branch = usize::from(self.links[p].children[1] == Some(old));
                self.links[p].children[branch] = Some(gone);
            } else {
                self.root = gone
            }
            for c in self.links[gone].children.into_iter().flatten() {
                self.links[c].parent = Some(gone)
            }
        }
    }
    fn red(&self, node: Option<usize>) -> bool {
        node.is_some_and(|i| self.links[i].red)
    }
    fn fix_missing_black(&mut self, mut p: usize, mut side: usize) {
        loop {
            if let Some(x) = self.links[p].children[side]
                && self.links[x].red
            {
                self.links[x].red = false;
                return;
            }
            let other = 1 - side;
            let mut sib = self.links[p].children[other].expect("unequal black heights");
            if self.links[sib].red {
                self.links[sib].red = false;
                self.links[p].red = true;
                self.raise(p, sib, other);
                sib = self.links[p].children[other].unwrap();
            }
            let children = self.links[sib].children;
            if !self.red(children[other]) {
                if !self.red(children[side]) {
                    self.links[sib].red = true;
                    if self.links[p].red || p == self.root {
                        self.links[p].red = false;
                        return;
                    }
                    let parent = self.links[p].parent.unwrap();
                    side = usize::from(self.links[parent].children[1] == Some(p));
                    p = parent;
                    continue;
                }
                let inner = children[side].unwrap();
                self.links[inner].red = false;
                self.links[sib].red = true;
                self.raise(sib, inner, side);
                sib = inner;
            }
            self.links[sib].red = self.links[p].red;
            self.links[p].red = false;
            let outer = self.links[sib].children[other].unwrap();
            self.links[outer].red = false;
            self.raise(p, sib, other);
            return;
        }
    }
}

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
