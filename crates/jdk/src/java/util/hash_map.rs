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
//! - put-style insertion of a new key (`put`, `putIfAbsent`, `HashSet.add`, `putAll`) appends to
//!   the end of its bucket list. Then, if the bucket held 8 or more keys before the insertion, the
//!   table doubles when `n < 64`, or the bucket becomes a tree bin when `n >= 64`. Then the size
//!   is incremented and the table doubles if `size > threshold`.
//! - compute-style insertion (`computeIfAbsent`, `compute`, `merge`) first doubles the table if
//!   `size > threshold` (or allocates it if absent), whether or not anything is then inserted.
//!   A new key goes to the head of its bucket list; if the bucket held 7 or more keys before, the
//!   table doubles when `n < 64` or the bucket becomes a tree bin. No threshold check follows, so
//!   the size can exceed the threshold until the next insertion.
//! - Doubling splits each bucket `j` into buckets `j` and `j + n`, keeping relative order.
//! - Threshold: on allocation and on doubling from `n < 16`, `threshold = (int)(newN * loadFactor)`
//!   (float arithmetic). On doubling from `n >= 16`, the old threshold is doubled (int shift); if
//!   that gives 0 it is recomputed as above. At `n = 2^30` the table stops growing.
//! - Removal unlinks the node; the table never shrinks; `clear()` keeps the table length.
//! - Constructors: default is 16 / 0.75 on first insertion. `HashMap(c, lf)` allocates
//!   `tableSizeFor(c)` (next power of two `>= c`, at least 1, at most 2^30) on first insertion.
//!   `HashMap(Map m)`, `putAll(m)` and `clone()` presize: if the table is not allocated,
//!   `t = (int)((float)s / lf + 1.0f)` and the pending length becomes `tableSizeFor(t)` when that
//!   is larger; if it is allocated, it doubles while `s > threshold` (and `n < 2^30`). Then each entry of `m` is
//!   put in `m`'s iteration order. `clone()` keeps the load factor and starts from an unallocated
//!   table with no pending length.
//! - The table is allocated by the first put-style or compute-style call (even one that inserts
//!   nothing), never by lookups, `remove`, `computeIfPresent`, `replace`, `clear` or an empty
//!   `putAll`.
//!
//! # Tree bins: the JVM fallback signal
//! Order inside a tree bin depends on red-black tree structure that is not modelled. When an
//! insertion would treeify a bin (the bucket rules above with `n >= 64`), the map records it:
//! [`HashMap::needsJvmFallback`] becomes true and stays true until `clear()`, and copies of such a
//! map inherit it. From then on the iteration order of this model must not be trusted. The map can
//! record an [`OpLog`] from construction; replaying it on a real `java.util.HashMap` (see
//! `OpLog`'s format) reproduces the true order. Linked maps are unaffected: their order is the
//! linked list.
//!
//! Cost: buckets are always lists here, so a lookup in a bucket of `b` keys is O(b). Java turns
//! such buckets into trees (O(log b)); with many equal hashes the model is slower than Java, and
//! such a map is flagged for the fallback anyway.

#![allow(non_snake_case)]

use std::borrow::Borrow;

use crate::java::lang::object::{JavaEq, JavaHash};

const NIL: u32 = u32::MAX;
pub const DEFAULT_INITIAL_CAPACITY: i32 = 16;
pub const DEFAULT_LOAD_FACTOR: f32 = 0.75;
pub const MAXIMUM_CAPACITY: i32 = 1 << 30;
/// Existing nodes in a bucket at which a put-style insertion asks for a tree bin.
const TREEIFY_EXISTING_PUT: usize = 8;
/// Existing nodes in a bucket at which a compute-style insertion asks for a tree bin.
const TREEIFY_EXISTING_COMPUTE: usize = 7;
/// Below this table length a tree-bin request doubles the table instead.
const MIN_TREEIFY_CAPACITY: usize = 64;

/// `IllegalArgumentException` from a constructor.
#[derive(Clone, Debug, PartialEq)]
pub enum IllegalArgumentException {
    /// "Illegal initial capacity: " + capacity
    InitialCapacity(i32),
    /// "Illegal load factor: " + Float.toString(loadFactor). The text needs `Float.toString`.
    LoadFactor(f32),
}

impl IllegalArgumentException {
    pub fn class_name(&self) -> &'static str {
        "java.lang.IllegalArgumentException"
    }
    /// The message, when it does not need `Float.toString` (else `None`).
    pub fn message_if_integral(&self) -> Option<String> {
        match self {
            IllegalArgumentException::InitialCapacity(c) => {
                Some(format!("Illegal initial capacity: {c}"))
            }
            IllegalArgumentException::LoadFactor(_) => None,
        }
    }
}

/// `HashMap.tableSizeFor`: the smallest power of two `>= cap`, at least 1, at most 2^30.
pub fn tableSizeFor(cap: i32) -> i32 {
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
    /// `LinkedHashMap` / `LinkedHashSet` in insertion order.
    Insertion,
    /// `LinkedHashMap` with `accessOrder = true`.
    Access,
}

struct Node<K, V> {
    hash: i32,
    key: K,
    value: V,
    next: u32,
    before: u32,
    after: u32,
}

/// `LinkedHashMap.removeEldestEntry` as `f(eldestKey, eldestValue, size())`.
pub type RemoveEldest<K, V> = Box<dyn FnMut(&K, &V, usize) -> bool>;

/// Encodes one key into the [`OpLog`] byte format.
pub type KeyEncoder<K> = fn(&K, &mut Vec<u8>);

/// The fallback operation log: what a real `java.util.HashMap` must replay to reach the same
/// iteration order. Values are not recorded (order never depends on them); the replayer uses
/// placeholders.
///
/// Byte format (big-endian, as `DataInputStream` reads it). Ops:
/// - `0x01` new `HashMap()`
/// - `0x02 i32 c` new `HashMap(c)`
/// - `0x03 i32 c, f32 lf` new `HashMap(c, lf)`
/// - `0x04 SRC` new `HashMap(src)` (copy constructor)
/// - `0x05 f32 lf, SRC` `clone()` of a map with load factor `lf` whose entries are `src`:
///   replay as `((HashMap) new HashMap(16, lf).clone()).putAll(src)`
/// - `0x10 KEY` `put(key, v)` (also `putIfAbsent` and `HashSet.add` that inserted)
/// - `0x11 KEY` `computeIfAbsent(key, k -> v)` (any compute-style call that inserted)
/// - `0x12 KEY` `computeIfAbsent(key, k -> null)` (compute-style call with no structural change)
/// - `0x13 KEY` `compute(key, (k, v) -> null)` (compute-style call that removed the key)
/// - `0x14 KEY` `remove(key)` (also iterator removal and `computeIfPresent` removal)
/// - `0x15 SRC` `putAll(src)`
/// - `0x16` `clear()`
/// - `0x17 u32 n, n KEY` iterator removal of these keys: replay as
///   `keySet().removeIf(set::contains)` (removal through an iterator differs from `remove(key)`
///   inside tree bins)
///
/// `SRC` is a source map in iteration order: `0x00 u32 n, n KEY` (a map with exactly that order,
/// e.g. a `LinkedHashMap`), or `0x01 u32 len, <len bytes of a nested log>` (the source is the map
/// that nested log produces). `KEY` is written by the [`KeyEncoder`]; the standard encoders are in
/// [`JavaKeyEncode`].
pub struct OpLog<K> {
    encoder: KeyEncoder<K>,
    bytes: Vec<u8>,
    /// False if something could not be recorded (e.g. copying from a flagged map without a log).
    complete: bool,
}

impl<K> OpLog<K> {
    fn new(encoder: KeyEncoder<K>) -> Self {
        OpLog {
            encoder,
            bytes: Vec::new(),
            complete: true,
        }
    }
    pub fn bytes(&self) -> &[u8] {
        &self.bytes
    }
    pub fn isComplete(&self) -> bool {
        self.complete
    }
    pub fn encoder(&self) -> KeyEncoder<K> {
        self.encoder
    }
    fn op(&mut self, code: u8) {
        self.bytes.push(code);
    }
    fn op_key(&mut self, code: u8, key: &K) {
        self.bytes.push(code);
        (self.encoder)(key, &mut self.bytes);
    }
}

/// Standard key encodings for the [`OpLog`] (tag byte, then payload):
/// `S u32 n, n u16` String; `I i32` Integer; `J i64` Long; `D u64` Double (raw bits);
/// `F u32` Float (raw bits); `Z u8` Boolean; `C u16` Character; `N` null;
/// `H i32 hash, u64 id` a stand-in key with that hashCode and equality by id.
pub trait JavaKeyEncode {
    fn encodeKey(&self, out: &mut Vec<u8>);
}

impl JavaKeyEncode for str {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        let units: Vec<u16> = self.encode_utf16().collect();
        out.push(b'S');
        out.extend_from_slice(&(units.len() as u32).to_be_bytes());
        for u in units {
            out.extend_from_slice(&u.to_be_bytes());
        }
    }
}
impl JavaKeyEncode for String {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        self.as_str().encodeKey(out)
    }
}
impl JavaKeyEncode for [u16] {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        out.push(b'S');
        out.extend_from_slice(&(self.len() as u32).to_be_bytes());
        for u in self {
            out.extend_from_slice(&u.to_be_bytes());
        }
    }
}
// B4J addition: a J1 string is logged like any other String key.
impl JavaKeyEncode for crate::java::lang::j_str::JStr {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        self.as_units().encodeKey(out)
    }
}
impl JavaKeyEncode for i32 {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        out.push(b'I');
        out.extend_from_slice(&self.to_be_bytes());
    }
}
impl JavaKeyEncode for i64 {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        out.push(b'J');
        out.extend_from_slice(&self.to_be_bytes());
    }
}
impl JavaKeyEncode for f64 {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        out.push(b'D');
        out.extend_from_slice(&self.to_bits().to_be_bytes());
    }
}
impl JavaKeyEncode for f32 {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        out.push(b'F');
        out.extend_from_slice(&self.to_bits().to_be_bytes());
    }
}
impl JavaKeyEncode for bool {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        out.push(b'Z');
        out.push(*self as u8);
    }
}
impl JavaKeyEncode for u16 {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        out.push(b'C');
        out.extend_from_slice(&self.to_be_bytes());
    }
}
impl<T: JavaKeyEncode + ?Sized> JavaKeyEncode for &T {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        (**self).encodeKey(out)
    }
}
impl<T: JavaKeyEncode + ?Sized> JavaKeyEncode for Box<T> {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        (**self).encodeKey(out)
    }
}
impl<T: JavaKeyEncode> JavaKeyEncode for Option<T> {
    fn encodeKey(&self, out: &mut Vec<u8>) {
        match self {
            Some(v) => v.encodeKey(out),
            None => out.push(b'N'),
        }
    }
}
impl<T> JavaKeyEncode for crate::java::lang::object::WithHash<T>
where
    T: Copy + Into<u64>,
{
    /// A stand-in with the same hash; the value (converted to u64) is its identity.
    fn encodeKey(&self, out: &mut Vec<u8>) {
        out.push(b'H');
        out.extend_from_slice(&self.hash.to_be_bytes());
        let id: u64 = self.value.into();
        out.extend_from_slice(&id.to_be_bytes());
    }
}

/// Encoder function for any [`JavaKeyEncode`] key type.
pub fn encoderFor<K: JavaKeyEncode>() -> KeyEncoder<K> {
    |k: &K, out: &mut Vec<u8>| k.encodeKey(out)
}

/// What a lookup found.
struct Found {
    bucket: usize,
    prev: u32,
    node: u32,
    /// Nodes in the bucket before any insertion (full count when not found).
    count: usize,
}

/// The hash-table core: `java.util.HashMap` semantics, with linked order kept for the linked
/// variants. Use [`HashMap`], [`super::hash_set::HashSet`], [`super::linked_hash_map::LinkedHashMap`].
pub struct HashMap<K, V> {
    table: Vec<u32>,
    nodes: Vec<Option<Node<K, V>>>,
    free: Vec<u32>,
    size: usize,
    threshold: i32,
    loadFactor: f32,
    head: u32,
    tail: u32,
    pub(crate) order: LinkOrder,
    fallback: bool,
    treeifyEvents: u64,
    log: Option<OpLog<K>>,
    pub(crate) removeEldest: Option<RemoveEldest<K, V>>,
}

impl<K, V> Default for HashMap<K, V> {
    fn default() -> Self {
        Self::new()
    }
}

impl<K, V> HashMap<K, V> {
    /// `HashMap()`.
    pub fn new() -> Self {
        Self::raw(0, DEFAULT_LOAD_FACTOR)
    }

    fn raw(threshold: i32, loadFactor: f32) -> Self {
        HashMap {
            table: Vec::new(),
            nodes: Vec::new(),
            free: Vec::new(),
            size: 0,
            threshold,
            loadFactor,
            head: NIL,
            tail: NIL,
            order: LinkOrder::Hash,
            fallback: false,
            treeifyEvents: 0,
            log: None,
            removeEldest: None,
        }
    }

    /// `HashMap(int initialCapacity)`.
    pub fn withCapacity(initialCapacity: i32) -> Result<Self, IllegalArgumentException> {
        Self::withCapacityAndLoadFactor(initialCapacity, DEFAULT_LOAD_FACTOR)
    }

    /// `HashMap(int initialCapacity, float loadFactor)`.
    pub fn withCapacityAndLoadFactor(
        initialCapacity: i32,
        loadFactor: f32,
    ) -> Result<Self, IllegalArgumentException> {
        if initialCapacity < 0 {
            return Err(IllegalArgumentException::InitialCapacity(initialCapacity));
        }
        let c = initialCapacity.min(MAXIMUM_CAPACITY);
        if loadFactor <= 0.0 || loadFactor.is_nan() {
            return Err(IllegalArgumentException::LoadFactor(loadFactor));
        }
        Ok(Self::raw(tableSizeFor(c), loadFactor))
    }

    /// Start recording the fallback [`OpLog`]. Call right after construction: a log started later
    /// is marked incomplete.
    pub fn enableOpLog(&mut self, encoder: KeyEncoder<K>) {
        let mut log = OpLog::new(encoder);
        if self.size > 0 || !self.table.is_empty() {
            log.complete = false;
        }
        // The constructor op: reconstruct it from the pending state.
        if self.loadFactor == DEFAULT_LOAD_FACTOR && self.threshold == 0 {
            log.op(0x01);
        } else if self.threshold == 0 {
            // Only clone() produces "no pending length" with another load factor.
            log.op(0x05);
            log.bytes
                .extend_from_slice(&self.loadFactor.to_bits().to_be_bytes());
            log.bytes.push(0x00);
            log.bytes.extend_from_slice(&0u32.to_be_bytes());
        } else {
            log.op(0x03);
            log.bytes.extend_from_slice(&self.threshold.to_be_bytes());
            log.bytes
                .extend_from_slice(&self.loadFactor.to_bits().to_be_bytes());
        }
        self.log = Some(log);
    }

    pub fn opLog(&self) -> Option<&OpLog<K>> {
        self.log.as_ref()
    }

    /// True once an insertion created (in the JVM) a tree bin, whose order this model does not
    /// reproduce; reset by `clear()`. Always false for linked maps, whose order is unaffected.
    pub fn needsJvmFallback(&self) -> bool {
        self.fallback && self.order == LinkOrder::Hash
    }

    /// Number of insertions that would create a tree bin (statistics).
    pub fn treeifyEvents(&self) -> u64 {
        self.treeifyEvents
    }

    /// `size()`.
    pub fn size(&self) -> usize {
        self.size
    }

    /// `isEmpty()`.
    pub fn isEmpty(&self) -> bool {
        self.size == 0
    }

    pub fn loadFactor(&self) -> f32 {
        self.loadFactor
    }

    /// The bucket-array length as the serialized form reports it (pending length when the table is
    /// not allocated: the requested capacity, or 16).
    pub fn capacity(&self) -> usize {
        if !self.table.is_empty() {
            self.table.len()
        } else if self.threshold > 0 {
            self.threshold as usize
        } else {
            DEFAULT_INITIAL_CAPACITY as usize
        }
    }

    pub fn threshold(&self) -> i32 {
        self.threshold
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
            newThr = f2i(DEFAULT_LOAD_FACTOR * DEFAULT_INITIAL_CAPACITY as f32);
        }
        if newThr == 0 {
            let ft = newCap as f32 * self.loadFactor;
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

    /// A bucket got a tree-bin request (`treeifyBin`): double a small table, else flag.
    fn treeifyBin(&mut self) {
        if self.table.len() < MIN_TREEIFY_CAPACITY {
            self.resize();
        } else {
            self.treeifyEvents += 1;
            self.fallback = true;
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

    /// `afterNodeAccess`: in access order, move the node to the end.
    fn access(&mut self, i: u32) {
        if self.order == LinkOrder::Access && self.tail != i {
            self.unlink_order(i);
            self.link_last(i);
        }
    }

    /// `afterNodeInsertion(evict)`: let a linked map drop its eldest entry.
    fn afterInsertion(&mut self, evict: bool)
    where
        K: JavaHash + JavaEq,
    {
        if !evict || self.head == NIL {
            return;
        }
        let first = self.head;
        let size = self.size;
        let remove = match self.removeEldest.as_mut() {
            Some(f) => match &self.nodes[first as usize] {
                Some(n) => f(&n.key, &n.value, size),
                None => false,
            },
            None => false,
        };
        if remove {
            self.removeNodeAt(first);
        }
    }

    /// Remove a node known to be present, logging it as `remove(key)`.
    #[allow(clippy::collapsible_if)] // imported code kept as verified; see status/B4J.md
    fn removeNodeAt(&mut self, i: u32)
    where
        K: JavaHash + JavaEq,
    {
        let hash = self.node(i).hash;
        let b = spread(hash) as usize & (self.table.len() - 1);
        let mut prev = NIL;
        let mut e = self.table[b];
        while e != NIL && e != i {
            prev = e;
            e = self.node(e).next;
        }
        if e == NIL {
            return;
        }
        let f = Found {
            bucket: b,
            prev,
            node: i,
            count: 0,
        };
        if let Some(log) = self.log.as_mut() {
            if let Some(n) = &self.nodes[i as usize] {
                log.op_key(0x14, &n.key);
            }
        }
        self.unlinkFound(&f);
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
    pub fn iter(&self) -> Iter<'_, K, V> {
        let (bucket, cur) = match self.order {
            LinkOrder::Hash => (0, NIL),
            _ => (usize::MAX, self.head),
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

    /// `keySet()` iteration.
    pub fn keySet(&self) -> impl Iterator<Item = &K> + '_ {
        self.iter().map(|(k, _)| k)
    }

    /// `values()` iteration.
    pub fn values(&self) -> impl Iterator<Item = &V> + '_ {
        self.iter().map(|(_, v)| v)
    }

    /// `entrySet()` iteration.
    pub fn entrySet(&self) -> Iter<'_, K, V> {
        self.iter()
    }

    fn order_indices(&self) -> Vec<u32> {
        let mut out = Vec::with_capacity(self.size);
        match self.order {
            LinkOrder::Hash => {
                for &h in &self.table {
                    let mut e = h;
                    while e != NIL {
                        out.push(e);
                        e = self.node(e).next;
                    }
                }
            }
            _ => {
                let mut e = self.head;
                while e != NIL {
                    out.push(e);
                    e = self.node(e).after;
                }
            }
        }
        out
    }
}

impl<K: JavaHash + JavaEq, V> HashMap<K, V> {
    /// `get(key)`. (No access-order effect; `LinkedHashMap.get` adds it.)
    pub fn get<Q>(&self, key: &Q) -> Option<&V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        match self.find(key.java_hash(), key) {
            Some(f) if f.node != NIL => Some(&self.node(f.node).value),
            _ => None,
        }
    }

    /// Mutable `get`, without access-order effect.
    pub fn getMut<Q>(&mut self, key: &Q) -> Option<&mut V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        match self.find(key.java_hash(), key) {
            Some(f) if f.node != NIL => Some(&mut self.node_mut(f.node).value),
            _ => None,
        }
    }

    /// Lookup with the access-order effect of `get` (linked maps).
    pub(crate) fn getAccess<Q>(&mut self, key: &Q) -> Option<&mut V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        match self.find(key.java_hash(), key) {
            Some(f) if f.node != NIL => {
                self.access(f.node);
                Some(&mut self.node_mut(f.node).value)
            }
            _ => None,
        }
    }

    /// `containsKey(key)`.
    pub fn containsKey<Q>(&self, key: &Q) -> bool
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        matches!(self.find(key.java_hash(), key), Some(f) if f.node != NIL)
    }

    /// `putVal`: returns the previous value, or `Err(value)`-like semantics via `onlyIfAbsent`.
    fn putVal(&mut self, key: K, value: V, onlyIfAbsent: bool, evict: bool) -> PutResult<V> {
        let hash = key.java_hash();
        if self.table.is_empty() {
            self.resize();
        }
        let f = match self.find(hash, &key) {
            Some(f) => f,
            None => unreachable!("table allocated above"),
        };
        if f.node != NIL {
            let i = f.node;
            let r = if onlyIfAbsent {
                PutResult::Kept(value)
            } else {
                PutResult::Replaced(std::mem::replace(&mut self.node_mut(i).value, value))
            };
            self.access(i);
            return r;
        }
        if let Some(log) = self.log.as_mut() {
            log.op_key(0x10, &key);
        }
        self.insertTail(&f, hash, key, value);
        if f.count >= TREEIFY_EXISTING_PUT {
            self.treeifyBin();
        }
        self.size += 1;
        if self.size as i64 > self.threshold as i64 {
            self.resize();
        }
        self.afterInsertion(evict);
        PutResult::Inserted
    }

    /// `put(key, value)`: returns the previous value.
    pub fn put(&mut self, key: K, value: V) -> Option<V> {
        match self.putVal(key, value, false, true) {
            PutResult::Replaced(old) => Some(old),
            _ => None,
        }
    }

    /// `putIfAbsent(key, value)`: returns true if it inserted (Java returns the existing value,
    /// which is then `get(key)`). Values are never null in this model.
    pub fn putIfAbsent(&mut self, key: K, value: V) -> bool {
        matches!(self.putVal(key, value, true, true), PutResult::Inserted)
    }

    /// Pre-step of `computeIfAbsent`, `compute` and `merge`.
    fn computePrep(&mut self) {
        if self.table.is_empty() || (self.size as i64) > self.threshold as i64 {
            self.resize();
        }
    }

    fn computeInsert(&mut self, f: &Found, hash: i32, key: K, value: V) -> u32 {
        if let Some(log) = self.log.as_mut() {
            log.op_key(0x11, &key);
        }
        let i = self.insertHead(f, hash, key, value);
        if f.count >= TREEIFY_EXISTING_COMPUTE {
            self.treeifyBin();
        }
        self.size += 1;
        i
    }

    fn logKey(&mut self, code: u8, key: &K) {
        if let Some(log) = self.log.as_mut() {
            log.op_key(code, key);
        }
    }

    /// `computeIfAbsent(key, f)`; `f` returning `None` is a `null` result. Returns the value now
    /// mapped, if any.
    pub fn computeIfAbsent(&mut self, key: K, f: impl FnOnce(&K) -> Option<V>) -> Option<&mut V> {
        let hash = key.java_hash();
        self.computePrep();
        let found = match self.find(hash, &key) {
            Some(x) => x,
            None => unreachable!("table allocated above"),
        };
        if found.node != NIL {
            self.logKey(0x12, &key);
            self.access(found.node);
            return Some(&mut self.node_mut(found.node).value);
        }
        match f(&key) {
            None => {
                self.logKey(0x12, &key);
                None
            }
            Some(v) => {
                let i = self.computeInsert(&found, hash, key, v);
                self.afterInsertion(true);
                self.valueIfPresent(i)
            }
        }
    }

    fn valueIfPresent(&mut self, i: u32) -> Option<&mut V> {
        match &mut self.nodes[i as usize] {
            Some(n) => Some(&mut n.value),
            None => None,
        }
    }

    /// `computeIfPresent(key, f)`.
    #[allow(clippy::collapsible_if)] // imported code kept as verified; see status/B4J.md
    pub fn computeIfPresent<Q>(
        &mut self,
        key: &Q,
        f: impl FnOnce(&K, &V) -> Option<V>,
    ) -> Option<&mut V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        let found = self.find(key.java_hash(), key)?;
        if found.node == NIL {
            return None;
        }
        let i = found.node;
        let nv = {
            let n = self.node(i);
            f(&n.key, &n.value)
        };
        match nv {
            Some(v) => {
                self.node_mut(i).value = v;
                self.access(i);
                Some(&mut self.node_mut(i).value)
            }
            None => {
                if let Some(log) = self.log.as_mut() {
                    if let Some(n) = &self.nodes[i as usize] {
                        log.op_key(0x14, &n.key);
                    }
                }
                self.unlinkFound(&found);
                None
            }
        }
    }

    /// `compute(key, f)`; `f` gets the current value if any.
    pub fn compute(
        &mut self,
        key: K,
        f: impl FnOnce(&K, Option<&V>) -> Option<V>,
    ) -> Option<&mut V> {
        let hash = key.java_hash();
        self.computePrep();
        let found = match self.find(hash, &key) {
            Some(x) => x,
            None => unreachable!("table allocated above"),
        };
        if found.node != NIL {
            let i = found.node;
            let nv = f(&key, Some(&self.node(i).value));
            return match nv {
                Some(v) => {
                    self.logKey(0x12, &key);
                    self.node_mut(i).value = v;
                    self.access(i);
                    Some(&mut self.node_mut(i).value)
                }
                None => {
                    self.logKey(0x13, &key);
                    self.unlinkFound(&found);
                    None
                }
            };
        }
        match f(&key, None) {
            None => {
                self.logKey(0x12, &key);
                None
            }
            Some(v) => {
                let i = self.computeInsert(&found, hash, key, v);
                self.afterInsertion(true);
                self.valueIfPresent(i)
            }
        }
    }

    /// `merge(key, value, f)`; `f(old, value)` returning `None` removes the key.
    pub fn merge(
        &mut self,
        key: K,
        value: V,
        f: impl FnOnce(&V, V) -> Option<V>,
    ) -> Option<&mut V> {
        let hash = key.java_hash();
        self.computePrep();
        let found = match self.find(hash, &key) {
            Some(x) => x,
            None => unreachable!("table allocated above"),
        };
        if found.node != NIL {
            let i = found.node;
            let nv = f(&self.node(i).value, value);
            return match nv {
                Some(v) => {
                    self.logKey(0x12, &key);
                    self.node_mut(i).value = v;
                    self.access(i);
                    Some(&mut self.node_mut(i).value)
                }
                None => {
                    self.logKey(0x13, &key);
                    self.unlinkFound(&found);
                    None
                }
            };
        }
        let i = self.computeInsert(&found, hash, key, value);
        self.afterInsertion(true);
        self.valueIfPresent(i)
    }

    /// `replace(key, value)`: returns the old value if the key was present.
    pub fn replace<Q>(&mut self, key: &Q, value: V) -> Option<V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        let f = self.find(key.java_hash(), key)?;
        if f.node == NIL {
            return None;
        }
        let old = std::mem::replace(&mut self.node_mut(f.node).value, value);
        self.access(f.node);
        Some(old)
    }

    /// `remove(key)`: returns the removed entry.
    #[allow(clippy::collapsible_if)] // imported code kept as verified; see status/B4J.md
    pub fn removeEntry<Q>(&mut self, key: &Q) -> Option<(K, V)>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        let f = self.find(key.java_hash(), key)?;
        if f.node == NIL {
            return None;
        }
        if let Some(log) = self.log.as_mut() {
            if let Some(n) = &self.nodes[f.node as usize] {
                log.op_key(0x14, &n.key);
            }
        }
        Some(self.unlinkFound(&f))
    }

    /// `remove(key)`: returns the removed value.
    pub fn remove<Q>(&mut self, key: &Q) -> Option<V>
    where
        K: Borrow<Q>,
        Q: JavaHash + JavaEq + ?Sized,
    {
        self.removeEntry(key).map(|(_, v)| v)
    }

    /// `entrySet().removeIf(pred)` (or iterator removal): removes, in iteration order, every entry
    /// for which `pred` is true. Returns the number removed. Logged as one iterator-removal op,
    /// because iterator removal and `remove(key)` differ inside tree bins.
    pub fn removeIf(&mut self, mut pred: impl FnMut(&K, &V) -> bool) -> usize {
        let order = self.order_indices();
        let mut hits = Vec::new();
        for i in order {
            let n = self.node(i);
            if pred(&n.key, &n.value) {
                hits.push(i);
            }
        }
        if hits.is_empty() {
            return 0;
        }
        if let Some(log) = self.log.as_mut() {
            log.bytes.push(0x17);
            log.bytes
                .extend_from_slice(&(hits.len() as u32).to_be_bytes());
            for &i in &hits {
                if let Some(n) = &self.nodes[i as usize] {
                    (log.encoder)(&n.key, &mut log.bytes);
                }
            }
        }
        let saved = self.log.take();
        for &i in &hits {
            self.removeNodeAt(i);
        }
        self.log = saved;
        hits.len()
    }

    /// Keep only entries for which `keep` is true (`removeIf(!keep)`).
    pub fn retain(&mut self, mut keep: impl FnMut(&K, &V) -> bool) -> usize {
        self.removeIf(|k, v| !keep(k, v))
    }

    /// `clear()`: keeps the table length.
    pub fn clear(&mut self) {
        if let Some(log) = self.log.as_mut() {
            log.op(0x16);
        }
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
        // Every bin is empty again, so no tree bin is left.
        self.fallback = false;
    }

    /// `putMapEntries` presizing for a source of `s` entries.
    fn presize(&mut self, s: usize) {
        if s == 0 {
            return;
        }
        if self.table.is_empty() {
            let ft = s as f32 / self.loadFactor + 1.0f32;
            let t = if ft < MAXIMUM_CAPACITY as f32 {
                f2i(ft)
            } else {
                MAXIMUM_CAPACITY
            };
            if t > self.threshold {
                self.threshold = tableSizeFor(t);
            }
        } else {
            while s as i64 > self.threshold as i64 && self.table.len() < MAXIMUM_CAPACITY as usize {
                self.resize();
            }
        }
    }

    /// `putAll(m)` from any source whose iteration order is exactly `entries`' order, with
    /// `entries.len()` as `m.size()` (e.g. a `List`-backed or linked map, or a `TreeMap`).
    pub fn putAllOrdered<I>(&mut self, entries: I)
    where
        I: IntoIterator<Item = (K, V)>,
        I::IntoIter: ExactSizeIterator,
    {
        let it = entries.into_iter();
        self.putAllInner(it, None, true)
    }

    #[allow(clippy::collapsible_if)] // imported code kept as verified; see status/B4J.md
    fn putAllInner<I: ExactSizeIterator<Item = (K, V)>>(
        &mut self,
        it: I,
        nested: Option<(&[u8], bool)>,
        evict: bool,
    ) {
        let s = it.len();
        // Log the putAll as one op: its presizing depends on s.
        let mut savedLog = None;
        if let Some(log) = self.log.as_mut() {
            log.op(0x15);
            match nested {
                Some((bytes, complete)) => {
                    log.bytes.push(0x01);
                    log.bytes
                        .extend_from_slice(&(bytes.len() as u32).to_be_bytes());
                    log.bytes.extend_from_slice(bytes);
                    log.complete &= complete;
                }
                None => {
                    log.bytes.push(0x00);
                    log.bytes.extend_from_slice(&(s as u32).to_be_bytes());
                }
            }
            savedLog = self.log.take();
        }
        self.presize(s);
        let mut keyBytes = Vec::new();
        for (k, v) in it {
            if let Some(log) = savedLog.as_ref() {
                if nested.is_none() {
                    (log.encoder)(&k, &mut keyBytes);
                }
            }
            self.putVal(k, v, false, evict);
        }
        if let Some(mut log) = savedLog {
            log.bytes.extend_from_slice(&keyBytes);
            self.log = Some(log);
        }
    }

    /// `putAll(m)` from another map of this model. If `m` needs the JVM fallback, so does this map
    /// (its order is unknown), and the log embeds `m`'s log.
    pub fn putAll(&mut self, m: &HashMap<K, V>)
    where
        K: Clone,
        V: Clone,
    {
        let entries: Vec<(K, V)> = m.iter().map(|(k, v)| (k.clone(), v.clone())).collect();
        if m.needsJvmFallback() {
            self.fallback = true;
            let (bytes, complete) = match m.log.as_ref() {
                Some(l) => (l.bytes.clone(), l.complete),
                None => (Vec::new(), false),
            };
            self.putAllInner(entries.into_iter(), Some((&bytes, complete)), true);
        } else {
            self.putAllInner(entries.into_iter(), None, true);
        }
    }

    /// `HashMap(Map m)` from a source whose iteration order is `entries`' order.
    pub fn fromOrdered<I>(entries: I) -> Self
    where
        I: IntoIterator<Item = (K, V)>,
        I::IntoIter: ExactSizeIterator,
    {
        let mut m = Self::new();
        m.putAllInner(entries.into_iter(), None, false);
        m
    }

    fn copyLike(src: &HashMap<K, V>, loadFactor: f32, cloneOp: bool) -> Self
    where
        K: Clone,
        V: Clone,
    {
        let mut m = Self::raw(0, loadFactor);
        m.order = src.order;
        let entries: Vec<(K, V)> = src.iter().map(|(k, v)| (k.clone(), v.clone())).collect();
        let nested = src.needsJvmFallback();
        if let Some(sl) = src.log.as_ref() {
            let mut log = OpLog::new(sl.encoder);
            if cloneOp {
                log.op(0x05);
                log.bytes
                    .extend_from_slice(&loadFactor.to_bits().to_be_bytes());
            } else {
                log.op(0x04);
            }
            if nested {
                log.bytes.push(0x01);
                log.bytes
                    .extend_from_slice(&(sl.bytes.len() as u32).to_be_bytes());
                log.bytes.extend_from_slice(&sl.bytes);
                log.complete = sl.complete;
            } else {
                log.bytes.push(0x00);
                log.bytes
                    .extend_from_slice(&(entries.len() as u32).to_be_bytes());
                for (k, _) in &entries {
                    (sl.encoder)(k, &mut log.bytes);
                }
            }
            m.log = Some(log);
        }
        let saved = m.log.take();
        m.presize(entries.len());
        for (k, v) in entries {
            m.putVal(k, v, false, false);
        }
        m.log = saved;
        m.fallback |= nested;
        m
    }

    /// `new HashMap<>(m)`: default load factor, presized from `m.size()`, entries in `m`'s order.
    pub fn fromMap(src: &HashMap<K, V>) -> Self
    where
        K: Clone,
        V: Clone,
    {
        let mut m = Self::copyLike(src, DEFAULT_LOAD_FACTOR, false);
        m.order = LinkOrder::Hash;
        m
    }

    /// `clone()`: same load factor, presized from the size (not the source's table length).
    pub fn javaClone(&self) -> Self
    where
        K: Clone,
        V: Clone,
    {
        Self::copyLike(self, self.loadFactor, true)
    }
}

enum PutResult<V> {
    Inserted,
    Replaced(V),
    Kept(V),
}

/// Iterator in the JVM's order.
pub struct Iter<'a, K, V> {
    map: &'a HashMap<K, V>,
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

impl<'a, K, V> IntoIterator for &'a HashMap<K, V> {
    type Item = (&'a K, &'a V);
    type IntoIter = Iter<'a, K, V>;
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}
