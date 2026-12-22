//! Iteration order for insertion-only JDK 17 maps.
//!
//! The bucket split, root promotion and red-black insertion logic is adapted
//! from this repository's `crates/core/src/picard/util/graph_utils.rs`
//! (`map_order`). This variant models both put and computeIfAbsent, including
//! calls on existing keys. No JVM object identity is manufactured.

use crate::java::lang::{object::JavaHash, throwable::JdkUnsupported};
use std::{cmp::Ordering, collections::HashMap, hash::Hash};

/// Rust equality must agree with Java key equality. The native hash table is
/// used only for lookup. Iteration derives entirely from Java hash codes
/// and the recorded insertion sequence.
#[derive(Debug)]
pub struct InsertionMap<K, V> {
    lookup: HashMap<K, usize>,
    entries: Vec<Entry<K, V>>,
}

#[derive(Debug)]
struct Entry<K, V> {
    key: K,
    value: V,
    hash: i32,
    compute: bool,
    check_after: bool,
}

impl<K, V> Default for InsertionMap<K, V> {
    fn default() -> Self {
        Self {
            lookup: HashMap::new(),
            entries: Vec::new(),
        }
    }
}

impl<K: JavaHash + Eq + Hash + Clone, V> InsertionMap<K, V> {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn get(&self, key: &K) -> Option<&V> {
        self.lookup.get(key).map(|&id| &self.entries[id].value)
    }

    pub fn put(&mut self, key: K, value: V) {
        if let Some(&id) = self.lookup.get(&key) {
            self.entries[id].value = value;
        } else {
            self.insert(key, value, false);
        }
    }

    /// Java computeIfAbsent for a non-null constructor result.
    pub fn get_or_insert_with(&mut self, key: K, make: impl FnOnce() -> V) -> &mut V {
        // Compute checks size *before* looking up the key, even on a hit.
        // No intervening call without an insertion can change table size
        // except this check, so one bit per insertion suffices for replay.
        if let Some(last) = self.entries.last_mut() {
            last.check_after = true;
        }
        let id = match self.lookup.get(&key) {
            Some(&id) => id,
            None => self.insert(key, make(), true),
        };
        &mut self.entries[id].value
    }

    fn insert(&mut self, key: K, value: V, compute: bool) -> usize {
        let id = self.entries.len();
        let h = key.java_hash() as u32;
        self.lookup.insert(key.clone(), id);
        self.entries.push(Entry {
            key,
            value,
            hash: (h ^ (h >> 16)) as i32,
            compute,
            check_after: !compute,
        });
        id
    }

    /// Supply Java comparison only for distinct equal-hash keys encountered
    /// in a tree. Return None for non-comparable keys. A tie between distinct
    /// keys would require Java identity and therefore fails explicitly.
    pub fn ordered(
        &self,
        tie: impl Fn(&K, &K) -> Option<Ordering>,
    ) -> Result<Vec<(&K, &V)>, JdkUnsupported> {
        self.order_by(|a, b| tie(&self.entries[a].key, &self.entries[b].key))
    }

    /// Use insertion indices for non-comparable keys with equal hashes in
    /// tree bins. This makes their iteration reproducible natively, though
    /// those ties can yield a different order in each JVM traversal.
    pub fn ordered_by_insertion_identity(&self) -> Result<Vec<(&K, &V)>, JdkUnsupported> {
        self.order_by(|a, b| Some(a.cmp(&b)))
    }

    fn order_by(
        &self,
        tie: impl Fn(usize, usize) -> Option<Ordering>,
    ) -> Result<Vec<(&K, &V)>, JdkUnsupported> {
        let compare = |a: usize, b: usize| {
            let left = &self.entries[a];
            let right = &self.entries[b];
            match left.hash.cmp(&right.hash) {
                Ordering::Equal => tie(a, b)
                    .filter(|o| *o != Ordering::Equal)
                    .ok_or_else(|| JdkUnsupported::Treeify.raise()),
                ord => Ok(ord),
            }
        };
        let mut bins = Vec::new();
        bins.resize_with(16, Bin::default);
        for (i, entry) in self.entries.iter().enumerate() {
            let n = bins.len();
            let bin = &mut bins[entry.hash as usize & (n - 1)];
            let mut grow = false;
            if bin.tree.is_some() {
                bin.add_to_tree(i, &compare)?;
            } else {
                if entry.compute {
                    bin.order.insert(0, i);
                } else {
                    bin.order.push(i);
                }
                let tree_threshold = if entry.compute { 8 } else { 9 };
                if bin.order.len() >= tree_threshold {
                    if n < 64 {
                        grow = true;
                    } else {
                        bin.build_tree(&compare)?;
                    }
                }
            }
            if n < 1 << 30 && (grow || (entry.check_after && i + 1 > n / 4 * 3)) {
                let mut next = Vec::new();
                next.resize_with(2 * n, Bin::default);
                for (slot, bucket) in bins.into_iter().enumerate() {
                    let Some(&first) = bucket.order.first() else {
                        continue;
                    };
                    let bit = |k: usize| (self.entries[k].hash as usize) & n;
                    let side = bit(first);
                    if bucket.order.iter().all(|&k| bit(k) == side) {
                        next[slot + side] = bucket;
                        continue;
                    }
                    for k in bucket.order {
                        next[slot + bit(k)].order.push(k);
                    }
                    // A tree split keeps the linked order. Only sides with
                    // more than six entries are rebuilt as trees.
                    if bucket.tree.is_some() {
                        for j in [slot, slot + n] {
                            if next[j].order.len() > 6 {
                                next[j].build_tree(&compare)?;
                            }
                        }
                    }
                }
                bins = next;
            }
        }
        let mut ordered = Vec::with_capacity(self.entries.len());
        for i in bins.into_iter().flat_map(|b| b.order) {
            let entry = &self.entries[i];
            ordered.push((&entry.key, &entry.value));
        }
        Ok(ordered)
    }
}

#[derive(Default)]
struct Bin {
    order: Vec<usize>,
    tree: Option<Box<Tree>>,
}

impl Bin {
    fn promote_root(&mut self) {
        if let Some(tree) = &self.tree {
            let root = tree.links[tree.root].node;
            if let Some(at) = self.order.iter().position(|&n| n == root) {
                self.order[..=at].rotate_right(1);
            }
        }
    }

    fn build_tree(
        &mut self,
        compare: &impl Fn(usize, usize) -> Result<Ordering, JdkUnsupported>,
    ) -> Result<(), JdkUnsupported> {
        let mut tree = Tree {
            root: 0,
            links: vec![Link {
                node: self.order[0],
                parent: None,
                children: [None; 2],
                red: false,
            }],
        };
        for &node in &self.order[1..] {
            tree.insert(node, compare)?;
        }
        self.tree = Some(Box::new(tree));
        self.promote_root();
        Ok(())
    }

    fn add_to_tree(
        &mut self,
        node: usize,
        compare: &impl Fn(usize, usize) -> Result<Ordering, JdkUnsupported>,
    ) -> Result<(), JdkUnsupported> {
        if let Some(tree) = &mut self.tree {
            // In a tree bin a new key enters the iteration chain immediately
            // after its search parent, then the balanced root moves to front.
            let parent = tree.insert(node, compare)?;
            let at = self
                .order
                .iter()
                .position(|&n| n == parent)
                .map_or(self.order.len(), |i| i + 1);
            self.order.insert(at, node);
            self.promote_root();
        }
        Ok(())
    }
}

// Branch indices are local to this bucket. Only Link::node indexes the map entries.
struct Tree {
    root: usize,
    links: Vec<Link>,
}

struct Link {
    node: usize,
    parent: Option<usize>,
    children: [Option<usize>; 2],
    red: bool,
}

impl Tree {
    fn insert(
        &mut self,
        node: usize,
        compare: &impl Fn(usize, usize) -> Result<Ordering, JdkUnsupported>,
    ) -> Result<usize, JdkUnsupported> {
        let mut parent = self.root;
        loop {
            let side = usize::from(compare(node, self.links[parent].node)?.is_gt());
            if let Some(child) = self.links[parent].children[side] {
                parent = child;
            } else {
                let child = self.links.len();
                self.links.push(Link {
                    node,
                    parent: Some(parent),
                    children: [None; 2],
                    red: true,
                });
                self.links[parent].children[side] = Some(child);
                self.rebalance(child);
                return Ok(self.links[parent].node);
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

#[cfg(test)]
mod tests {
    use super::*;

    fn integers(map: &InsertionMap<i32, i32>) -> Vec<i32> {
        map.ordered(|a, b| Some(a.cmp(b)))
            .unwrap()
            .into_iter()
            .map(|(&k, _)| k)
            .collect()
    }

    #[test]
    fn duplicate_compute_grows_before_lookup_and_preserves_value() {
        let mut map = InsertionMap::new();
        for n in [0, 16, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11] {
            map.get_or_insert_with(n, || n);
        }
        assert_eq!(integers(&map), [16, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]);
        map.put(16, 81);
        assert_eq!(integers(&map)[0], 16);
        *map.get_or_insert_with(16, || panic!("duplicate must not call supplier")) += 1;
        assert_eq!(map.get(&16), Some(&82));
        assert_eq!(integers(&map), [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 16]);
    }

    #[test]
    fn mixed_calls_keep_first_node_and_change_values_in_place() {
        let mut map = InsertionMap::new();
        assert!(integers(&map).is_empty());
        map.put(32, 1);
        map.get_or_insert_with(48, || 2);
        map.put(16, 3);
        map.put(32, 4);
        assert_eq!(integers(&map), [48, 32, 16]);
        assert_eq!(map.get(&32), Some(&4));
        assert_eq!(map.get(&0), None);
    }

    #[test]
    fn distinct_full_hashes_never_require_a_tie_break() {
        let mut map = InsertionMap::new();
        for i in 0..11 {
            map.put(i * 64, i);
        }
        let order = map
            .ordered(|_, _| panic!("different spread hashes"))
            .unwrap();
        let values: Vec<_> = order.into_iter().map(|(_, &v)| v).collect();
        assert_eq!(values, [3, 0, 1, 2, 4, 5, 6, 7, 8, 9, 10]);
    }

    #[test]
    fn compute_treeifies_on_eighth_put_on_ninth_at_capacity_sixty_four() {
        #[derive(Clone, Debug, Eq, Hash, PartialEq)]
        struct Key(i32);
        impl JavaHash for Key {
            fn java_hash(&self) -> i32 {
                self.0.min(63)
            }
        }
        for compute in [false, true] {
            let mut map = InsertionMap::new();
            for i in 0..25 {
                map.put(Key(i), i);
            }
            let count = if compute { 8 } else { 9 };
            for n in 0..count {
                assert!(map.ordered(|_, _| None).is_ok());
                if compute {
                    map.get_or_insert_with(Key(100 + n), || 100 + n);
                } else {
                    map.put(Key(100 + n), 100 + n);
                }
            }
            let native = map.ordered_by_insertion_identity().unwrap();
            assert_eq!(native.len(), 25 + count as usize);
            assert_eq!(native, map.ordered(|a, b| Some(a.0.cmp(&b.0))).unwrap());
            assert_eq!(map.ordered(|_, _| None), Err(JdkUnsupported::Treeify));
            assert_eq!(native, map.ordered_by_insertion_identity().unwrap());
        }
    }
}
