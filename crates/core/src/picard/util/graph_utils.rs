//! Port of `picard/util/GraphUtils.java` (owner: U-BASE).

use crate::helpers::lifecycle::err_println;
use rupicard_jdk::java::{
    lang::{j_str::JStr, object::JavaHash},
    util::hash_map::{JavaHashMap, JavaKey},
};
use std::{cmp::Ordering, sync::Once};

/// Each node and its cluster number, in the iteration order of stock's map.
pub type Clusters<'a, Node> = Vec<(&'a Node, i32)>;

/// An undirected graph and its connected components. `Node`'s `==` must be Java's `equals`: for a
/// floating-point node that is not Rust's `==` (NaN, -0.0). A null node is an `Option`'s `None`.
#[derive(Clone, Debug)]
pub struct Graph<Node> {
    nodes: Vec<Node>,
    neighbors: Vec<Vec<usize>>,
}

impl<Node> Default for Graph<Node> {
    fn default() -> Self {
        Graph {
            nodes: Vec::new(),
            neighbors: Vec::new(),
        }
    }
}

impl<Node: PartialEq> Graph<Node> {
    pub fn new() -> Self {
        Graph::default()
    }

    /// The nodes in the order in which they were added.
    pub fn get_nodes(&self) -> &[Node] {
        &self.nodes
    }

    /// For each node of [`get_nodes`](Graph::get_nodes) the number of its cluster: `cluster()`'s
    /// values. Two nodes have the same number if, and only if, they are connected. The number is
    /// the index of one of the cluster's nodes; which one follows from the order of the edges.
    pub fn cluster_of_each_node(&self) -> Vec<i32> {
        let mut cluster: Vec<usize> = (0..self.nodes.len()).collect();
        for (i, neighbors) in self.neighbors.iter().enumerate() {
            for &j in neighbors {
                join_nodes(&mut cluster, j, i);
            }
        }
        // A node may still point to its root through others.
        (0..self.nodes.len())
            .map(|n| find_rep_node(&mut cluster, n) as i32)
            .collect()
    }

    /// Directed: the private half of `add_edge`.
    fn add_neighbor(&mut self, from_node: usize, to_node: usize) {
        let neighbors = &mut self.neighbors[from_node];
        if !neighbors.contains(&to_node) {
            neighbors.push(to_node);
        }
    }

    /// Adds a node unless the graph has an equal one, and returns its index.
    pub fn add_node(&mut self, singleton: Node) -> i32 {
        self.index_of_or_add(singleton) as i32
    }

    fn index_of_or_add(&mut self, node: Node) -> usize {
        self.nodes
            .iter()
            .position(|n| *n == node)
            .unwrap_or_else(|| {
                self.nodes.push(node);
                self.neighbors.push(Vec::new());
                self.nodes.len() - 1
            })
    }

    /// Adds both nodes and an edge between them. Stock returns early when both are the same object
    /// and makes an equal but distinct pair its own neighbour; no method shows the difference.
    pub fn add_edge(&mut self, left: Node, right: Node) {
        let left = self.index_of_or_add(left);
        let right = self.index_of_or_add(right);
        if left != right {
            self.add_neighbor(left, right);
            self.add_neighbor(right, left);
        }
    }

    /// Return the exact component representatives in the traversal order of
    /// the map built by the sequential Java collector.
    pub fn cluster(&self) -> Clusters<'_, Node>
    where
        Node: GraphKey,
    {
        let components = self.cluster_of_each_node();
        map_order(&self.nodes)
            .into_iter()
            .map(|i| (&self.nodes[i], components[i]))
            .collect()
    }
}

/// Union-find: makes the root of `node_id2` the root of `node_id1`'s cluster.
pub(crate) fn join_nodes(grouping: &mut [usize], node_id1: usize, node_id2: usize) {
    let rep_node1 = find_rep_node(grouping, node_id1);
    let rep_node2 = find_rep_node(grouping, node_id2);
    if rep_node1 != rep_node2 {
        grouping[rep_node1] = rep_node2;
    }
}

/// Union-find with path compression: the root of `node_id`.
pub(crate) fn find_rep_node(grouping: &mut [usize], mut node_id: usize) -> usize {
    let mut representative = node_id;
    while representative != grouping[representative] {
        representative = grouping[representative];
    }
    while node_id != representative {
        node_id = std::mem::replace(&mut grouping[node_id], representative);
    }
    representative
}

/// The order of a component map can decide which optical duplicate survives.
/// Only these operations need the hash and comparison semantics of the key.
pub trait GraphKey: PartialEq {
    fn graph_hash(&self) -> i32;
    /// `compareTo`, which `HashMap` uses among many keys with equal hash codes; `Equal` for
    /// different keys of a class that is not `Comparable`.
    fn graph_compare(&self, other: &Self) -> Ordering;
}

impl GraphKey for i32 {
    fn graph_hash(&self) -> i32 {
        self.java_hash()
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        self.cmp(other)
    }
}

// OpticalDuplicateFinder numbers its nodes with nonnegative Java integers.
impl GraphKey for usize {
    fn graph_hash(&self) -> i32 {
        *self as i32
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        self.cmp(other)
    }
}

impl GraphKey for str {
    fn graph_hash(&self) -> i32 {
        self.java_hash()
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        self.encode_utf16().cmp(other.encode_utf16())
    }
}

impl GraphKey for String {
    fn graph_hash(&self) -> i32 {
        self.java_hash()
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        self.as_str().graph_compare(other.as_str())
    }
}

impl GraphKey for JStr {
    fn graph_hash(&self) -> i32 {
        self.java_hash()
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        self.as_units().cmp(other.as_units())
    }
}

impl<K: GraphKey + ?Sized> GraphKey for &K {
    fn graph_hash(&self) -> i32 {
        K::graph_hash(*self)
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        K::graph_compare(*self, *other)
    }
}

impl<K: GraphKey> GraphKey for Option<K> {
    fn graph_hash(&self) -> i32 {
        self.as_ref().map_or(0, GraphKey::graph_hash)
    }

    fn graph_compare(&self, other: &Self) -> Ordering {
        match (self, other) {
            (Some(a), Some(b)) => a.graph_compare(b),
            (None, None) => Ordering::Equal,
            (None, Some(_)) => Ordering::Less,
            (Some(_), None) => Ordering::Greater,
        }
    }
}

/// One of several distinct keys. The index stands for `equals`, since some callers have only the
/// hash codes of their objects.
struct Slot<'a, K>(usize, &'a K);
impl<K: GraphKey> JavaKey for Slot<'_, K> {
    fn hash_code(&self) -> i32 {
        self.1.graph_hash()
    }
    fn equals(&self, other: &Self) -> bool {
        self.0 == other.0
    }
    fn compare_to(&self, other: &Self) -> Option<Ordering> {
        Some(self.1.graph_compare(other.1))
    }
}

fn order<K: GraphKey>(map: &JavaHashMap<Slot<'_, K>, ()>) -> Vec<usize> {
    if !map.order_is_determined() {
        warn_undetermined_order();
    }
    map.iter().map(|(slot, _)| slot.0).collect()
}

/// Warn once per process when Picard uses object identity to break a tie.
pub(crate) fn warn_undetermined_order() {
    static ONCE: Once = Once::new();
    ONCE.call_once(|| {
        err_println!(
            "WARNING\tSome entries have equal hash codes and no natural order. Picard may order \
             them differently between runs."
        );
    });
}

/// The iteration order of a `HashMap` or `HashSet` after `put`, `putIfAbsent` or `add` of each of
/// these distinct keys.
pub(crate) fn map_order<K: GraphKey>(keys: &[K]) -> Vec<usize> {
    map_order_with_capacity(keys, 16)
}

/// [`map_order`] for a map or set that was created with an initial capacity.
pub(crate) fn map_order_with_capacity<K: GraphKey>(
    keys: &[K],
    initial_capacity: usize,
) -> Vec<usize> {
    let capacity = i32::try_from(initial_capacity).unwrap_or(i32::MAX);
    let mut map = JavaHashMap::with_initial_capacity(capacity).unwrap_or_default();
    for (i, key) in keys.iter().enumerate() {
        map.put(Slot(i, key), ());
    }
    order(&map)
}

/// An object of which only the hash code and, if its class is `Comparable`, the order are known.
struct Coded<'a, F> {
    index: usize,
    hash: i32,
    natural: &'a F,
}
impl<F: Fn(usize, usize) -> Ordering> JavaKey for Coded<'_, F> {
    fn hash_code(&self) -> i32 {
        self.hash
    }
    fn equals(&self, other: &Self) -> bool {
        self.index == other.index
    }
    fn compare_to(&self, other: &Self) -> Option<Ordering> {
        Some((self.natural)(self.index, other.index))
    }
}

/// The iteration order of the map of `Collectors.groupingBy`, which calls `computeIfAbsent` for
/// every element. `hashes`: the hash codes of the keys in the order of their first elements.
/// `events`: for each element the index of its key if the key is new, else None. `natural`:
/// `compareTo` of two keys, `Equal` if their class is not `Comparable`.
pub(crate) fn groups_order(
    hashes: &[i32],
    events: impl IntoIterator<Item = Option<usize>>,
    natural: impl Fn(usize, usize) -> Ordering,
) -> Vec<usize> {
    let key = |index: usize| Coded {
        index,
        hash: hashes[index],
        natural: &natural,
    };
    let mut map = JavaHashMap::new();
    for event in events {
        map.compute_if_absent(key(event.unwrap_or(0)), |_| ());
    }
    coded_order(&map)
}

/// The iteration order of a map or set after `put` or `add` of distinct objects.
pub(crate) fn objects_order(
    hashes: &[i32],
    natural: impl Fn(usize, usize) -> Ordering,
) -> Vec<usize> {
    let mut map = JavaHashMap::new();
    for (index, &hash) in hashes.iter().enumerate() {
        let natural = &natural;
        map.put(
            Coded {
                index,
                hash,
                natural,
            },
            (),
        );
    }
    coded_order(&map)
}

fn coded_order<F: Fn(usize, usize) -> Ordering>(map: &JavaHashMap<Coded<'_, F>, ()>) -> Vec<usize> {
    if !map.order_is_determined() {
        warn_undetermined_order();
    }
    map.iter().map(|(key, _)| key.index).collect()
}

/// [`groups_order`] for integers. `last_repeated`: elements of known groups followed the last
/// new one.
pub(crate) fn grouping_order(keys: &[i32], last_repeated: bool) -> Vec<usize> {
    let events = (0..keys.len())
        .map(Some)
        .chain(last_repeated.then_some(None));
    groups_order(keys, events, |i, j| keys[i].cmp(&keys[j]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_representatives_and_traversal_are_independent() {
        let mut graph = Graph::new();
        for n in [47, 64, -7, 0, 32, 3] {
            graph.add_node(n);
        }
        assert_eq!(graph.add_node(32), 4);
        graph.add_edge(47, 32);
        graph.add_edge(64, -7);
        graph.add_edge(64, 32);
        graph.add_edge(32, 64);
        graph.add_edge(47, 47);
        assert_eq!(graph.get_nodes(), &[47, 64, -7, 0, 32, 3]);
        assert_eq!(graph.cluster_of_each_node(), [1, 1, 1, 3, 1, 5]);
        let entries: Vec<_> = graph.cluster().into_iter().map(|(&n, c)| (n, c)).collect();
        assert_eq!(
            entries,
            [(64, 1), (0, 3), (32, 1), (3, 5), (-7, 1), (47, 1)]
        );
    }

    #[test]
    fn many_colliding_integers() {
        let mut graph = Graph::new();
        for i in 0..11 {
            graph.add_node(i * 64);
        }
        let order: Vec<_> = graph
            .cluster()
            .into_iter()
            .map(|(&n, c)| {
                assert_eq!(n, c * 64);
                c
            })
            .collect();
        assert_eq!(order, [3, 0, 1, 2, 4, 5, 6, 7, 8, 9, 10]);
    }

    #[test]
    fn string_keys_follow_utf16_and_null_is_a_distinct_node() {
        let mut graph = Graph::new();
        assert_eq!(graph.add_node(None), 0);
        assert_eq!(graph.add_node(Some(String::new())), 1);
        assert_eq!(graph.add_node(None), 0);
        graph.add_edge(None, Some("Aa".to_owned()));
        graph.add_edge(Some("BB".to_owned()), Some("Aa".to_owned()));
        assert_eq!(graph.cluster_of_each_node(), [0, 1, 0, 0]);
        assert_eq!(graph.cluster().len(), 4);
        assert_eq!("Aa".graph_hash(), "BB".graph_hash());
        assert!("\u{10000}".graph_compare("\u{e000}").is_lt());
    }
    #[test]
    fn small_initial_capacities() {
        let keys = [8, 2, 4, 3];
        assert_eq!(map_order_with_capacity(&keys[..2], 0), [0, 1]);
        assert_eq!(map_order_with_capacity(&keys[..2], 1), [0, 1]);
        assert_eq!(map_order_with_capacity(&keys[..2], 2), [0, 1]);
        assert_eq!(map_order_with_capacity(&keys[..2], 16), [1, 0]);
        assert_eq!(map_order(&keys), map_order_with_capacity(&keys, 16));
    }

    #[test]
    fn initial_capacity_matters_for_colliding_keys() {
        let keys: Vec<i32> = (0..9).map(|i| i * 64).collect();
        assert_eq!(
            map_order_with_capacity(&keys, 64),
            [3, 0, 1, 2, 4, 5, 6, 7, 8]
        );
        assert_eq!(map_order(&keys), [0, 1, 2, 3, 4, 5, 6, 7, 8]);
    }
}
