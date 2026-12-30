//! Port of `picard/util/GraphUtils.java` (owner: U-BASE).

use rupicard_jdk::java::lang::{j_str::JStr, object::JavaHash};
use std::cmp::Ordering;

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

/// Only the insertion and traversal rules of the JDK 17 map are needed here.
/// The graph has already removed duplicate keys. Buckets follow putIfAbsent
/// order, including early growth when a chain gets its ninth entry.
pub(crate) fn map_order<K: GraphKey>(keys: &[K]) -> Vec<usize> {
    map_order_with_capacity(keys, 16)
}

/// Iteration order for a JDK 17 map or set created with a requested
/// initial capacity. Callers supply distinct keys in insertion order.
pub(crate) fn map_order_with_capacity<K: GraphKey>(
    keys: &[K],
    initial_capacity: usize,
) -> Vec<usize> {
    ordered_keys(keys, initial_capacity, None, false)
}

/// TileProcessor constructs HashMap<>(barcodes.size(), 1.0f). A map
/// pre-sized for every distinct key never needs a load-based resize.
/// A heavy collision bucket can still grow or turn into a tree.
pub(crate) fn full_load_map_order<K: GraphKey>(keys: &[K]) -> Vec<usize> {
    ordered_keys(keys, keys.len(), None, true)
}

/// groupingBy calls computeIfAbsent even for a previously grouped item.
/// It prepends new list entries and checks capacity before each call.
pub(crate) fn grouping_order(keys: &[i32], last_repeated: bool) -> Vec<usize> {
    ordered_keys(keys, 16, Some(last_repeated), false)
}

fn ordered_keys<K: GraphKey>(
    keys: &[K],
    initial_capacity: usize,
    grouping: Option<bool>,
    full_load: bool,
) -> Vec<usize> {
    let hashes: Vec<i32> = keys
        .iter()
        .map(|key| {
            let h = key.graph_hash() as u32;
            (h ^ (h >> 16)) as i32
        })
        .collect();
    // Tree bins compare the spread hash as a signed int before comparing keys.
    let compare = |a: usize, b: usize| {
        hashes[a]
            .cmp(&hashes[b])
            .then_with(|| keys[a].graph_compare(&keys[b]))
    };
    let mut bins = Vec::new();
    let initial_size = initial_capacity.clamp(1, 1 << 30).next_power_of_two();
    bins.resize_with(initial_size, Bin::default);
    for (i, &hash) in hashes.iter().enumerate() {
        let n = bins.len();
        let bin = &mut bins[(hash as usize) & (n - 1)];
        let grow = if bin.tree.is_some() {
            bin.add_to_tree(i, &compare);
            false
        } else {
            let threshold = if grouping.is_some() {
                bin.order.insert(0, i);
                8
            } else {
                bin.order.push(i);
                9
            };
            if bin.order.len() >= threshold && n >= 64 {
                bin.build_tree(&compare);
            }
            bin.order.len() >= threshold && n < 64
        };
        let check_load =
            !full_load && grouping.is_none_or(|last_repeated| i + 1 < keys.len() || last_repeated);
        if n < (1 << 30) && (grow || (check_load && i + 1 > n * 3 / 4)) {
            let mut next = Vec::new();
            next.resize_with(2 * n, Bin::default);
            for (slot, bucket) in bins.into_iter().enumerate() {
                let Some(&first) = bucket.order.first() else {
                    continue;
                };
                let bit = |k: usize| (hashes[k] as usize) & n;
                let side = bit(first);
                if bucket.order.iter().all(|&k| bit(k) == side) {
                    // An unsplit tree keeps its existing links and root.
                    next[slot + side] = bucket;
                    continue;
                }
                for k in bucket.order {
                    next[slot + bit(k)].order.push(k);
                }
                // A split preserves the linked order. A side with at most
                // six entries reverts to an ordinary list.
                if bucket.tree.is_some() {
                    for j in [slot, slot + n] {
                        if next[j].order.len() > 6 {
                            next[j].build_tree(&compare);
                        }
                    }
                }
            }
            bins = next;
        }
    }
    bins.into_iter().flat_map(|b| b.order).collect()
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

    fn build_tree(&mut self, compare: &impl Fn(usize, usize) -> Ordering) {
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
            tree.insert(node, compare);
        }
        self.tree = Some(Box::new(tree));
        self.promote_root();
    }

    fn add_to_tree(&mut self, node: usize, compare: &impl Fn(usize, usize) -> Ordering) {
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

// Branch indices are local to this bucket. Only Link::node indexes the graph.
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
    fn insert(&mut self, node: usize, compare: &impl Fn(usize, usize) -> Ordering) -> usize {
        let mut parent = self.root;
        loop {
            let side = usize::from(compare(node, self.links[parent].node).is_gt());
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
    fn the_eleventh_colliding_integer_promotes_a_tree_root() {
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
    fn small_tables_use_fractional_thresholds() {
        let keys = [8, 2, 4, 3];
        assert_eq!(map_order_with_capacity(&keys[..2], 0), [0, 1]);
        assert_eq!(map_order_with_capacity(&keys[..2], 1), [0, 1]);
        assert_eq!(map_order_with_capacity(&keys[..2], 2), [0, 1]);
        assert_eq!(map_order_with_capacity(&keys[..2], 16), [1, 0]);
        assert_eq!(map_order(&keys), map_order_with_capacity(&keys, 16));
    }

    #[test]
    fn presizing_changes_the_treeification_point() {
        let keys: Vec<i32> = (0..9).map(|i| i * 64).collect();
        assert_eq!(
            map_order_with_capacity(&keys, 64),
            [3, 0, 1, 2, 4, 5, 6, 7, 8]
        );
        assert_eq!(map_order(&keys), [0, 1, 2, 3, 4, 5, 6, 7, 8]);
    }
}
