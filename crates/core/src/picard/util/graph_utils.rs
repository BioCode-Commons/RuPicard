//! Port of `picard/util/GraphUtils.java` (owner: U-BASE).

use rupicard_jdk::java::lang::object::{JavaEq, JavaHash};
use rupicard_jdk::java::lang::throwable::JdkUnsupported;
use rupicard_jdk::java::util::hash_map::HashMap;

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
}

impl<Node: PartialEq + Clone + JavaHash + JavaEq> Graph<Node> {
    /// The cluster of every node, in a `HashMap` as stock's collector makes it: its iteration order
    /// reaches output.
    pub fn cluster(&self) -> Result<HashMap<Node, i32>, JdkUnsupported> {
        let mut clusters = HashMap::new();
        for (node, cluster) in self.nodes.iter().zip(self.cluster_of_each_node()) {
            clusters.put(node.clone(), cluster)?;
        }
        Ok(clusters)
    }
}

/// Union-find: makes the root of `node_id2` the root of `node_id1`'s cluster.
fn join_nodes(grouping: &mut [usize], node_id1: usize, node_id2: usize) {
    let rep_node1 = find_rep_node(grouping, node_id1);
    let rep_node2 = find_rep_node(grouping, node_id2);
    grouping[rep_node1] = rep_node2;
}

/// Union-find with path compression: the root of `node_id`.
fn find_rep_node(grouping: &mut [usize], mut node_id: usize) -> usize {
    let mut representative = node_id;
    while representative != grouping[representative] {
        representative = grouping[representative];
    }
    while node_id != representative {
        node_id = std::mem::replace(&mut grouping[node_id], representative);
    }
    representative
}
