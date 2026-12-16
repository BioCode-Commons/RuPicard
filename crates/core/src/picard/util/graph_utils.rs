//! Port of `picard/util/GraphUtils.java` (owner: U-BASE).

use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::functions::{History, Key, orders};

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

    /// Pass the whole graph. Stock collects one map across all connected components,
    /// and its iteration order affects which optical duplicate represents a cluster.
    /// `key` must give the Java key for each node, including null.
    pub fn cluster<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        key: impl Fn(&Node) -> Key,
    ) -> Result<Clusters<'_, Node>, Fault> {
        let mut result = Self::cluster_batch(std::slice::from_ref(self), ch, caps, key)?;
        Ok(result.remove(0))
    }

    /// Like [`cluster`](Self::cluster) for independent whole graphs in input order.
    /// Each graph has one history. The JVM can process several in one request.
    pub fn cluster_batch<'a, T: Transport>(
        graphs: &'a [Self],
        ch: &mut Channel<T>,
        caps: &Caps,
        key: impl Fn(&Node) -> Key,
    ) -> Result<Vec<Clusters<'a, Node>>, Fault> {
        let mut histories = Vec::with_capacity(graphs.len());
        for graph in graphs {
            let mut history = History::new();
            // Register in getNodes order so a place is also a node index.
            let places: Vec<_> = graph
                .get_nodes()
                .iter()
                .map(|node| history.key(key(node)))
                .collect();
            let map = history.to_map(&places);
            history.ask(map);
            histories.push(history);
        }

        let mut results = Vec::with_capacity(graphs.len());
        for (graph, maps) in graphs.iter().zip(orders(ch, caps, &histories)?) {
            let order = &maps[0]; // one ask per history
            let clusters = graph.cluster_of_each_node();
            if order.len() != clusters.len() {
                return Err(Fault::Internal(format!(
                    "ORDERS returned {} places for {} graph nodes",
                    order.len(),
                    clusters.len()
                )));
            }
            let mut entries = Vec::with_capacity(order.len());
            for &place in order {
                let i = place as usize;
                let node = graph.nodes.get(i).ok_or_else(|| {
                    Fault::Internal(format!("ORDERS returned graph node index {place}"))
                })?;
                entries.push((node, clusters[i]));
            }
            results.push(entries);
        }
        Ok(results)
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
