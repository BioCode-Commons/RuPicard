//! Comparator-driven subset of Java 17 TreeSet used by the external merge and MarkQueue.
//!
//! Integer subtraction can wrap, making comparisons non-transitive. In that
//! case even the search path is observable. Preserve TreeMap's comparison
//! direction, rotations and deletion order. Never search by key to poll.

const NONE: usize = usize::MAX;
const LEFT: usize = 0;
const RIGHT: usize = 1;

#[derive(Debug)]
struct Node<T> {
    key: T,
    parent: usize,
    children: [usize; 2],
    red: bool,
}

/// Red-black tree for a merge queue. Values need no Ord or Clone implementation.
#[derive(Debug)]
pub struct ComparatorTree<T> {
    root: usize,
    nodes: Vec<Node<T>>,
}

impl<T> Default for ComparatorTree<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T> ComparatorTree<T> {
    pub fn new() -> Self {
        Self {
            root: NONE,
            nodes: Vec::new(),
        }
    }

    /// Compare the proposed key against each encountered key, retaining the
    /// original value when the comparator reports equality.
    pub fn insert(&mut self, value: T, compare: impl Fn(&T, &T) -> i32) -> bool {
        let mut parent = NONE;
        let mut side = LEFT;
        let mut cursor = self.root;
        if cursor == NONE {
            // TreeMap.addEntryToEmptyMap also invokes the comparator.
            compare(&value, &value);
        }
        while cursor != NONE {
            let order = compare(&value, &self.nodes[cursor].key);
            if order == 0 {
                return false;
            }
            parent = cursor;
            side = usize::from(order > 0);
            cursor = self.nodes[parent].children[side];
        }
        let id = self.nodes.len();
        self.nodes.push(Node {
            key: value,
            parent,
            children: [NONE; 2],
            red: true,
        });
        self.attach(parent, side, id);
        self.fix_insert(id);
        true
    }

    pub fn len(&self) -> usize {
        self.nodes.len()
    }
    pub fn is_empty(&self) -> bool {
        self.root == NONE
    }
    fn minimum(&self, mut id: usize) -> usize {
        while self.child(id, LEFT) != NONE {
            id = self.nodes[id].children[LEFT];
        }
        id
    }
    pub fn first(&self) -> Option<&T> {
        self.nodes.get(self.minimum(self.root)).map(|n| &n.key)
    }
    fn find(&self, key: &T, compare: impl Fn(&T, &T) -> i32) -> usize {
        let mut id = self.root;
        while id != NONE {
            let order = compare(key, &self.nodes[id].key);
            if order == 0 {
                break;
            }
            id = self.nodes[id].children[usize::from(order > 0)];
        }
        id
    }
    pub fn get(&self, key: &T, compare: impl Fn(&T, &T) -> i32) -> Option<&T> {
        self.nodes.get(self.find(key, compare)).map(|n| &n.key)
    }
    pub fn remove(&mut self, key: &T, compare: impl Fn(&T, &T) -> i32) -> Option<T> {
        let index = self.find(key, compare);
        self.delete(index)
    }
    /// Remove the leftmost node by identity, without invoking the comparator.
    pub fn poll_first(&mut self) -> Option<T> {
        self.delete(self.minimum(self.root))
    }
    fn delete(&mut self, mut first: usize) -> Option<T> {
        if first == NONE {
            return None;
        }
        // TreeMap copies the successor into a node with two children. Only
        // exchange keys, leaving links and colors in their original positions.
        let [left, right] = self.nodes[first].children;
        if left != NONE && right != NONE {
            let next = self.minimum(right);
            let [a, b] = self
                .nodes
                .get_disjoint_mut([first, next])
                .expect("distinct successor");
            std::mem::swap(&mut a.key, &mut b.key);
            first = next;
        }
        let [left, right] = self.nodes[first].children;
        let replacement = if left != NONE { left } else { right };
        let needs_fix = !self.nodes[first].red;
        if replacement != NONE {
            self.replace(first, replacement);
            if needs_fix {
                self.fix_delete(replacement);
            }
        } else {
            // A black leaf stays linked as a placeholder during rebalancing.
            if needs_fix {
                self.fix_delete(first);
            }
            self.replace(first, NONE);
        }
        // Compact only after all rotations. Relabel the moved node without
        // touching either its position in the tree or its key.
        let removed = self.nodes.swap_remove(first);
        if first < self.nodes.len() {
            let old = self.nodes.len();
            let parent = self.nodes[first].parent;
            let side = self.side(parent, old);
            self.attach(parent, side, first);
            for child in self.nodes[first].children {
                if child != NONE {
                    self.nodes[child].parent = first;
                }
            }
        }
        Some(removed.key)
    }

    fn side(&self, parent: usize, child: usize) -> usize {
        usize::from(parent != NONE && self.nodes[parent].children[RIGHT] == child)
    }

    fn child(&self, parent: usize, side: usize) -> usize {
        if parent == NONE {
            NONE
        } else {
            self.nodes[parent].children[side]
        }
    }

    fn red(&self, id: usize) -> bool {
        id != NONE && self.nodes[id].red
    }

    fn paint(&mut self, id: usize, red: bool) {
        if id != NONE {
            self.nodes[id].red = red;
        }
    }

    fn attach(&mut self, parent: usize, side: usize, child: usize) {
        if parent == NONE {
            self.root = child;
        } else {
            self.nodes[parent].children[side] = child;
        }
        if child != NONE {
            self.nodes[child].parent = parent;
        }
    }

    fn replace(&mut self, old: usize, new: usize) {
        let parent = self.nodes[old].parent;
        self.attach(parent, self.side(parent, old), new);
    }

    // Promoting the right child rotates left. Promoting the left rotates right.
    fn promote(&mut self, pivot: usize, side: usize) {
        let next = self.nodes[pivot].children[side];
        let inner = self.nodes[next].children[1 - side];
        self.attach(pivot, side, inner);
        self.replace(pivot, next);
        self.attach(next, 1 - side, pivot);
    }

    fn fix_insert(&mut self, mut id: usize) {
        while self.red(self.nodes[id].parent) {
            let parent = self.nodes[id].parent;
            let grand = self.nodes[parent].parent;
            let side = self.side(grand, parent);
            let uncle = self.nodes[grand].children[1 - side];
            if self.red(uncle) {
                self.paint(parent, false);
                self.paint(uncle, false);
                self.paint(grand, true);
                id = grand;
            } else {
                if self.nodes[parent].children[1 - side] == id {
                    self.promote(parent, 1 - side);
                }
                self.paint(self.nodes[grand].children[side], false);
                self.paint(grand, true);
                self.promote(grand, side);
                break;
            }
        }
        self.paint(self.root, false);
    }

    fn fix_delete(&mut self, mut id: usize) {
        while id != self.root && !self.red(id) {
            let parent = self.nodes[id].parent;
            let near = self.side(parent, id);
            let far = 1 - near;
            let mut sibling = self.nodes[parent].children[far];
            if self.red(sibling) {
                self.paint(sibling, false);
                self.paint(parent, true);
                self.promote(parent, far);
                sibling = self.nodes[parent].children[far];
            }
            if !self.red(self.child(sibling, near)) && !self.red(self.child(sibling, far)) {
                self.paint(sibling, true);
                id = parent;
            } else {
                if !self.red(self.child(sibling, far)) {
                    self.paint(self.child(sibling, near), false);
                    self.paint(sibling, true);
                    self.promote(sibling, near);
                    sibling = self.nodes[parent].children[far];
                }
                self.paint(sibling, self.red(parent));
                self.paint(parent, false);
                self.paint(self.child(sibling, far), false);
                self.promote(parent, far);
                break;
            }
        }
        self.paint(id, false);
    }
}
