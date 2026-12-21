//! A shared natural-order TreeSet for fallible Java Comparable keys.
//!
//! Each comparison is called on the incoming key. Some Picard keys can
//! throw, compare larger than themselves (NaN), or wrap during subtraction.
//! In those cases the exact search path of the red-black tree is observable.
//! A Rust Ord implementation could not express these comparisons.
#![allow(non_snake_case)]

use crate::java::lang::throwable::{JResult, JavaException};
use std::{cell::RefCell, rc::Rc};

pub trait TreeElement {
    fn compare_naturally(&self, other: &Self) -> JResult<i32>;
}

/// Cloning a handle keeps the same set. Use copy_sorted to allocate a new
/// independent set holding the same element references.
pub struct TreeSet<T>(Rc<RefCell<Tree<T>>>);

impl<T> Clone for TreeSet<T> {
    fn clone(&self) -> Self {
        Self(self.0.clone())
    }
}
impl<T> Default for TreeSet<T> {
    fn default() -> Self {
        Self::new()
    }
}
impl<T> TreeSet<T> {
    pub fn new() -> Self {
        Self(Rc::new(RefCell::new(Tree::empty())))
    }
    pub fn same_instance(&self, other: &Self) -> bool {
        Rc::ptr_eq(&self.0, &other.0)
    }
    pub fn size(&self) -> i32 {
        self.0.borrow().len() as i32
    }
    pub fn isEmpty(&self) -> bool {
        self.0.borrow().root == END
    }
    pub fn clear(&self) {
        *self.0.borrow_mut() = Tree::empty()
    }
    pub fn first(&self) -> JResult<Rc<T>> {
        self.0.borrow().extreme(0)
    }
    pub fn last(&self) -> JResult<Rc<T>> {
        self.0.borrow().extreme(1)
    }

    /// Take a fresh in-order traversal of the current set. Cloning an Rc
    /// leaves the stored object itself shared.
    pub fn values(&self) -> Vec<Rc<T>> {
        let t = self.0.borrow();
        let mut values = Vec::with_capacity(t.len());
        t.walk(t.root, &mut values);
        values
    }
    /// TreeSet(Collection) fast path for an existing natural-order SortedSet.
    /// The median of each range becomes the subtree root without comparing
    /// keys again, including keys whose comparison is non-transitive.
    pub fn copy_sorted(&self) -> Self {
        let values = self.values();
        let mut t = Tree::empty();
        let red_depth = (values.len() + 1).ilog2();
        t.root = t.build(&values, END, 0, red_depth);
        Self(Rc::new(RefCell::new(t)))
    }
}
impl<T: TreeElement> TreeSet<T> {
    pub fn add(&self, key: Option<Rc<T>>) -> JResult<bool> {
        let mut t = self.0.borrow_mut();
        if t.root == END {
            // The first insertion performs compare(key, key), even when
            // the eventual node would have no siblings.
            let key=key.ok_or_else(||JavaException{
                class:"java.lang.NullPointerException",
                message:Some(r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "k1" is null"#.into()),
            })?;
            key.compare_naturally(&key)?;
            t.root = t.allocate(key, END, false);
            return Ok(true);
        }
        let key = key.ok_or_else(null)?;
        match t.search(&key)? {
            Search::Found(_) => Ok(false),
            Search::Vacant(parent, side) => {
                let inserted = t.allocate(key, parent, true);
                t.node_mut(parent).links[side] = inserted;
                t.insert_balance(inserted);
                Ok(true)
            }
        }
    }
    pub fn contains(&self, key: Option<&T>) -> JResult<bool> {
        Ok(matches!(
            self.0.borrow().search(key.ok_or_else(null)?)?,
            Search::Found(_)
        ))
    }
    pub fn remove(&self, key: Option<&T>) -> JResult<bool> {
        let mut t = self.0.borrow_mut();
        let Search::Found(index) = t.search(key.ok_or_else(null)?)? else {
            return Ok(false);
        };
        t.delete(index);
        Ok(true)
    }
}

fn null() -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: None,
    }
}
const END: usize = usize::MAX;
enum Search {
    Found(usize),
    Vacant(usize, usize),
}
struct Node<T> {
    value: Rc<T>,
    parent: usize,
    links: [usize; 2],
    red: bool,
}
struct Tree<T> {
    nodes: Vec<Option<Node<T>>>,
    free: Vec<usize>,
    root: usize,
}
impl<T> Tree<T> {
    fn empty() -> Self {
        Self {
            nodes: Vec::new(),
            free: Vec::new(),
            root: END,
        }
    }
    fn len(&self) -> usize {
        self.nodes.len() - self.free.len()
    }
    fn node(&self, i: usize) -> &Node<T> {
        self.nodes[i].as_ref().expect("live TreeSet node")
    }
    fn node_mut(&mut self, i: usize) -> &mut Node<T> {
        self.nodes[i].as_mut().expect("live TreeSet node")
    }
    fn allocate(&mut self, value: Rc<T>, parent: usize, red: bool) -> usize {
        let slot = Some(Node {
            value,
            parent,
            links: [END; 2],
            red,
        });
        if let Some(i) = self.free.pop() {
            self.nodes[i] = slot;
            i
        } else {
            self.nodes.push(slot);
            self.nodes.len() - 1
        }
    }
    fn build(&mut self, values: &[Rc<T>], parent: usize, depth: u32, red_depth: u32) -> usize {
        if values.is_empty() {
            return END;
        }
        let mid = (values.len() - 1) / 2;
        let i = self.allocate(values[mid].clone(), parent, depth == red_depth);
        let left = self.build(&values[..mid], i, depth + 1, red_depth);
        let right = self.build(&values[mid + 1..], i, depth + 1, red_depth);
        self.node_mut(i).links = [left, right];
        i
    }
    fn extreme(&self, side: usize) -> JResult<Rc<T>> {
        if self.root == END {
            return Err(JavaException {
                class: "java.util.NoSuchElementException",
                message: None,
            });
        }
        let mut i = self.root;
        while self.link(i, side) != END {
            i = self.link(i, side)
        }
        Ok(self.node(i).value.clone())
    }
    fn walk(&self, i: usize, values: &mut Vec<Rc<T>>) {
        if i == END {
            return;
        }
        self.walk(self.link(i, 0), values);
        values.push(self.node(i).value.clone());
        self.walk(self.link(i, 1), values);
    }
    fn search(&self, key: &T) -> JResult<Search>
    where
        T: TreeElement,
    {
        let mut i = self.root;
        let mut parent = END;
        let mut side = 0;
        while i != END {
            let cmp = key.compare_naturally(&self.node(i).value)?;
            if cmp == 0 {
                return Ok(Search::Found(i));
            }
            parent = i;
            side = usize::from(cmp > 0);
            i = self.link(parent, side);
        }
        Ok(Search::Vacant(parent, side))
    }
    fn link(&self, i: usize, side: usize) -> usize {
        if i == END {
            END
        } else {
            self.node(i).links[side]
        }
    }
    fn parent(&self, i: usize) -> usize {
        self.node(i).parent
    }
    fn side(&self, i: usize) -> usize {
        usize::from(self.link(self.parent(i), 1) == i)
    }
    fn red(&self, i: usize) -> bool {
        i != END && self.node(i).red
    }
    fn color(&mut self, i: usize, red: bool) {
        if i != END {
            self.node_mut(i).red = red
        }
    }
    fn child(&mut self, i: usize, side: usize, next: usize) {
        self.node_mut(i).links[side] = next;
        if next != END {
            self.node_mut(next).parent = i
        }
    }
    fn replace_link(&mut self, i: usize, next: usize) {
        let p = self.parent(i);
        if p == END {
            self.root = next;
            if next != END {
                self.node_mut(next).parent = END
            }
        } else {
            self.child(p, self.side(i), next)
        }
    }
    /// Lift the child on the given side and keep the inner subtree in order.
    fn rotate(&mut self, i: usize, side: usize) {
        let raised = self.link(i, side);
        let between = self.link(raised, 1 - side);
        self.replace_link(i, raised);
        self.child(i, side, between);
        self.child(raised, 1 - side, i);
    }
    fn insert_balance(&mut self, mut i: usize) {
        while i != self.root && self.red(self.parent(i)) {
            let p = self.parent(i);
            let g = self.parent(p);
            let side = self.side(p);
            let uncle = self.link(g, 1 - side);
            if self.red(uncle) {
                self.color(p, false);
                self.color(uncle, false);
                self.color(g, true);
                i = g;
            } else {
                if self.side(i) != side {
                    self.rotate(p, 1 - side);
                    i = p;
                }
                self.color(self.parent(i), false);
                self.color(g, true);
                self.rotate(g, side);
            }
        }
        self.color(self.root, false);
    }
    fn delete(&mut self, mut i: usize) {
        if self.link(i, 0) != END && self.link(i, 1) != END {
            let mut next = self.link(i, 1);
            while self.link(next, 0) != END {
                next = self.link(next, 0)
            }
            self.node_mut(i).value = self.node(next).value.clone();
            i = next;
        }
        let replacement = self.link(i, usize::from(self.link(i, 0) == END));
        let black = !self.red(i);
        if replacement == END {
            // A detached black leaf needs its parent during rebalancing.
            // Keep the leaf as a placeholder until the path is repaired.
            if black {
                self.delete_balance(i)
            }
            self.replace_link(i, END);
        } else {
            self.replace_link(i, replacement);
            if black {
                self.delete_balance(replacement)
            }
        }
        self.nodes[i] = None;
        self.free.push(i);
    }
    fn delete_balance(&mut self, mut i: usize) {
        while i != self.root && !self.red(i) {
            let p = self.parent(i);
            let side = self.side(i);
            let mut sibling = self.link(p, 1 - side);
            if self.red(sibling) {
                self.color(sibling, false);
                self.color(p, true);
                self.rotate(p, 1 - side);
                sibling = self.link(p, 1 - side);
            }
            if !self.red(self.link(sibling, 0)) && !self.red(self.link(sibling, 1)) {
                self.color(sibling, true);
                i = p;
            } else {
                if !self.red(self.link(sibling, 1 - side)) {
                    self.color(self.link(sibling, side), false);
                    self.color(sibling, true);
                    self.rotate(sibling, side);
                    sibling = self.link(p, 1 - side);
                }
                self.color(sibling, self.red(p));
                self.color(p, false);
                self.color(self.link(sibling, 1 - side), false);
                self.rotate(p, 1 - side);
                i = self.root;
            }
        }
        self.color(i, false);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[derive(Debug)]
    struct Number(i32);
    impl TreeElement for Number {
        fn compare_naturally(&self, other: &Self) -> JResult<i32> {
            Ok(self.0 - other.0)
        }
    }
    fn invariants(t: &Tree<Number>, i: usize, parent: usize) -> usize {
        if i == END {
            return 0;
        }
        assert_eq!(t.parent(i), parent);
        if t.red(i) {
            assert!(!t.red(parent))
        }
        let left = invariants(t, t.link(i, 0), i);
        let right = invariants(t, t.link(i, 1), i);
        assert_eq!(left, right);
        left + usize::from(!t.red(i))
    }
    fn check(set: &TreeSet<Number>, expected: &std::collections::BTreeSet<i32>) {
        let t = set.0.borrow();
        assert!(!t.red(t.root));
        invariants(&t, t.root, END);
        assert_eq!(t.len(), expected.len());
        assert!(
            set.values()
                .iter()
                .map(|v| v.0)
                .eq(expected.iter().copied())
        );
    }
    #[test]
    fn insert_remove_reuse_and_sorted_construction() {
        let set = TreeSet::new();
        let mut expected = std::collections::BTreeSet::new();
        for n in 0..5000 {
            let v = (n * 137 + 195) % 277;
            if (n / 277) % 3 == 1 {
                assert_eq!(set.remove(Some(&Number(v))).unwrap(), expected.remove(&v));
            } else {
                assert_eq!(
                    set.add(Some(Rc::new(Number(v)))).unwrap(),
                    expected.insert(v)
                );
            }
            check(&set, &expected);
            if n % 5 == 0 {
                check(&set.copy_sorted(), &expected)
            }
        }
    }
    #[test]
    fn live_aliases_keep_the_first_object_on_ties() {
        let set = TreeSet::new();
        let alias = set.clone();
        let first = Rc::new(Number(7));
        assert!(set.add(Some(first.clone())).unwrap());
        assert!(!alias.add(Some(Rc::new(Number(7)))).unwrap());
        let other = set.copy_sorted();
        assert!(Rc::ptr_eq(&alias.first().unwrap(), &first));
        set.clear();
        assert!(alias.isEmpty());
        assert!(Rc::ptr_eq(&other.last().unwrap(), &first));
    }
    #[test]
    fn null_behavior_depends_on_tree_state() {
        let set = TreeSet::<Number>::new();
        assert!(set.add(None).unwrap_err().message.is_some());
        assert_eq!(
            set.first().unwrap_err().class,
            "java.util.NoSuchElementException"
        );
        assert!(set.add(Some(Rc::new(Number(2)))).unwrap());
        assert_eq!(set.add(None).unwrap_err().message, None);
        assert_eq!(set.remove(None).unwrap_err().message, None);
        assert_eq!(set.contains(None).unwrap_err().message, None);
    }
}
