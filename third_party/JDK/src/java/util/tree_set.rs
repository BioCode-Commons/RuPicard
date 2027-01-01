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
    pub fn first(&self) -> JResult<Rc<T>> {
        self.0.borrow().extreme(0)
    }

    /// Take a fresh in-order traversal of the current set. Cloning an Rc
    /// leaves the stored object itself shared.
    pub fn values(&self) -> Vec<Rc<T>> {
        let t = self.0.borrow();
        let mut values = Vec::with_capacity(t.nodes.len());
        t.walk(t.root, &mut values);
        values
    }
}
impl<T: TreeElement> TreeSet<T> {
    pub fn add(&self, key: Option<Rc<T>>) -> JResult<bool> {
        let mut t = self.0.borrow_mut();
        if t.root == END {
            // The first insertion performs compare(key, key), even when
            // the eventual node would have no siblings.
            let key = key.ok_or_else(|| {
                JavaException {
                class: "java.lang.NullPointerException",
                message: Some(
                    r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "k1" is null"#
                        .into(),
                ),
            }
            })?;
            key.compare_naturally(&key)?;
            t.root = t.allocate(key, END, false);
            return Ok(true);
        }
        let key = key.ok_or_else(null)?;
        match t.search(&key)? {
            Search::Found => Ok(false),
            Search::Vacant(parent, side) => {
                let inserted = t.allocate(key, parent, true);
                t.nodes[parent].links[side] = inserted;
                t.insert_balance(inserted);
                Ok(true)
            }
        }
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
    Found,
    Vacant(usize, usize),
}
struct Node<T> {
    value: Rc<T>,
    parent: usize,
    links: [usize; 2],
    red: bool,
}
struct Tree<T> {
    nodes: Vec<Node<T>>,
    root: usize,
}
impl<T> Tree<T> {
    fn empty() -> Self {
        Self {
            nodes: Vec::new(),
            root: END,
        }
    }
    fn allocate(&mut self, value: Rc<T>, parent: usize, red: bool) -> usize {
        self.nodes.push(Node {
            value,
            parent,
            links: [END; 2],
            red,
        });
        self.nodes.len() - 1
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
        Ok(self.nodes[i].value.clone())
    }
    fn walk(&self, i: usize, values: &mut Vec<Rc<T>>) {
        if i == END {
            return;
        }
        self.walk(self.link(i, 0), values);
        values.push(self.nodes[i].value.clone());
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
            let cmp = key.compare_naturally(&self.nodes[i].value)?;
            if cmp == 0 {
                return Ok(Search::Found);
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
            self.nodes[i].links[side]
        }
    }
    fn parent(&self, i: usize) -> usize {
        self.nodes[i].parent
    }
    fn side(&self, i: usize) -> usize {
        usize::from(self.link(self.parent(i), 1) == i)
    }
    fn red(&self, i: usize) -> bool {
        i != END && self.nodes[i].red
    }
    fn color(&mut self, i: usize, red: bool) {
        if i != END {
            self.nodes[i].red = red
        }
    }
    fn child(&mut self, i: usize, side: usize, next: usize) {
        self.nodes[i].links[side] = next;
        if next != END {
            self.nodes[next].parent = i
        }
    }
    fn replace_link(&mut self, i: usize, next: usize) {
        let p = self.parent(i);
        if p == END {
            self.root = next;
            if next != END {
                self.nodes[next].parent = END
            }
        } else {
            self.child(p, self.side(i), next)
        }
    }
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
        assert_eq!(t.nodes.len(), expected.len());
        assert!(
            set.values()
                .iter()
                .map(|v| v.0)
                .eq(expected.iter().copied())
        );
    }
    #[test]
    fn insert_and_sorted_construction() {
        let set = TreeSet::new();
        let mut expected = std::collections::BTreeSet::new();
        for n in 0..1000 {
            let v = (n * 137 + 195) % 277;
            assert_eq!(
                set.add(Some(Rc::new(Number(v)))).unwrap(),
                expected.insert(v)
            );
            check(&set, &expected);
        }
    }
    #[test]
    fn live_aliases_keep_the_first_object_on_ties() {
        let set = TreeSet::new();
        let alias = set.clone();
        let first = Rc::new(Number(7));
        assert!(set.add(Some(first.clone())).unwrap());
        assert!(!alias.add(Some(Rc::new(Number(7)))).unwrap());
        assert!(Rc::ptr_eq(&alias.first().unwrap(), &first));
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
    }
}
