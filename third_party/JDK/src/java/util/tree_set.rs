//! `java.util.TreeSet` in natural order, for elements whose `compareTo` can throw.
//!
//! Some Picard keys compare unequal to themselves (NaN), or throw. Then the calls before decide
//! what the set contains; `java_behavior` has the model.
#![allow(non_snake_case)]

use crate::java::lang::throwable::{JResult, JavaException};
use java_behavior::sorted_collections::{JavaComparator, JavaTreeSet, Source};
use std::{cell::RefCell, rc::Rc};

pub trait TreeElement {
    fn compare_naturally(&self, other: &Self) -> JResult<i32>;
}

struct NaturalOrder;
impl<T: TreeElement> JavaComparator<Rc<T>> for NaturalOrder {
    type Error = JavaException;
    fn compare(&mut self, a: &Rc<T>, b: &Rc<T>) -> JResult<i32> {
        a.compare_naturally(b)
    }
}

/// Cloning a handle keeps the same set. Use copy_sorted to allocate a new
/// independent set holding the same element references.
pub struct TreeSet<T: TreeElement>(Rc<RefCell<JavaTreeSet<Rc<T>, NaturalOrder>>>);

impl<T: TreeElement> Clone for TreeSet<T> {
    fn clone(&self) -> Self {
        Self(self.0.clone())
    }
}
impl<T: TreeElement> Default for TreeSet<T> {
    fn default() -> Self {
        Self::new()
    }
}
impl<T: TreeElement> TreeSet<T> {
    pub fn new() -> Self {
        Self::hold(JavaTreeSet::new(NaturalOrder))
    }
    fn hold(set: JavaTreeSet<Rc<T>, NaturalOrder>) -> Self {
        Self(Rc::new(RefCell::new(set)))
    }
    pub fn same_instance(&self, other: &Self) -> bool {
        Rc::ptr_eq(&self.0, &other.0)
    }
    pub fn size(&self) -> i32 {
        self.0.borrow().len() as i32
    }
    pub fn isEmpty(&self) -> bool {
        self.0.borrow().is_empty()
    }
    pub fn clear(&self) {
        self.0.borrow_mut().clear()
    }
    pub fn first(&self) -> JResult<Rc<T>> {
        self.0.borrow().first().cloned().ok_or_else(empty)
    }
    pub fn last(&self) -> JResult<Rc<T>> {
        self.0.borrow().last().cloned().ok_or_else(empty)
    }
    /// The elements in the order of the iterator. Cloning an Rc leaves the stored object shared.
    pub fn values(&self) -> Vec<Rc<T>> {
        self.0.borrow().iter().cloned().collect()
    }
    /// `new TreeSet<>(SortedSet)`: the elements are taken over without comparing them.
    pub fn copy_sorted(&self) -> Self {
        let source = Source::Sorted {
            same_ordering: true,
        };
        match JavaTreeSet::from_collection(self.values().into_iter(), source, NaturalOrder) {
            Ok(set) => Self::hold(set),
            Err(_) => unreachable!("no comparison was made"),
        }
    }
    pub fn add(&self, key: Option<Rc<T>>) -> JResult<bool> {
        let mut set = self.0.borrow_mut();
        // The documentation names the exception, but no text. This one, and none for a set with
        // elements, was observed on Java 17 with a `TreeSet<String>`.
        let key = key.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: set.is_empty().then(|| {
                r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "k1" is null"#
                    .into()
            }),
        })?;
        set.add(key)
    }
    pub fn contains(&self, key: Option<&Rc<T>>) -> JResult<bool> {
        self.0.borrow_mut().contains(key.ok_or_else(null)?)
    }
    pub fn remove(&self, key: Option<&Rc<T>>) -> JResult<bool> {
        self.0.borrow_mut().remove(key.ok_or_else(null)?)
    }
}

fn null() -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: None,
    }
}
fn empty() -> JavaException {
    JavaException {
        class: "java.util.NoSuchElementException",
        message: None,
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
