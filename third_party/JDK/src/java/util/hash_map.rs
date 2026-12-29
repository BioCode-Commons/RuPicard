//! `java.util.HashMap`. The model of its iteration order is `java_behavior::hash_map`.
pub use java_behavior::hash_map::{JavaHashMap, JavaKey};

use crate::java::lang::j_str::JStr;
use std::cmp::Ordering;

impl JavaKey for JStr {
    fn hash_code(&self) -> i32 {
        self.hashCode()
    }
    fn equals(&self, other: &Self) -> bool {
        self == other
    }
    fn compare_to(&self, other: &Self) -> Option<Ordering> {
        Some(self.as_units().cmp(other.as_units()))
    }
    fn class_name(&self) -> Option<&str> {
        Some("java.lang.String")
    }
}

/// `HashMap<String, V>` with a nullable key.
pub struct StringValueMap<V>(JavaHashMap<Option<JStr>, V>);

impl<V> Default for StringValueMap<V> {
    fn default() -> Self {
        Self(JavaHashMap::new())
    }
}
impl<V> StringValueMap<V> {
    pub fn len(&self) -> usize {
        self.0.len()
    }
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
    pub fn contains(&self, key: &Option<JStr>) -> bool {
        self.0.contains_key(key)
    }
    pub fn values(&self) -> impl Iterator<Item = &V> {
        self.0.iter().map(|(_, value)| value)
    }
    pub fn put(&mut self, key: Option<JStr>, value: V) {
        self.0.put(key, value);
    }
    pub fn compute_if_absent(
        &mut self,
        key: Option<JStr>,
        make: impl FnOnce(&Option<JStr>) -> V,
    ) -> &mut V {
        self.0.compute_if_absent(key, make)
    }
    pub fn for_each_value_mut(&mut self, mut apply: impl FnMut(&mut V)) {
        self.0.iter_mut().for_each(|(_, value)| apply(value));
    }
    pub fn clear(&mut self) {
        self.0.clear();
    }
    /// `Iterator.remove` at this key.
    pub fn remove_from_iterator(&mut self, key: &Option<JStr>) {
        self.0.retain(|other, _| other != key);
    }
    /// `HashMap.remove`.
    pub fn remove(&mut self, key: &Option<JStr>) -> Option<V> {
        self.0.remove(key)
    }
}
