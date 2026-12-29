//! `java.util.concurrent.ConcurrentHashMap`, filled by one call after the other. The model of its
//! iteration order is `java_behavior::concurrent_hash_map`.
use super::hash_map::JavaKey;
use java_behavior::concurrent_hash_map::{self as model, JavaConcurrentHashMap};

struct Key<K>(K);
impl<K: JavaKey> model::JavaKey for Key<K> {
    fn java_hash_code(&self) -> i32 {
        self.0.hash_code()
    }
    fn java_equals(&self, other: &Self) -> bool {
        self.0.equals(&other.0)
    }
}

pub struct ConcurrentHashMap<K: JavaKey, V>(JavaConcurrentHashMap<Key<K>, V>);
impl<K: JavaKey, V> ConcurrentHashMap<K, V> {
    /// `new ConcurrentHashMap<>(n)` for a size `n` of a collection.
    pub fn with_initial_capacity(n: usize) -> Self {
        let n = i32::try_from(n).unwrap_or(i32::MAX);
        Self(JavaConcurrentHashMap::with_initial_capacity(n).unwrap_or_default())
    }
    /// `putAll`: `entries` in the iteration order of the argument.
    pub fn put_all(&mut self, entries: impl ExactSizeIterator<Item = (K, V)>) {
        self.0
            .put_all(entries.map(|(key, value)| (Key(key), value)));
    }
    pub fn iter(&self) -> impl Iterator<Item = (&K, &V)> {
        self.0.iter().map(|(key, value)| (&key.0, value))
    }
}
