//! Port of picard/illumina/parser/IlluminaFileMap.java.
#![allow(non_snake_case)]

use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    collections::BTreeMap,
    ops::{Deref, DerefMut},
    path::PathBuf,
    sync::{Arc, LazyLock},
};

/// An existing file object. Filtering a map never reopens or renames it.
pub type FileRef = Arc<PathBuf>;
pub type IntegerRef = Arc<i32>;
pub type Tiles<'a> = Option<&'a [Option<IntegerRef>]>;

/// Boxing an int uses Java's default Integer cache. Callers that already
/// hold an Integer can insert the original Arc directly.
pub fn integer(value: i32) -> IntegerRef {
    static SMALL: LazyLock<[IntegerRef; 256]> =
        LazyLock::new(|| std::array::from_fn(|i| Arc::new(i as i32 - 128)));
    if (-128..=127).contains(&value) {
        SMALL[(value + 128) as usize].clone()
    } else {
        Arc::new(value)
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct IlluminaFileMap(BTreeMap<IntegerRef, Option<FileRef>>);

impl Deref for IlluminaFileMap {
    type Target = BTreeMap<IntegerRef, Option<FileRef>>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for IlluminaFileMap {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl IlluminaFileMap {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn keep(&self, tilesToKeep: Tiles<'_>) -> JResult<Self> {
        let mut result = Self::new();
        let keys = tilesToKeep.ok_or_else(|| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(
                r#"Cannot invoke "java.util.List.iterator()" because "tilesToKeep" is null"#.into(),
            ),
        })?;
        for key in keys {
            let tile = key.as_ref().ok_or(JavaException {
                class: "java.lang.NullPointerException",
                message: None,
            })?;
            if let Some(Some(file)) = self.get(tile) {
                // The key comes from the list. Inserting a later equal key
                // keeps the first key object, just like TreeMap.put.
                result.insert(tile.clone(), Some(file.clone()));
            }
        }
        Ok(result)
    }

    pub fn getFilesStartingAt(&self, startingTile: i32) -> Vec<Option<FileRef>> {
        self.range::<i32, _>(startingTile..)
            .map(|(_, f)| f.clone())
            .collect()
    }
}
