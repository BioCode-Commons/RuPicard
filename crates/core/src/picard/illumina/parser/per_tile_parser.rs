//! Port of picard/illumina/parser/PerTileParser.java.
#![allow(non_snake_case)]

use super::{cycle_illumina_file_map::FileMapRef, illumina_data::IlluminaData};
pub use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{collections::BTreeSet, ops::Bound, path::Path};

pub trait TileIterator {
    type Data: IlluminaData;
    fn close(&mut self);
    fn hasNext(&mut self) -> JResult<bool>;
    fn next(&mut self) -> JResult<Self::Data>;
    fn remove(&self) -> JResult<()>;
}

type Factory<I> = dyn Fn(Option<&Path>) -> JResult<I>;

pub struct PerTileParser<I: TileIterator> {
    tileToFiles: FileMapRef,
    currentIterator: Option<I>,
    nextTile: Option<i32>,
    currentTile: Option<i32>,
    factory: Box<Factory<I>>,
}

fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}

pub(super) fn null(message: &str) -> JavaException {
    error("java.lang.NullPointerException", message)
}

pub(super) fn unsupported() -> JavaException {
    JavaException {
        class: "java.lang.UnsupportedOperationException",
        message: None,
    }
}

fn exhausted() -> JavaException {
    JavaException {
        class: "java.util.NoSuchElementException",
        message: None,
    }
}

fn keys(map: &FileMapRef) -> String {
    map.borrow()
        .keys()
        .map(|k| k.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

impl<I: TileIterator> PerTileParser<I> {
    pub fn makeTileIterator(&self, file: Option<&Path>) -> JResult<I> {
        (self.factory)(file)
    }

    pub fn new(
        tilesToFiles: Option<FileMapRef>,
        factory: impl Fn(Option<&Path>) -> JResult<I> + 'static,
    ) -> JResult<Self> {
        let map=tilesToFiles.ok_or_else(|| null(r#"Cannot invoke "picard.illumina.parser.IlluminaFileMap.firstKey()" because "tilesToFiles" is null"#))?;
        let first = **map.borrow().keys().next().ok_or_else(exhausted)?;
        Ok(Self {
            tileToFiles: map,
            currentIterator: None,
            nextTile: Some(first),
            currentTile: None,
            factory: Box::new(factory),
        })
    }

    pub fn starting_at(
        tilesToFiles: Option<FileMapRef>,
        nextTile: i32,
        factory: impl Fn(Option<&Path>) -> JResult<I> + 'static,
    ) -> JResult<Self> {
        let map=tilesToFiles.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.IlluminaFileMap.containsKey(Object)" because "tilesToFiles" is null"#))?;
        if !map.borrow().contains_key(&nextTile) {
            return Err(error(
                "java.lang.IllegalArgumentException",
                format!(
                    "NextTile ({nextTile}) is not contained by tilesToFiles ({}",
                    keys(&map)
                ),
            ));
        }
        Ok(Self {
            tileToFiles: map,
            currentIterator: None,
            nextTile: Some(nextTile),
            currentTile: None,
            factory: Box::new(factory),
        })
    }

    pub fn getTileOfNextCluster(&mut self) -> JResult<i32> {
        self.maybeAdvance()?;
        self.currentTile.ok_or_else(exhausted)
    }

    #[doc(hidden)]
    pub fn advanceTile(&mut self) -> JResult<()> {
        let tile = self.nextTile.ok_or_else(|| {
            error(
                "java.util.NoSuchElementException",
                "No more tiles to advance!",
            )
        })?;
        self.close();
        let file = self.tileToFiles.borrow().get(&tile).cloned().flatten();
        // A failed open leaves the preceding, already closed iterator installed.
        let iterator = self.makeTileIterator(file.as_deref().map(|p| p.as_path()))?;
        self.currentIterator = Some(iterator);
        self.currentTile = Some(tile);
        self.nextTile = self
            .tileToFiles
            .borrow()
            .range::<i32, _>((Bound::Excluded(tile), Bound::Unbounded))
            .next()
            .map(|(key, _)| **key);
        Ok(())
    }

    pub fn seekToTile(&mut self, oneBasedTileNumber: i32) -> JResult<()> {
        self.nextTile = Some(oneBasedTileNumber);
        if !self.tileToFiles.borrow().contains_key(&oneBasedTileNumber) {
            return Err(error(
                "picard.PicardException",
                format!(
                    "PerTileParser does not contain key({oneBasedTileNumber}) keys available ({})",
                    keys(&self.tileToFiles)
                ),
            ));
        }
        self.close();
        self.currentIterator = None;
        Ok(())
    }

    fn available(&mut self) -> JResult<bool> {
        match self.currentIterator.as_mut() {
            Some(it) => it.hasNext(),
            None => Ok(false),
        }
    }

    pub fn maybeAdvance(&mut self) -> JResult<()> {
        if !self.hasNext()? {
            return Err(exhausted());
        }
        if !self.available()? {
            self.advanceTile()?;
        }
        Ok(())
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<I::Data> {
        self.maybeAdvance()?;
        self.currentIterator.as_mut().ok_or_else(exhausted)?.next()
    }

    pub fn remove(&self) -> JResult<()> {
        Err(unsupported())
    }

    pub fn hasNext(&mut self) -> JResult<bool> {
        while !self.available()? && self.nextTile.is_some() {
            self.advanceTile()?;
        }
        self.available()
    }

    pub fn close(&mut self) {
        if let Some(it) = &mut self.currentIterator {
            it.close();
        }
    }

    pub fn verifyData(
        &self,
        tiles: Option<&[Option<i32>]>,
        _cycles: Option<&[i32]>,
    ) -> JResult<()> {
        let map = self.tileToFiles.borrow();
        let tiles = tiles.ok_or_else(|| {
            null(
                r#"Cannot invoke "java.util.Collection.iterator()" because "<parameter1>" is null"#,
            )
        })?;
        let expected = tiles
            .iter()
            .copied()
            .collect::<Option<BTreeSet<_>>>()
            .ok_or_else(|| null(r#"Cannot invoke "Object.toString()" because "obj" is null"#))?;
        let prefix = if !expected.iter().all(|key| map.contains_key(key)) {
            "Missing tiles in PerTileParser expected("
        } else if !map.keys().all(|key| expected.contains(key.as_ref())) {
            "Extra tiles where found in PerTileParser  expected("
        } else {
            return Ok(());
        };
        let requested = tiles
            .iter()
            .flatten()
            .map(i32::to_string)
            .collect::<Vec<_>>()
            .join(",");
        Err(error(
            "picard.PicardException",
            format!(
                "{prefix}{requested}) but found ({})",
                keys(&self.tileToFiles)
            ),
        ))
    }
}
