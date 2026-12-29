//! Port of picard/illumina/parser/PerTileParser.java.
#![allow(non_snake_case)]

use super::{illumina_data::IlluminaData, illumina_file_map::IlluminaFileMap};
use crate::helpers::exceptions::{self, Outcome, error, null};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{collections::BTreeSet, ops::Bound, path::Path};

pub trait TileIterator {
    type Data: IlluminaData;
    fn close(&mut self);
    fn hasNext(&mut self) -> Outcome<bool>;
    fn next(&mut self) -> Outcome<Self::Data>;
    fn remove(&self) -> Outcome;
}

type Factory<I> = dyn Fn(Option<&Path>) -> Outcome<I>;

pub struct PerTileParser<I: TileIterator> {
    tileToFiles: IlluminaFileMap,
    currentIterator: Option<I>,
    nextTile: Option<i32>,
    currentTile: Option<i32>,
    factory: Box<Factory<I>>,
}

pub(super) fn unsupported() -> JavaException {
    exceptions::without_message("java.lang.UnsupportedOperationException")
}

fn exhausted() -> JavaException {
    exceptions::without_message("java.util.NoSuchElementException")
}

fn keys(map: &IlluminaFileMap) -> String {
    map.keys()
        .map(|k| k.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

impl<I: TileIterator> PerTileParser<I> {
    pub fn makeTileIterator(&self, file: Option<&Path>) -> Outcome<I> {
        (self.factory)(file)
    }

    pub fn new(
        tilesToFiles: IlluminaFileMap,
        factory: impl Fn(Option<&Path>) -> Outcome<I> + 'static,
    ) -> Outcome<Self> {
        let first = **tilesToFiles.keys().next().ok_or_else(exhausted)?;
        Ok(Self {
            tileToFiles: tilesToFiles,
            currentIterator: None,
            nextTile: Some(first),
            currentTile: None,
            factory: Box::new(factory),
        })
    }

    pub fn starting_at(
        tilesToFiles: IlluminaFileMap,
        nextTile: i32,
        factory: impl Fn(Option<&Path>) -> Outcome<I> + 'static,
    ) -> Outcome<Self> {
        if !tilesToFiles.contains_key(&nextTile) {
            return Err(error(
                "java.lang.IllegalArgumentException",
                format!(
                    "NextTile ({nextTile}) is not contained by tilesToFiles ({}",
                    keys(&tilesToFiles)
                ),
            )
            .into());
        }
        Ok(Self {
            tileToFiles: tilesToFiles,
            currentIterator: None,
            nextTile: Some(nextTile),
            currentTile: None,
            factory: Box::new(factory),
        })
    }

    pub fn getTileOfNextCluster(&mut self) -> Outcome<i32> {
        self.maybeAdvance()?;
        Ok(self.currentTile.ok_or_else(exhausted)?)
    }

    #[doc(hidden)]
    pub fn advanceTile(&mut self) -> Outcome {
        let tile = self.nextTile.ok_or_else(|| {
            error(
                "java.util.NoSuchElementException",
                "No more tiles to advance!",
            )
        })?;
        self.close();
        let file = self.tileToFiles.get(&tile).cloned().flatten();
        // A failed open leaves the preceding, already closed iterator installed.
        let iterator = self.makeTileIterator(file.as_deref().map(|p| p.as_path()))?;
        self.currentIterator = Some(iterator);
        self.currentTile = Some(tile);
        self.nextTile = self
            .tileToFiles
            .range::<i32, _>((Bound::Excluded(tile), Bound::Unbounded))
            .next()
            .map(|(key, _)| **key);
        Ok(())
    }

    pub fn seekToTile(&mut self, oneBasedTileNumber: i32) -> Outcome {
        self.nextTile = Some(oneBasedTileNumber);
        if !self.tileToFiles.contains_key(&oneBasedTileNumber) {
            return Err(error(
                "picard.PicardException",
                format!(
                    "PerTileParser does not contain key({oneBasedTileNumber}) keys available ({})",
                    keys(&self.tileToFiles)
                ),
            )
            .into());
        }
        self.close();
        self.currentIterator = None;
        Ok(())
    }

    fn available(&mut self) -> Outcome<bool> {
        match self.currentIterator.as_mut() {
            Some(it) => it.hasNext(),
            None => Ok(false),
        }
    }

    pub fn maybeAdvance(&mut self) -> Outcome {
        if !self.hasNext()? {
            return Err(exhausted().into());
        }
        if !self.available()? {
            self.advanceTile()?;
        }
        Ok(())
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Outcome<I::Data> {
        self.maybeAdvance()?;
        self.currentIterator.as_mut().ok_or_else(exhausted)?.next()
    }

    pub fn remove(&self) -> Outcome {
        Err(unsupported().into())
    }

    pub fn hasNext(&mut self) -> Outcome<bool> {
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
        let map = &self.tileToFiles;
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
