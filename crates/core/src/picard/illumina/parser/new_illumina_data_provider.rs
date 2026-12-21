//! Port of `picard/illumina/parser/NewIlluminaDataProvider.java` (owner: T33A).
#![allow(non_snake_case)]
use super::{
    base_illumina_data_provider::BaseIlluminaDataProvider as Base,
    cluster_data::ClusterData,
    illumina_file_map::{IlluminaFileMap, integer},
    output_mapping::OutputMapping,
    readers::{
        abstract_illumina_position_file_reader::{PositionReader, S_LOCS_FILE},
        barcode_file_reader::BarcodeFileReader,
        cbcl_reader::{CbclFailure, CbclReader},
        locs_file_reader::LocsFileReader,
        m_map_backed_iterator_factory::file_path,
    },
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::{
    lang::throwable::{JResult, JavaException},
    util::regex::pattern::Pattern,
};
use std::{
    cell::RefCell,
    collections::{BTreeMap, BTreeSet},
    ops::Bound,
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

type ResultOf<T> = Result<T, CbclFailure>;
const PICARD: &str = "picard.PicardException";
const MISSING_LIST: &str = r#"Cannot read the array length because "<parameter1>" is null"#;
fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn null(message: &str) -> JavaException {
    error("java.lang.NullPointerException", message)
}
fn listing(dir: Option<&Path>, expression: &str, missing: &str) -> JResult<Vec<PathBuf>> {
    let pattern = Pattern::compile(expression)?;
    let dir = dir.ok_or_else(|| {
        null(concat!(
            r#"Cannot invoke "java.io.File.listFiles(java.io.FilenameFilter)" "#,
            r#"because "directory" is null"#
        ))
    })?;
    let mut failure = None;
    let files = IOUtil::getFilesMatchingRegexp(dir, |name| match pattern.matches(name) {
        Ok(m) => m.is_some(),
        Err(e) => {
            failure.get_or_insert(e);
            false
        }
    });
    if let Some(e) = failure {
        return Err(e);
    }
    files.ok_or_else(|| null(missing))
}
fn tile_order(tiles: Option<&[Option<i32>]>) -> JResult<BTreeSet<i32>> {
    let tiles = tiles.ok_or_else(|| {
        null(r#"Cannot invoke "java.util.List.stream()" because "requestedTiles" is null"#)
    })?;
    // The input first passes through the string comparator and then into
    // a TreeSet with natural integer order. Sorting affects null diagnostics.
    if let Some(i) = tiles.iter().position(Option::is_none) {
        return Err(null(if tiles.len() == 1 {
            r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "<parameter1>" is null"#
        } else if i == 0 && tiles[1].is_some() {
            r#"Cannot invoke "java.lang.Integer.toString()" because "integer2" is null"#
        } else {
            r#"Cannot invoke "java.lang.Integer.toString()" because "integer1" is null"#
        }));
    }
    Ok(tiles.iter().flatten().copied().collect())
}
fn name_tile(path: &Path) -> JResult<Option<i32>> {
    Base::fileToTile(path.file_name().and_then(|s| s.to_str()))
}

pub struct NewIlluminaDataProvider {
    pub base: Base,
    pub currentTile: Option<i32>,
    readers: BTreeMap<i32, CbclReader>,
    barcode_files: BTreeMap<Option<i32>, BarcodeFileReader>,
    tile_order: BTreeSet<i32>,
}

impl NewIlluminaDataProvider {
    pub fn new(
        mapping: Option<&OutputMapping>,
        basecalls: Option<&Path>,
        barcodes: Option<&Path>,
        lane: i32,
        requested: Option<&[Option<i32>]>,
    ) -> ResultOf<Self> {
        let base = Base::new(lane, mapping)?;
        let mapping = mapping.expect("Base checked outputMapping");
        let tile_order = tile_order(requested)?;
        let first = tile_order.first().copied().ok_or(JavaException {
            class: "java.util.NoSuchElementException",
            message: None,
        })?;
        let lane_name = format!("L{:0>3}", lane.to_string());
        let dir = basecalls.map(file_path);
        let lane_dir = match dir.as_deref() {
            Some(path) if path.as_os_str().is_empty() => Path::new("/").join(&lane_name),
            Some(path) => path.join(&lane_name),
            None => PathBuf::from(&lane_name),
        };
        let mut files = Vec::new();
        for cycle in listing(Some(&lane_dir), r"^C(\d+)\.1$", MISSING_LIST)? {
            let expr = format!(r"^{lane_name}_(\d{{1,5}}).cbcl$");
            files.extend(listing(Some(&cycle), &expr, MISSING_LIST)?);
        }
        if files.is_empty() {
            return Err(error(PICARD, "No CBCL files found.").into());
        }
        IOUtil::assertFilesAreReadable(&files).map_err(|e| error(e.className(), e.getMessage()))?;
        let cbcls = files
            .into_iter()
            .map(|p| Some(Arc::new(p)))
            .collect::<Vec<_>>();
        let dir = dir.as_deref().ok_or_else(|| {
            null(concat!(
                r#"Cannot invoke "java.io.File.getParentFile()" "#,
                r#"because "basecallDirectory" is null"#
            ))
        })?;
        let loc_file = dir
            .parent()
            .unwrap_or_else(|| Path::new(""))
            .join(S_LOCS_FILE);
        IOUtil::assertFileIsReadable(&loc_file)
            .map_err(|e| error(e.className(), e.getMessage()))?;
        let mut loc_reader = LocsFileReader::new(&loc_file)?;
        let mut rows = Vec::new();
        while loc_reader.has_next()? {
            rows.push(Some(Rc::new(loc_reader.next()?)));
        }
        loc_reader.close();
        let locs = Rc::new(RefCell::new(rows));
        if lane < 0 {
            return Err(error(PICARD, format!("Lane ({lane}) cannot be negative")).into());
        }
        // ParameterizedFileUtil.escapePeriods uses a Java replacement
        // string that leaves these dots as regex wildcards.
        let barcode_expr = format!(r"^s_{lane}_(\d{{1,5}})_barcode.txt(\.gz|\.bz2)?$");
        let barcode_paths = listing(
            barcodes,
            &barcode_expr,
            r#"Cannot read the array length because "<local13>" is null"#,
        )?;
        let mut barcode_files = BTreeMap::new();
        for path in barcode_paths {
            barcode_files.insert(name_tile(&path)?, BarcodeFileReader::new(Some(&path))?);
        }
        let filter_expr = format!(r"^s_{lane}_(\d{{1,5}}).filter$");
        let filter_paths = listing(
            Some(&lane_dir),
            &filter_expr,
            r#"Cannot read the array length because "<parameter1>" is null"#,
        )?;
        IOUtil::assertFilesAreReadable(&filter_paths)
            .map_err(|e| error(e.className(), e.getMessage()))?;
        let mut filters = IlluminaFileMap::new();
        for path in filter_paths {
            if let Some(tile) = name_tile(&path)? {
                filters.insert(integer(tile), Some(Arc::new(path)));
            }
        }
        let filters = Rc::new(RefCell::new(filters));
        let mut readers = BTreeMap::new();
        // Construction (and the first validation error) follows the caller's
        // list before iteration in numeric order.
        for &tile in requested.unwrap_or_default().iter().flatten() {
            let reader = CbclReader::new(
                Some(&cbcls),
                Some(filters.clone()),
                Some(mapping.get_output_read_lengths()),
                tile,
                Some(locs.clone()),
                Some(Rc::new(RefCell::new(mapping.get_output_cycles()?))),
            )?;
            readers.insert(tile, reader);
        }
        Ok(Self {
            base,
            currentTile: Some(first),
            readers,
            barcode_files,
            tile_order,
        })
    }

    pub fn close(&mut self) -> JResult<()> {
        for reader in self.readers.values_mut() {
            reader.clear();
            reader.close();
        }
        for reader in self.barcode_files.values_mut() {
            reader.close()?;
        }
        Ok(())
    }
    pub fn seekToTile(&mut self, tile: Option<i32>) {
        self.currentTile = tile;
    }

    fn reader(&mut self, method: &str) -> JResult<&mut CbclReader> {
        self.currentTile.and_then(|tile|self.readers.get_mut(&tile)).ok_or_else(||null(&format!(
            "Cannot invoke \"picard.illumina.parser.readers.CbclReader.{method}()\" because the return value of \"java.util.Map.get(Object)\" is null"
        )))
    }
    pub fn hasNext(&mut self) -> ResultOf<bool> {
        Ok(
            self.reader("hasNext")?.hasNext()?
                || self.currentTile < self.tile_order.last().copied(),
        )
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> ResultOf<Option<ClusterData>> {
        if !self.reader("hasNext")?.hasNext()? {
            let current = self.currentTile.expect("reader found current tile");
            let higher = self
                .tile_order
                .range((Bound::Excluded(current), Bound::Unbounded))
                .next()
                .copied();
            self.seekToTile(higher);
        }
        let Some(data) = self.reader("next")?.next()? else {
            return Ok(None);
        };
        let mut cluster = ClusterData::from_types(&self.base.outputReadTypes);
        cluster.set_lane(self.base.lane);
        cluster.set_tile(data.get_tile());
        if let Some(barcode) = self.barcode_files.get_mut(&Some(data.get_tile())) {
            cluster.set_matched_barcode(barcode.next()?);
        }
        self.base
            .addReadDataCbcl(Some(&mut cluster), self.base.numReads, Some(&data))?;
        Ok(Some(cluster))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn numeric_tree_order_and_deduplication_follow_the_preliminary_sort() {
        let tiles = [Some(22), Some(102), Some(3), Some(22), Some(-1)];
        assert_eq!(
            tile_order(Some(&tiles))
                .unwrap()
                .into_iter()
                .collect::<Vec<_>>(),
            [-1, 3, 22, 102]
        );
    }
    #[test]
    fn first_null_comparison_distinguishes_the_receiving_integer() {
        for (list, receiver) in [
            (&[None][..], "<parameter1>"),
            (&[None, Some(1)], "integer2"),
            (&[Some(1), None], "integer1"),
            (&[None, None], "integer1"),
        ] {
            let e = tile_order(Some(list)).unwrap_err();
            assert_eq!(e.class, "java.lang.NullPointerException");
            assert!(e.message.unwrap().to_string().contains(receiver));
        }
    }
    #[test]
    fn null_and_empty_tile_requests_fail_before_directory_discovery() {
        use super::super::read_structure::ReadStructure;
        let mapping = OutputMapping::new(Some(&ReadStructure::parse(Some("2T")).unwrap())).unwrap();
        for (list, kind) in [
            (None, "java.lang.NullPointerException"),
            (Some(&[][..]), "java.util.NoSuchElementException"),
        ] {
            let Err(CbclFailure::Java(e)) =
                NewIlluminaDataProvider::new(Some(&mapping), None, None, 1, list)
            else {
                panic!("expected tile failure")
            };
            assert_eq!(e.class, kind);
        }
    }
}
