//! Port of `picard/illumina/parser/IlluminaFileUtil.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

pub use super::pos_parser::SupportedIlluminaFormat;
use super::{
    fakers::{
        barcode_file_faker::BarcodeFileFaker, bcl_file_faker::BclFileFaker,
        clocs_file_faker::ClocsFileFaker, filter_file_faker::FilterFileFaker,
        locs_file_faker::LocsFileFaker, pos_file_faker::PosFileFaker,
    },
    multi_tile_bcl_file_util::MultiTileBclFileUtil,
    multi_tile_file_util::{MultiTileFilterFileUtil, MultiTileLocsFileUtil},
    parameterized_file_util::{FileUtil, ParameterizedFileUtil as Base, Pattern, SharedTiles},
    per_tile_file_util::PerTileFileUtil,
    per_tile_or_per_run_file_util::PerTileOrPerRunFileUtil,
    per_tile_parser::null,
    per_tile_per_cycle_file_util::PerTilePerCycleFileUtil,
    readers::{
        m_map_backed_iterator_factory::{absolute_path, file_path},
        tile_metrics_out_reader::TileMetricsOutReader,
    },
};
use SupportedIlluminaFormat as Format;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    collections::{BTreeSet, HashSet},
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
};

type Shared<T> = Rc<RefCell<T>>;
fn shared<T>(value: T) -> Shared<T> {
    Rc::new(RefCell::new(value))
}
fn error(class: &'static str, message: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into().into()),
    }
}
fn picard(message: impl Into<String>) -> JavaException {
    error("picard.PicardException", message)
}
fn parent(p: &Path) -> Option<PathBuf> {
    // File.getParentFile preserves parent components such as a trailing
    // "/." in the parent path. Path::parent normalizes those components.
    if let Some(s) = p.to_str() {
        if s == "/" {
            return None;
        }
        let i = s.rfind('/')?;
        return Some(PathBuf::from(&s[..i.max(1)]));
    }
    p.parent()
        .filter(|d| !d.as_os_str().is_empty())
        .map(Path::to_owned)
}

pub struct CbclUtility {
    parent: Base,
    basecallDir: PathBuf,
}
impl CbclUtility {
    pub fn filesAvailable(&self) -> JResult<bool> {
        IlluminaFileUtil::hasCbcls(Some(&self.basecallDir), self.parent.lane)
    }
    pub fn verify(
        &self,
        _tiles: Option<&[Option<i32>]>,
        _cycles: Option<&[i32]>,
    ) -> JResult<Vec<String>> {
        Err(error(
            "java.lang.UnsupportedOperationException",
            "`verify()` is not implemented for CBCLs",
        ))
    }
    pub fn fakeFiles(
        &mut self,
        _tiles: Option<&[Option<i32>]>,
        _cycles: Option<&[i32]>,
        _format: Option<Format>,
    ) -> JResult<Vec<String>> {
        Err(error(
            "java.lang.UnsupportedOperationException",
            "`fakeFiles()` is not implemented for CBCLs",
        ))
    }
    pub fn checkTileCount(&self) -> bool {
        false
    }
}

/// The cached value keeps its concrete type for the provider factory.
/// Different per-tile formats use separate instances of the same type.
pub enum Utility {
    Bcl(PerTilePerCycleFileUtil),
    Cbcl(CbclUtility),
    Locs(PerTileOrPerRunFileUtil),
    PerTile(PerTileFileUtil),
    MultiTileFilter(MultiTileFilterFileUtil),
    MultiTileLocs(MultiTileLocsFileUtil),
    MultiTileBcl(MultiTileBclFileUtil),
}
impl Deref for Utility {
    type Target = Base;
    fn deref(&self) -> &Base {
        match self {
            Self::Bcl(v) => v,
            Self::Cbcl(v) => &v.parent,
            Self::Locs(v) => v,
            Self::PerTile(v) => v,
            Self::MultiTileFilter(v) => v,
            Self::MultiTileLocs(v) => v,
            Self::MultiTileBcl(v) => v,
        }
    }
}
impl DerefMut for Utility {
    fn deref_mut(&mut self) -> &mut Base {
        match self {
            Self::Bcl(v) => v,
            Self::Cbcl(v) => &mut v.parent,
            Self::Locs(v) => v,
            Self::PerTile(v) => v,
            Self::MultiTileFilter(v) => v,
            Self::MultiTileLocs(v) => v,
            Self::MultiTileBcl(v) => v,
        }
    }
}
impl Utility {
    pub fn getTiles(&self) -> Option<SharedTiles> {
        let list = match self {
            Self::MultiTileFilter(v) => v.getTiles(),
            Self::MultiTileLocs(v) => v.getTiles(),
            Self::MultiTileBcl(v) => v.getTiles(),
            _ => return self.deref().getTiles(),
        };
        Some(shared(list.into_iter().map(Some).collect()))
    }
    pub fn setTilesForPerRunFile(&mut self, tiles: Option<SharedTiles>) -> JResult<()> {
        match self {
            Self::Locs(v) => v.setTilesForPerRunFile(tiles),
            _ => {
                self.deref_mut().setTilesForPerRunFile(tiles);
                Ok(())
            }
        }
    }
    pub fn checkTileCount(&self) -> bool {
        match self {
            Self::Cbcl(v) => v.checkTileCount(),
            Self::Locs(v) => v.checkTileCount(),
            _ => self.deref().checkTileCount(),
        }
    }
    pub fn filesAvailable(&self) -> JResult<bool> {
        match self {
            Self::Bcl(v) => v.filesAvailable(),
            Self::Cbcl(v) => v.filesAvailable(),
            Self::Locs(v) => Ok(v.filesAvailable()),
            Self::PerTile(v) => Ok(v.filesAvailable()),
            Self::MultiTileFilter(v) => Ok(v.filesAvailable()),
            Self::MultiTileLocs(v) => Ok(v.filesAvailable()),
            Self::MultiTileBcl(v) => Ok(v.filesAvailable()),
        }
    }
    pub fn verify(
        &self,
        tiles: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
    ) -> JResult<Vec<String>> {
        match self {
            Self::Bcl(v) => v.verify(tiles, cycles),
            Self::Cbcl(v) => v.verify(tiles, cycles),
            Self::Locs(v) => v.verify(tiles, cycles),
            Self::PerTile(v) => v.verify(tiles, cycles),
            Self::MultiTileFilter(v) => v.verify(tiles, cycles),
            Self::MultiTileLocs(v) => v.verify(tiles, cycles),
            Self::MultiTileBcl(v) => v.verify(tiles, cycles),
        }
    }
    pub fn fakeFiles(
        &mut self,
        tiles: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
        format: Option<Format>,
    ) -> JResult<Vec<String>> {
        match self {
            Self::Bcl(v) => v.fakeFiles(tiles, cycles, format),
            Self::Cbcl(v) => v.fakeFiles(tiles, cycles, format),
            Self::Locs(v) => v.fakeFiles(tiles, cycles, format),
            Self::PerTile(v) => v.fakeFiles(tiles, cycles, format),
            Self::MultiTileFilter(v) => v.fakeFiles(tiles, cycles, format),
            Self::MultiTileLocs(v) => v.fakeFiles(tiles, cycles, format),
            Self::MultiTileBcl(v) => v.fakeFiles(tiles, cycles, format),
        }
    }
}

pub struct IlluminaFileUtil {
    basecallLaneDir: PathBuf,
    intensityLaneDir: PathBuf,
    basecallDir: PathBuf,
    barcodeDir: Option<PathBuf>,
    intensityDir: PathBuf,
    lane: i32,
    tileMetricsOut: PathBuf,
    utils: [Option<Shared<Utility>>; 10],
}

impl IlluminaFileUtil {
    pub const CYCLE_SUBDIRECTORY_PATTERN: &'static str = r"^C(\d+)\.1$";
    pub fn new(base: Option<&Path>, lane: i32) -> JResult<Self> {
        Self::with_barcodes(base, None, lane)
    }
    pub fn with_barcodes(base: Option<&Path>, barcodes: Option<&Path>, lane: i32) -> JResult<Self> {
        let missing = |arg| {
            null(&format!(
                r#"Cannot invoke "java.io.File.getParentFile()" because "{arg}" is null"#
            ))
        };
        let basecallDir = file_path(base.ok_or_else(|| missing("basecallDir"))?);
        let intensityDir = parent(&basecallDir).ok_or_else(|| missing("this.intensityDir"))?;
        let data = parent(&intensityDir).ok_or_else(|| missing("dataDir"))?;
        let laneName = Self::longLaneStr(lane);
        Ok(Self {
            basecallLaneDir: basecallDir.join(&laneName),
            intensityLaneDir: intensityDir.join(&laneName),
            basecallDir,
            barcodeDir: barcodes.map(file_path),
            intensityDir,
            lane,
            tileMetricsOut: parent(&data)
                .unwrap_or_default()
                .join("InterOp/TileMetricsOut.bin"),
            utils: std::array::from_fn(|_| None),
        })
    }

    pub fn getLane(&self) -> i32 {
        self.lane
    }

    pub fn getUtil(&mut self, format: Option<Format>) -> JResult<Shared<Utility>> {
        let format=format.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.IlluminaFileUtil$SupportedIlluminaFormat.ordinal()" because "format" is null"#))?;
        let slot = format as usize;
        if let Some(value) = &self.utils[slot] {
            return Ok(value.clone());
        }
        let lane = self.lane;
        let base = Some(self.basecallLaneDir.as_path());
        let intensity = Some(self.intensityLaneDir.as_path());
        let value = match format {
            Format::Bcl => {
                let create = |ext| {
                    PerTilePerCycleFileUtil::new(
                        Some(ext),
                        base,
                        Some(shared(BclFileFaker::default())),
                        lane,
                    )
                };
                let plain = create(".bcl")?;
                let gzip = create(".bcl.gz")?;
                match (plain.filesAvailable()?, gzip.filesAvailable()?) {
                    (true, true) => {
                        return Err(picard(format!(
                            "Not all BCL files in {} have the same extension!",
                            absolute_path(&self.basecallLaneDir).display()
                        )));
                    }
                    (false, true) => Utility::Bcl(gzip),
                    (_, false) => Utility::Bcl(plain),
                }
            }
            Format::Cbcl => Utility::Cbcl(CbclUtility {
                // The anonymous utility has a different pattern from hasCbcls.
                parent: Base::with_pattern(
                    Some("L(//d+)_(//d+)"),
                    Some(".cbcl"),
                    base,
                    None,
                    lane,
                )?,
                basecallDir: self.basecallDir.clone(),
            }),
            Format::Locs => Utility::Locs(PerTileOrPerRunFileUtil::new(
                Some(".locs"),
                intensity,
                Some(shared(LocsFileFaker::default())),
                lane,
            )?),
            Format::Clocs => Utility::PerTile(PerTileFileUtil::new(
                Some(".clocs"),
                intensity,
                Some(shared(ClocsFileFaker::default())),
                lane,
            )?),
            Format::Pos => Utility::PerTile(PerTileFileUtil::new(
                Some("_pos.txt"),
                Some(&self.intensityDir),
                Some(shared(PosFileFaker::default())),
                lane,
            )?),
            Format::Filter => Utility::PerTile(PerTileFileUtil::new(
                Some(".filter"),
                base,
                Some(shared(FilterFileFaker::default())),
                lane,
            )?),
            Format::Barcode => Utility::PerTile(PerTileFileUtil::with_skip(
                Some("_barcode.txt"),
                Some(self.barcodeDir.as_deref().unwrap_or(&self.basecallDir)),
                Some(shared(BarcodeFileFaker::default())),
                lane,
                false,
            )?),
            Format::MultiTileFilter => {
                Utility::MultiTileFilter(MultiTileFilterFileUtil::new(base, lane)?)
            }
            Format::MultiTileLocs => {
                Utility::MultiTileLocs(MultiTileLocsFileUtil::new(intensity, base, lane)?)
            }
            Format::MultiTileBcl => Utility::MultiTileBcl(MultiTileBclFileUtil::new(base, lane)?),
        };
        let entry = shared(value);
        self.utils[slot] = Some(entry.clone());
        Ok(entry)
    }

    pub fn getExpectedTiles(&self) -> JResult<Vec<i32>> {
        IOUtil::assertFileIsReadable(&self.tileMetricsOut)
            .map_err(|e| error(e.className(), e.getMessage()))?;
        let mut tiles = BTreeSet::new();
        let mut reader = TileMetricsOutReader::new(Some(&self.tileMetricsOut))?;
        while reader.hasNext() {
            let metric = reader.next()?;
            if metric.getLaneNumber() == self.lane {
                tiles.insert(metric.getTileNumber());
            }
        }
        Ok(tiles.into_iter().collect())
    }
    pub fn getActualTiles(&mut self, formats: Option<&[Option<Format>]>) -> JResult<SharedTiles> {
        let formats =
            formats.ok_or_else(|| picard("Format list provided to getTiles was null!"))?;
        if formats.is_empty() {
            return Err(picard(
                "0 Formats were specified.  You need to specify at least SupportedIlluminaFormat to use getTiles",
            ));
        }
        let mut utils = Vec::new();
        // Complete construction before validation, preserving the cache
        // and any later constructor failure in the original stream order.
        for &format in formats {
            let item = self.getUtil(format)?;
            if item.borrow().checkTileCount() {
                utils.push(item);
            }
        }
        let Some(first) = utils.first() else {
            return Ok(shared(Vec::new()));
        };
        let expected = first.borrow().getTiles().ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.size()" because "expectedTiles" is null"#)
        })?;
        let keys = expected.borrow().iter().copied().collect::<HashSet<_>>();
        for item in &utils {
            let values=item.borrow().getTiles().ok_or_else(||null(r#"Cannot invoke "java.util.List.size()" because the return value of "picard.illumina.parser.ParameterizedFileUtil.getTiles()" is null"#))?;
            let list = values.borrow();
            if list.len() != expected.borrow().len() || !list.iter().all(|t| keys.contains(t)) {
                let details = self.summarizeTileCounts(Some(formats))?;
                return Err(picard(format!(
                    "Formats do not have the same number of tiles! {details}"
                )));
            }
        }
        Ok(expected)
    }

    pub fn tileMetricsOut(&self) -> &Path {
        &self.tileMetricsOut
    }
    pub fn longLaneStr(lane: i32) -> String {
        format!("L{:0>3}", lane.to_string())
    }
    pub fn liToStr(values: Option<&[Option<i32>]>) -> JResult<String> {
        let values = values.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.isEmpty()" because "intList" is null"#)
        })?;
        Ok(values
            .iter()
            .map(|v| v.map_or_else(|| "null".into(), |i| i.to_string()))
            .collect::<Vec<_>>()
            .join(", "))
    }
    pub fn summarizeTileCounts(&mut self, formats: Option<&[Option<Format>]>) -> JResult<String> {
        let formats = formats.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.get(int)" because "formats" is null"#)
        })?;
        let first = formats.first().ok_or_else(|| {
            error(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        // Picard initializes the text from the first format, then loops
        // over every format including the same first entry.
        let mut pieces = Vec::new();
        for &format in std::iter::once(first).chain(formats) {
            let item = self.getUtil(format)?;
            let util = item.borrow();
            let tiles = util.getTiles();
            let tiles = tiles.as_ref().map(|v| v.borrow());
            let numbers = Self::liToStr(tiles.as_ref().map(|v| v.as_slice()))?;
            pieces.push(format!(
                "{}({numbers})",
                util.extension.as_deref().unwrap_or("null")
            ));
        }
        Ok(pieces.join(", "))
    }
    pub fn hasCbcls(base: Option<&Path>, lane: i32) -> JResult<bool> {
        let lane = Self::longLaneStr(lane);
        let parent = base.map(file_path);
        let path = match parent.as_deref() {
            None => PathBuf::from(&lane),
            Some(p) if p.as_os_str().is_empty() => Path::new("/").join(&lane),
            Some(p) => p.join(&lane),
        };
        let pattern = Pattern::compile(Self::CYCLE_SUBDIRECTORY_PATTERN)?;
        let cycles = Base::getFilesMatchingRegexp(Some(&path), Some(&pattern))?.unwrap_or_default();
        let files = Pattern::compile(&format!(r"^{lane}_(\d{{1,5}}).cbcl$"))?;
        let mut found = false;
        for cycle in cycles {
            // A bad directory still throws after a previous match.
            let listing =
                Base::getFilesMatchingRegexp(Some(&cycle), Some(&files))?.ok_or(JavaException {
                    class: "java.lang.NullPointerException",
                    message: None,
                })?;
            found |= !listing.is_empty();
        }
        Ok(found)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const DIR: &str = "sample_reads/Data/Intensities/BaseCalls";
    #[test]
    fn padding_counts_the_sign_and_accepts_long_lanes() {
        for (lane, name) in [(-1, "L0-1"), (0, "L000"), (1, "L001"), (1000, "L1000")] {
            assert_eq!(IlluminaFileUtil::longLaneStr(lane), name);
        }
    }
    #[test]
    fn cached_utilities_retain_list_identity() {
        let mut u = IlluminaFileUtil::new(Some(Path::new(DIR)), 1).unwrap();
        let filter = u.getUtil(Some(Format::Filter)).unwrap();
        let list = shared(vec![Some(8), Some(8), None]);
        filter.borrow_mut().setTiles(Some(list.clone()));
        assert!(Rc::ptr_eq(
            &filter,
            &u.getUtil(Some(Format::Filter)).unwrap()
        ));
        let actual = u.getActualTiles(Some(&[Some(Format::Filter)])).unwrap();
        assert!(Rc::ptr_eq(&list, &actual));
        assert_eq!(
            u.tileMetricsOut(),
            Path::new("sample_reads/InterOp/TileMetricsOut.bin")
        );
    }
    #[test]
    fn mismatch_repeats_first_format_and_preserves_caller_order() {
        let mut u = IlluminaFileUtil::new(Some(Path::new(DIR)), 1).unwrap();
        let filter = u.getUtil(Some(Format::Filter)).unwrap();
        let pos = u.getUtil(Some(Format::Pos)).unwrap();
        filter
            .borrow_mut()
            .setTiles(Some(shared(vec![Some(5), Some(1)])));
        pos.borrow_mut().setTiles(Some(shared(vec![Some(3)])));
        let error = u
            .getActualTiles(Some(&[Some(Format::Filter), Some(Format::Pos)]))
            .unwrap_err();
        assert_eq!(
            error.message.unwrap().to_string(),
            "Formats do not have the same number of tiles! .filter(5, 1), .filter(5, 1), _pos.txt(3)"
        );
    }
    #[test]
    fn cbcl_does_not_participate_in_tile_counts() {
        let mut u = IlluminaFileUtil::new(Some(Path::new(DIR)), 1).unwrap();
        let tiles = u.getActualTiles(Some(&[Some(Format::Cbcl)])).unwrap();
        assert!(tiles.borrow().is_empty());
        let cbcl = u.getUtil(Some(Format::Cbcl)).unwrap();
        assert_eq!(
            cbcl.borrow().verify(None, None).unwrap_err().class,
            "java.lang.UnsupportedOperationException"
        );
    }
}
