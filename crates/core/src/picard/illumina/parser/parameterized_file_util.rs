//! Port of `picard/illumina/parser/ParameterizedFileUtil.java` (owner: T33A).
#![allow(non_snake_case, non_upper_case_globals)]

use super::{
    fakers::file_faker::FileFaker,
    illumina_file_map::{IlluminaFileMap, integer},
    per_tile_parser::null,
    pos_parser::SupportedIlluminaFormat,
    readers::m_map_backed_iterator_factory::file_path,
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::{
    integer::parseInt,
    throwable::{JResult, JavaException},
};
pub use rupicard_jdk::java::util::regex::pattern::Pattern;
use std::{
    cell::RefCell,
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};

pub type SharedTiles = Rc<RefCell<Vec<Option<i32>>>>;
pub type SharedFaker = Rc<RefCell<dyn FileFaker>>;

pub trait FileUtil {
    fn filesAvailable(&self) -> bool;
    fn verify(
        &self,
        expectedTiles: Option<&[Option<i32>]>,
        expectedCycles: Option<&[i32]>,
    ) -> JResult<Vec<String>>;
    fn fakeFiles(
        &mut self,
        expectedTiles: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
        format: Option<SupportedIlluminaFormat>,
    ) -> JResult<Vec<String>>;
}

pub struct ParameterizedFileUtil {
    pub extension: Option<String>,
    pub matchPattern: Pattern,
    pub pattern_string: String,
    pub lane: i32,
    pub tiles: Option<SharedTiles>,
    pub base: Option<PathBuf>,
    pub faker: Option<SharedFaker>,
    pub skipEmptyFiles: bool,
}

// The two private constructors populate the fields before a public
// constructor chooses and compiles a pattern.
struct Fields {
    extension: Option<String>,
    base: Option<PathBuf>,
    faker: Option<SharedFaker>,
    lane: i32,
    skipEmptyFiles: bool,
}
impl Fields {
    fn with_pattern(self, pattern: String) -> JResult<ParameterizedFileUtil> {
        Ok(ParameterizedFileUtil {
            extension: self.extension,
            matchPattern: Pattern::compile(&pattern)?,
            pattern_string: pattern,
            lane: self.lane,
            tiles: None,
            base: self.base,
            faker: self.faker,
            skipEmptyFiles: self.skipEmptyFiles,
        })
    }
}

impl ParameterizedFileUtil {
    pub const PER_TILE_PATTERN_STRING: &'static str = r"s_(\d+)_(\d{1,5})";
    pub const DefaultSkipEmptyFiles: bool = true;

    pub fn with_skip(
        laneTileRegex: bool,
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<SharedFaker>,
        lane: i32,
        skipEmptyFiles: bool,
    ) -> JResult<Self> {
        let fields = Self::fields_with_skip(extension, base, faker, lane, skipEmptyFiles);
        let regex = if laneTileRegex {
            let suffix = Self::processTxtExtension(extension)?;
            Self::makeLaneTileRegex(Some(&suffix), lane)?
        } else {
            Self::makeLaneRegex(extension, lane)
        };
        fields.with_pattern(Self::escapePeriods(Some(&regex))?)
    }

    pub fn new(
        laneTileRegex: bool,
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<SharedFaker>,
        lane: i32,
    ) -> JResult<Self> {
        Self::with_skip(
            laneTileRegex,
            extension,
            base,
            faker,
            lane,
            Self::DefaultSkipEmptyFiles,
        )
    }

    pub fn with_pattern(
        pattern: Option<&str>,
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<SharedFaker>,
        lane: i32,
    ) -> JResult<Self> {
        let fields = Self::fields(extension, base, faker, lane);
        let regex = pattern.ok_or_else(|| {
            null(r#"Cannot invoke "String.isEmpty()" because "this.pattern" is null"#)
        })?;
        fields.with_pattern(regex.to_owned())
    }

    fn fields(
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<SharedFaker>,
        lane: i32,
    ) -> Fields {
        Self::fields_with_skip(extension, base, faker, lane, Self::DefaultSkipEmptyFiles)
    }

    fn fields_with_skip(
        extension: Option<&str>,
        base: Option<&Path>,
        faker: Option<SharedFaker>,
        lane: i32,
        skipEmptyFiles: bool,
    ) -> Fields {
        Fields {
            extension: extension.map(str::to_owned),
            base: base.map(file_path),
            faker,
            lane,
            skipEmptyFiles,
        }
    }

    pub fn getTiles(&self) -> Option<SharedTiles> {
        self.tiles.clone()
    }

    pub fn fileToTile(&self, fileName: Option<&str>) -> JResult<Option<i32>> {
        let name = fileName.ok_or_else(|| {
            null(r#"Cannot invoke "java.lang.CharSequence.length()" because "this.text" is null"#)
        })?;
        let Some(matches) = self.matchPattern.matches(name)? else {
            return Ok(None);
        };
        let group = matches.get(1).ok_or_else(|| JavaException {
            class: "java.lang.IndexOutOfBoundsException",
            message: Some("No group 1".into()),
        })?;
        parseInt(group.as_ref()).map(Some)
    }

    pub fn makeLaneTileRegex(fileNameEndPattern: Option<&str>, lane: i32) -> JResult<String> {
        if lane < 0 {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(format!("Lane ({lane}) cannot be negative").into()),
            });
        }
        Ok(format!(
            r"^s_{lane}_(\d{{1,5}}){}$",
            fileNameEndPattern.unwrap_or("null")
        ))
    }

    pub fn makeLaneRegex(fileNameEndPattern: Option<&str>, lane: i32) -> String {
        format!("^s_{lane}{}$", fileNameEndPattern.unwrap_or("null"))
    }

    pub fn escapePeriods(preEscaped: Option<&str>) -> JResult<String> {
        // Java Matcher consumes the replacement backslash and inserts a
        // literal period in the pattern string, leaving a regex wildcard.
        preEscaped.map(str::to_owned).ok_or_else(|| {
            null(
                r#"Cannot invoke "String.replaceAll(String, String)" because "preEscaped" is null"#,
            )
        })
    }

    pub fn processTxtExtension(fileNameEndPattern: Option<&str>) -> JResult<String> {
        let suffix = fileNameEndPattern.ok_or_else(|| {
            null(r#"Cannot invoke "String.endsWith(String)" because "fileNameEndPattern" is null"#)
        })?;
        Ok(if suffix.ends_with(".txt") {
            format!(r"{suffix}(\.gz|\.bz2)?")
        } else {
            suffix.to_owned()
        })
    }

    /// IOUtil uses File.listFiles order, including directories. A null
    /// pattern is dereferenced only if the filename filter is actually run.
    pub fn getFilesMatchingRegexp(
        directory: Option<&Path>,
        pattern: Option<&Pattern>,
    ) -> JResult<Option<Vec<PathBuf>>> {
        let directory=directory.ok_or_else(||null(
            r#"Cannot invoke "java.io.File.listFiles(java.io.FilenameFilter)" because "directory" is null"#))?;
        let mut failed = None;
        let listing = IOUtil::getFilesMatchingRegexp(file_path(directory), |name| {
            if failed.is_some() {
                return false;
            }
            let result=pattern.ok_or_else(||null(
                r#"Cannot invoke "java.util.regex.Pattern.matcher(java.lang.CharSequence)" because "this.val$regexp" is null"#))
                .and_then(|pattern|pattern.matches(name));
            match result {
                Ok(captures) => captures.is_some(),
                Err(e) => {
                    failed = Some(e);
                    false
                }
            }
        });
        if let Some(error) = failed {
            return Err(error);
        }
        Ok(listing)
    }

    fn checked_files(
        baseDirectory: Option<&Path>,
        pattern: Option<&Pattern>,
    ) -> JResult<Vec<PathBuf>> {
        let dir = baseDirectory.ok_or_else(|| {
            null(r#"Cannot invoke "java.io.File.exists()" because "baseDirectory" is null"#)
        })?;
        let dir = file_path(dir);
        if !dir.exists() {
            return Ok(Vec::new());
        }
        IOUtil::assertDirectoryIsReadable(&dir).map_err(|e| JavaException {
            class: e.className(),
            message: Some(e.getMessage().into()),
        })?;
        Self::getFilesMatchingRegexp(Some(&dir), pattern)?
            .ok_or_else(|| null(r#"Cannot read the array length because "files" is null"#))
    }

    pub fn getRunFile(
        &self,
        baseDirectory: Option<&Path>,
        pattern: Option<&Pattern>,
    ) -> JResult<Option<PathBuf>> {
        let mut files = Self::checked_files(baseDirectory, pattern)?;
        Ok(if files.len() == 1 { files.pop() } else { None })
    }

    pub fn getTiledFiles(
        &self,
        baseDirectory: Option<&Path>,
        pattern: Option<&Pattern>,
    ) -> JResult<IlluminaFileMap> {
        let mut map = IlluminaFileMap::new();
        for file in Self::checked_files(baseDirectory, pattern)? {
            if self.skipEmptyFiles && file.metadata().map_or(0, |m| m.len()) == 0 {
                continue;
            }
            // The listing uses the supplied pattern. Tile extraction always
            // uses the object's own pattern. Equal tiles keep the last file.
            let name = file.file_name().unwrap_or_default().to_string_lossy();
            let key=self.fileToTile(Some(&name))?.ok_or_else(||{
                // Inserting the first TreeMap key compares it with itself.
                if map.is_empty(){
                    null(r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "<parameter1>" is null"#)
                }else{JavaException{class:"java.lang.NullPointerException",message:None}}
            })?;
            map.insert(integer(key), Some(Arc::new(file)));
        }
        Ok(map)
    }

    pub fn setTiles(&mut self, tiles: Option<SharedTiles>) {
        self.tiles = tiles;
    }
    pub fn setTilesForPerRunFile(&mut self, _tiles: Option<SharedTiles>) {}
    pub fn checkTileCount(&self) -> bool {
        true
    }
    pub fn makeBarcodeRegex(lane: i32) -> JResult<String> {
        Self::makeLaneTileRegex(Some(r"_barcode.txt(\.gz|\.bz2)?"), lane)
    }
}

#[cfg(test)]
mod tests {
    use super::super::fakers::filter_file_faker::FilterFileFaker;
    use super::*;

    #[test]
    fn unchanged_periods_remain_wildcards_but_compression_suffixes_are_literal() {
        let util = ParameterizedFileUtil::new(true, Some("_barcode.txt"), None, None, 3).unwrap();
        assert_eq!(
            util.pattern_string,
            ParameterizedFileUtil::makeBarcodeRegex(3).unwrap()
        );
        for name in [
            "s_3_0042_barcode.txt",
            "s_3_0042_barcodextxt.gz",
            "s_3_42_barcode.txt.bz2",
        ] {
            assert_eq!(util.fileToTile(Some(name)).unwrap(), Some(42));
        }
        for name in [
            "s_3_42_barcode.txtxgz",
            "s_3_000042_barcode.txt",
            "s_3_42_barcode.txt.GZ",
            "s_2_42_barcode.txt",
        ] {
            assert_eq!(util.fileToTile(Some(name)).unwrap(), None);
        }
    }

    #[test]
    fn lane_only_constructor_and_explicit_selector_do_not_validate_lane() {
        let lane = ParameterizedFileUtil::new(false, None, None, None, -1).unwrap();
        assert_eq!(lane.pattern_string, "^s_-1null$");
        assert_eq!(
            lane.fileToTile(Some("s_-1null")).unwrap_err().class,
            "java.lang.IndexOutOfBoundsException"
        );
        assert_eq!(
            ParameterizedFileUtil::new(true, None, None, None, -1)
                .err()
                .unwrap()
                .class,
            "java.lang.NullPointerException"
        );
        let explicit =
            ParameterizedFileUtil::with_pattern(Some(r"([+-]?\d+)"), None, None, None, -2).unwrap();
        assert_eq!(
            explicit.fileToTile(Some("-2147483648")).unwrap(),
            Some(i32::MIN)
        );
        assert_eq!(
            explicit.fileToTile(Some("+2147483648")).unwrap_err().class,
            "java.lang.NumberFormatException"
        );
    }

    #[test]
    fn tiles_and_faker_keep_the_callers_live_handles() {
        let faker: SharedFaker = Rc::new(RefCell::new(FilterFileFaker::default()));
        let mut util = ParameterizedFileUtil::with_skip(
            true,
            Some(".filter"),
            None,
            Some(faker.clone()),
            1,
            false,
        )
        .unwrap();
        assert!(Rc::ptr_eq(util.faker.as_ref().unwrap(), &faker));
        assert!(!util.skipEmptyFiles);
        assert!(util.getTiles().is_none());
        let tiles = Rc::new(RefCell::new(vec![Some(8), None]));
        util.setTiles(Some(tiles.clone()));
        tiles.borrow_mut().push(Some(-4));
        util.setTilesForPerRunFile(None);
        assert!(Rc::ptr_eq(&util.getTiles().unwrap(), &tiles));
        assert_eq!(util.getTiles().unwrap().borrow().len(), 3);
        assert!(util.checkTileCount());
        util.setTiles(None);
        assert!(util.getTiles().is_none());
    }

    #[test]
    fn run_files_include_empty_files_but_tile_scan_skips_them_by_default() {
        let directory = std::env::temp_dir().join(format!(
            "rupicard-parameterized-file-util-{}",
            std::process::id()
        ));
        std::fs::create_dir(&directory).unwrap();
        let empty = directory.join("s_1_0007.filter");
        std::fs::write(&empty, []).unwrap();
        let util =
            ParameterizedFileUtil::new(true, Some(".filter"), Some(&directory), None, 1).unwrap();
        let pattern = Some(&util.matchPattern);
        assert_eq!(
            util.getRunFile(util.base.as_deref(), pattern).unwrap(),
            Some(empty.clone())
        );
        assert!(
            util.getTiledFiles(util.base.as_deref(), pattern)
                .unwrap()
                .is_empty()
        );
        let full = directory.join("s_1_88.filter");
        std::fs::write(&full, b"one").unwrap();
        assert!(
            util.getRunFile(util.base.as_deref(), pattern)
                .unwrap()
                .is_none()
        );
        let selected = util.getTiledFiles(util.base.as_deref(), pattern).unwrap();
        assert_eq!(selected.len(), 1);
        assert_eq!(selected[&88].as_deref(), Some(&full));
        let all =
            ParameterizedFileUtil::with_skip(true, Some(".filter"), None, None, 1, false).unwrap();
        assert_eq!(
            all.getTiledFiles(util.base.as_deref(), pattern)
                .unwrap()
                .len(),
            2
        );
        std::fs::remove_file(empty).unwrap();
        std::fs::remove_file(full).unwrap();
        std::fs::remove_dir(directory).unwrap();
    }
}
