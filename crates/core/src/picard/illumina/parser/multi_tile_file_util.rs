//! Port of `picard/illumina/parser/MultiTileFileUtil.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    fakers::{
        bci_file_faker::BciFileFaker, filter_file_faker::FilterFileFaker,
        multi_tile_locs_file_faker::MultiTileLocsFileFaker,
    },
    illumina_parser::IlluminaParser,
    multi_tile_filter_parser::MultiTileFilterParser,
    multi_tile_locs_parser::MultiTileLocsParser,
    parameterized_file_util::{FileUtil, ParameterizedFileUtil, SharedFaker},
    per_tile_parser::null,
    pos_parser::SupportedIlluminaFormat,
    readers::m_map_backed_iterator_factory::{absolute_path, file_path},
    tile_index::TileIndex,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
};

pub struct MultiTileFileUtil {
    pub parent: ParameterizedFileUtil,
    pub bci: PathBuf,
    pub tileIndex: Option<TileIndex>,
    pub dataFile: Option<PathBuf>,
}

impl Deref for MultiTileFileUtil {
    type Target = ParameterizedFileUtil;
    fn deref(&self) -> &Self::Target {
        &self.parent
    }
}
impl DerefMut for MultiTileFileUtil {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.parent
    }
}

// java.io.File(File,String) treats the empty pathname as the default
// parent directory ("/" on Unix), unlike a null parent.
pub(super) fn bci_path(directory: Option<&Path>, lane: i32) -> PathBuf {
    child_file(directory, &format!("s_{lane}.bci"))
}

pub(super) fn child_file(directory: Option<&Path>, name: &str) -> PathBuf {
    match directory {
        None => PathBuf::from(name),
        Some(dir) if dir.as_os_str().is_empty() => Path::new("/").join(name),
        Some(dir) => file_path(dir).join(name),
    }
}

pub(super) fn missing_index(bci: &Path) -> Vec<String> {
    vec![format!(
        "Tile index({}) does not exist!",
        absolute_path(bci).display()
    )]
}

// Catch only checked I/O failures from the fakers, leaving PicardException
// and HTSJDK RuntimeIOException to propagate to the caller.
pub(super) fn creation_error(bci: &Path, error: JavaException) -> JResult<Vec<String>> {
    match error.class {
        "java.io.IOException"
        | "java.io.FileNotFoundException"
        | "java.io.EOFException"
        | "java.io.SyncFailedException"
        | "java.nio.channels.ClosedChannelException" => Ok(vec![format!(
            "Could not create tile index file: {}",
            absolute_path(bci).display()
        )]),
        _ => Err(error),
    }
}

impl MultiTileFileUtil {
    pub fn new(
        extension: Option<&str>,
        base: Option<&Path>,
        bciDir: Option<&Path>,
        fileFaker: Option<SharedFaker>,
        lane: i32,
    ) -> JResult<Self> {
        let parent = ParameterizedFileUtil::new(false, extension, base, fileFaker, lane)?;
        let bci = bci_path(bciDir, lane);
        let tileIndex = bci.exists().then(|| TileIndex::new(&bci)).transpose()?;
        let dataFile = Self::find_data_file(&parent)?;
        Ok(Self {
            parent,
            bci,
            tileIndex,
            dataFile,
        })
    }

    fn find_data_file(parent: &ParameterizedFileUtil) -> JResult<Option<PathBuf>> {
        let Some(mut files) = ParameterizedFileUtil::getFilesMatchingRegexp(
            parent.base.as_deref(),
            Some(&parent.matchPattern),
        )?
        else {
            return Ok(None);
        };
        if files.len() > 1 {
            // The original message says filter even when scanning LOCS.
            let dir = parent.base.as_deref().expect("directory was listed");
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(
                    format!(
                        "More than one filter file found in {}",
                        absolute_path(dir).display()
                    )
                    .into(),
                ),
            });
        }
        Ok(files.pop())
    }

    pub fn getTiles(&self) -> Vec<i32> {
        self.tileIndex
            .as_ref()
            .map(TileIndex::get_tiles)
            .unwrap_or_default()
    }

    fn create_files(&mut self, expectedTiles: Option<&[Option<i32>]>) -> JResult<()> {
        BciFileFaker::default().fakeBciFile(Some(&self.bci), expectedTiles.map(<[_]>::to_vec))?;
        // Update the in-memory index immediately. The previous data file is
        // retained if the faker or the subsequent directory listing fails.
        self.tileIndex = Some(TileIndex::new(&self.bci)?);
        let faker = self.faker.as_ref().ok_or_else(|| {
            null(concat!(
                r#"Cannot invoke "picard.illumina.parser.fakers.FileFaker.fakeFile(java.io.File, "#,
                r#"java.util.List, int, String)" because "this.faker" is null"#,
            ))
        })?;
        faker.borrow_mut().fakeFileForTiles(
            self.base.as_deref(),
            expectedTiles.map(<[_]>::to_vec),
            self.lane,
            self.extension.as_deref(),
        )?;
        self.dataFile = Self::find_data_file(&self.parent)?;
        Ok(())
    }
}

impl FileUtil for MultiTileFileUtil {
    fn filesAvailable(&self) -> bool {
        self.tileIndex.is_some() && self.dataFile.as_ref().is_some_and(|file| file.exists())
    }
    fn verify(
        &self,
        expectedTiles: Option<&[Option<i32>]>,
        _expectedCycles: Option<&[i32]>,
    ) -> JResult<Vec<String>> {
        match &self.tileIndex {
            None => Ok(missing_index(&self.bci)),
            Some(index) => index.verify(expectedTiles),
        }
    }
    fn fakeFiles(
        &mut self,
        expectedTiles: Option<&[Option<i32>]>,
        _expectedCycles: Option<&[i32]>,
        _format: Option<SupportedIlluminaFormat>,
    ) -> JResult<Vec<String>> {
        if let Err(error) = self.create_files(expectedTiles) {
            return creation_error(&self.bci, error);
        }
        self.tileIndex
            .as_ref()
            .expect("created index")
            .verify(expectedTiles)
    }
}

pub trait MultiTileParserFactory: FileUtil {
    type Parser<'a>: IlluminaParser
    where
        Self: 'a;
    fn makeParser<'a>(
        &'a self,
        requestedTiles: Option<&'a [Option<i32>]>,
    ) -> JResult<Self::Parser<'a>>;
}

pub struct MultiTileFilterFileUtil(pub MultiTileFileUtil);

impl Deref for MultiTileFilterFileUtil {
    type Target = MultiTileFileUtil;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for MultiTileFilterFileUtil {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl MultiTileFilterFileUtil {
    pub fn new(basecallLaneDir: Option<&Path>, lane: i32) -> JResult<Self> {
        let faker = Rc::new(RefCell::new(FilterFileFaker::default()));
        MultiTileFileUtil::new(
            Some(".filter"),
            basecallLaneDir,
            basecallLaneDir,
            Some(faker),
            lane,
        )
        .map(Self)
    }
}

impl MultiTileParserFactory for MultiTileFilterFileUtil {
    type Parser<'a> = MultiTileFilterParser<'a>;
    fn makeParser<'a>(
        &'a self,
        requestedTiles: Option<&'a [Option<i32>]>,
    ) -> JResult<MultiTileFilterParser<'a>> {
        MultiTileFilterParser::new(
            self.tileIndex.as_ref(),
            requestedTiles,
            self.dataFile.as_deref(),
        )
    }
}

impl FileUtil for MultiTileFilterFileUtil {
    fn filesAvailable(&self) -> bool {
        self.0.filesAvailable()
    }
    fn verify(
        &self,
        tiles: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
    ) -> JResult<Vec<String>> {
        self.0.verify(tiles, cycles)
    }
    fn fakeFiles(
        &mut self,
        tiles: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
        format: Option<SupportedIlluminaFormat>,
    ) -> JResult<Vec<String>> {
        self.0.fakeFiles(tiles, cycles, format)
    }
}

pub struct MultiTileLocsFileUtil(pub MultiTileFileUtil);

impl Deref for MultiTileLocsFileUtil {
    type Target = MultiTileFileUtil;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}
impl DerefMut for MultiTileLocsFileUtil {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl MultiTileLocsFileUtil {
    pub fn new(basecallLaneDir: Option<&Path>, bciDir: Option<&Path>, lane: i32) -> JResult<Self> {
        let faker = Rc::new(RefCell::new(MultiTileLocsFileFaker::default()));
        MultiTileFileUtil::new(Some(".locs"), basecallLaneDir, bciDir, Some(faker), lane).map(Self)
    }
}

impl MultiTileParserFactory for MultiTileLocsFileUtil {
    type Parser<'a> = MultiTileLocsParser<'a>;
    fn makeParser<'a>(
        &'a self,
        requestedTiles: Option<&'a [Option<i32>]>,
    ) -> JResult<MultiTileLocsParser<'a>> {
        MultiTileLocsParser::new(
            self.tileIndex.as_ref(),
            requestedTiles,
            self.dataFile.as_deref(),
            self.lane,
        )
    }
}

impl FileUtil for MultiTileLocsFileUtil {
    fn filesAvailable(&self) -> bool {
        self.0.filesAvailable()
    }
    fn verify(
        &self,
        tiles: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
    ) -> JResult<Vec<String>> {
        self.0.verify(tiles, cycles)
    }
    fn fakeFiles(
        &mut self,
        tiles: Option<&[Option<i32>]>,
        cycles: Option<&[i32]>,
        format: Option<SupportedIlluminaFormat>,
    ) -> JResult<Vec<String>> {
        self.0.fakeFiles(tiles, cycles, format)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn null_and_empty_parent_are_distinct() {
        assert_eq!(
            child_file(None, "0001.bcl.bgzf"),
            Path::new("0001.bcl.bgzf")
        );
        assert_eq!(
            child_file(Some(Path::new("")), "0001.bcl.bgzf"),
            Path::new("/0001.bcl.bgzf")
        );
    }

    #[test]
    fn one_tile_file_is_ignored_and_later_index_replacement_is_visible() {
        let dir = std::env::temp_dir().join(format!("picard-index-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let mut util = MultiTileFilterFileUtil::new(Some(&dir), 1).unwrap();
        util.fakeFiles(Some(&[Some(15)]), None, None).unwrap();
        assert!(dir.join("s_1_0015.filter").exists());
        assert!(!util.filesAvailable());
        assert!(util.dataFile.is_none());

        // Creating the lane-wide filter fails after the index is updated.
        let path = dir.join("s_1.filter");
        fs::create_dir(&path).unwrap();
        let tiles = [Some(7), Some(9)];
        let reports = util.fakeFiles(Some(&tiles), None, None).unwrap();
        assert_eq!(
            reports,
            [format!(
                "Could not create tile index file: {}",
                util.bci.display()
            )]
        );
        assert_eq!(util.getTiles(), [7, 9]);
        assert!(util.dataFile.is_none());

        fs::remove_dir(&path).unwrap();
        assert!(util.fakeFiles(Some(&tiles), None, None).unwrap().is_empty());
        let mut parser = util.makeParser(Some(&tiles[..1])).unwrap();
        assert_eq!(parser.getTileOfNextCluster().unwrap(), 7);
        assert!(!parser.next().unwrap().isPf());
        parser.close();
        fs::remove_file(&util.bci).unwrap();
        assert!(util.filesAvailable());
        fs::remove_file(&path).unwrap();
        assert!(!util.filesAvailable());
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn locs_opens_the_data_file_in_a_different_directory_from_the_index() {
        let dir = std::env::temp_dir().join(format!("picard-locs-index-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let base = dir.join("Intensities");
        fs::create_dir(&base).unwrap();
        fs::write(dir.join("s_4.bci"), [17, 0, 0, 0, 1, 0, 0, 0]).unwrap();
        let words = [
            1,
            1.0_f32.to_bits(),
            1,
            5.0_f32.to_bits(),
            6.0_f32.to_bits(),
        ];
        fs::write(base.join("s_4.locs"), words.map(u32::to_le_bytes).concat()).unwrap();
        let util = MultiTileLocsFileUtil::new(Some(&base), Some(&dir), 4).unwrap();
        let mut parser = util.makeParser(Some(&[Some(17)])).unwrap();
        let record = parser.next().unwrap();
        assert_eq!((record.getLane(), record.getTile()), (4, 17));
        assert_eq!(
            (record.getXCoordinate(), record.getYCoordinate()),
            (1050, 1060)
        );
        parser.close();
        fs::remove_dir_all(dir).unwrap();
    }
}
