//! Port of picard.arrays.illumina.IlluminaManifest.
#![allow(non_snake_case)]
use super::{
    build37_extended_illumina_manifest::EXTENDED,
    illumina_manifest_record::{ColumnMap, Fields, IlluminaManifestRecord},
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    util::{
        abstract_input_parser::ParseError, basic_input_parser::BasicInputParser,
        csv_input_parser::CsvInputParser,
    },
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{
    cell::{RefCell, RefMut},
    fs::File,
    io::{BufRead, BufReader},
    path::{Path, PathBuf},
    rc::Rc,
};

const COLUMNS: &[&str] = &[
    IlluminaManifest::ILLUMINA_ID_HEADER_NAME,
    IlluminaManifest::NAME_HEADER_NAME,
    IlluminaManifest::ILLUMINA_STRAND_HEADER_NAME,
    IlluminaManifest::SNP_HEADER_NAME,
    IlluminaManifest::ADDRESS_A_ID_HEADER_NAME,
    IlluminaManifest::ALLELE_A_PROBE_SEQ_HEADER_NAME,
    IlluminaManifest::ADDRESS_B_ID_HEADER_NAME,
    IlluminaManifest::ALLELE_B_PROBE_SEQ_HEADER_NAME,
    IlluminaManifest::GENOME_BUILD_HEADER_NAME,
    IlluminaManifest::CHROMOSOME_HEADER_NAME,
    IlluminaManifest::MAP_INFO_HEADER_NAME,
    IlluminaManifest::PLOIDY_HEADER_NAME,
    IlluminaManifest::SPECIES_HEADER_NAME,
    IlluminaManifest::SOURCE_HEADER_NAME,
    IlluminaManifest::SOURCE_VERSION_HEADER_NAME,
    IlluminaManifest::SOURCE_STRAND_HEADER_NAME,
    IlluminaManifest::SOURCE_SEQ_HEADER_NAME,
    IlluminaManifest::TOP_GENOMIC_SEQ_HEADER_NAME,
    IlluminaManifest::BEAD_SET_ID_HEADER_NAME,
    IlluminaManifest::EXP_CLUSTERS_HEADER_NAME,
    IlluminaManifest::REF_STRAND_HEADER_NAME,
    IlluminaManifest::INTENSITY_ONLY_HEADER_NAME,
];

pub(super) type Parser = Rc<RefCell<Option<BasicInputParser>>>;
pub(super) fn parser_error(error: ParseError) -> Box<dyn std::error::Error> {
    match error {
        ParseError::Exhausted => "java.util.NoSuchElementException".into(),
        ParseError::Remove => format!("java.lang.UnsupportedOperationException: {error}").into(),
        ParseError::Wide{width,..} => format!("picard.PicardException: {error}\nCaused by: java.lang.ArrayIndexOutOfBoundsException: Index {width} out of bounds for length {width}").into(),
        _=>format!("picard.PicardException: {error}").into(),
    }
}
pub(super) fn borrow_parser(parser: &Parser) -> RefMut<'_, BasicInputParser> {
    RefMut::map(parser.borrow_mut(), |p| {
        p.as_mut().expect("initialized manifest parser")
    })
}
pub struct IlluminaManifest {
    file: PathBuf,
    pub(super) header: Vec<Fields>,
    pub(super) columns: Vec<String>,
    pub(super) lookup: Rc<ColumnMap>,
    pub(super) parser: Parser,
    descriptor: Option<String>,
    format: Option<String>,
    date: Option<String>,
    pub(super) loci: i32,
    assays: i32,
    extended: bool,
}
impl IlluminaManifest {
    pub const HG17: &'static str = "HG17";
    pub const HG18: &'static str = "HG18";
    pub const HG19: &'static str = "HG19";
    pub const NCBI_35: &'static str = "35";
    pub const NCBI_36: &'static str = "36";
    pub const NCBI_37: &'static str = "37";
    pub const HG_TO_NCBI: [(&'static str, &'static str); 3] = [
        (Self::HG17, Self::NCBI_35),
        (Self::HG18, Self::NCBI_36),
        (Self::HG19, Self::NCBI_37),
    ];
    pub const VALID_ALLELES: [&'static str; 6] = ["A", "C", "G", "T", "I", "D"];
    pub const ILLUMINA_ID_HEADER_NAME: &'static str = "IlmnID";
    pub const NAME_HEADER_NAME: &'static str = "Name";
    pub const ILLUMINA_STRAND_HEADER_NAME: &'static str = "IlmnStrand";
    pub const SNP_HEADER_NAME: &'static str = "SNP";
    pub const ADDRESS_A_ID_HEADER_NAME: &'static str = "AddressA_ID";
    pub const ALLELE_A_PROBE_SEQ_HEADER_NAME: &'static str = "AlleleA_ProbeSeq";
    pub const ADDRESS_B_ID_HEADER_NAME: &'static str = "AddressB_ID";
    pub const ALLELE_B_PROBE_SEQ_HEADER_NAME: &'static str = "AlleleB_ProbeSeq";
    pub const GENOME_BUILD_HEADER_NAME: &'static str = "GenomeBuild";
    pub const CHROMOSOME_HEADER_NAME: &'static str = "Chr";
    pub const MAP_INFO_HEADER_NAME: &'static str = "MapInfo";
    pub const PLOIDY_HEADER_NAME: &'static str = "Ploidy";
    pub const SPECIES_HEADER_NAME: &'static str = "Species";
    pub const SOURCE_HEADER_NAME: &'static str = "Source";
    pub const SOURCE_VERSION_HEADER_NAME: &'static str = "SourceVersion";
    pub const SOURCE_STRAND_HEADER_NAME: &'static str = "SourceStrand";
    pub const SOURCE_SEQ_HEADER_NAME: &'static str = "SourceSeq";
    pub const TOP_GENOMIC_SEQ_HEADER_NAME: &'static str = "TopGenomicSeq";
    pub const BEAD_SET_ID_HEADER_NAME: &'static str = "BeadSetID";
    pub const EXP_CLUSTERS_HEADER_NAME: &'static str = "Exp_Clusters";
    pub const REF_STRAND_HEADER_NAME: &'static str = "RefStrand";
    pub const INTENSITY_ONLY_HEADER_NAME: &'static str = "Intensity_Only";
    pub const MANIFEST_FILE_HEADER_NAMES: &'static [&'static str] = COLUMNS;
    pub fn getAllPossibleHeaderNames(&self) -> Vec<&'static str> {
        let mut fields = COLUMNS.to_vec();
        if self.extended {
            fields.extend_from_slice(EXTENDED);
        }
        fields
    }
    pub fn getAssayHeaderNames(&self) -> &[String] {
        &self.columns
    }
    pub fn getAssayHeaderNameToIndex(&self) -> &ColumnMap {
        &self.lookup
    }
    pub fn new(file: impl AsRef<Path>) -> NativeResult<Self> {
        Self::open(file.as_ref(), None, false)
    }
    pub fn withNumAssays(file: impl AsRef<Path>, assays: i32) -> NativeResult<Self> {
        Self::open(file.as_ref(), Some(assays), false)
    }
    pub(super) fn open(file: &Path, assays: Option<i32>, extended: bool) -> NativeResult<Self> {
        IOUtil::assertFileIsReadable(file).map_err(|e| format!("{}: {e}", e.className()))?;
        let mut m = Self {
            file: file.into(),
            header: vec![],
            columns: vec![],
            lookup: Rc::default(),
            parser: Rc::default(),
            descriptor: None,
            format: None,
            date: None,
            loci: 0,
            assays: 0,
            extended,
        };
        m.readHeader()?;
        m.setNumAssays(assays.unwrap_or(m.loci));
        m.init()?;
        Ok(m)
    }
    fn init(&mut self) -> NativeResult<()> {
        // Reopen the original byte stream, preserving prefetched bytes for CsvInputParser.
        let mut input = BufReader::new(File::open(&self.file)?);
        Self::advanceDataStream(&mut input, "[Assay]")?;
        let line = Self::readLineFromStream(&mut input)?;
        self.validateManifestRecordHeader(&line)?;
        self.setManifestFileParser(
            CsvInputParser::streams(false, vec![Box::new(input)]).map_err(parser_error)?,
        );
        Ok(())
    }
    pub fn iterator(&self) -> ManifestIterator {
        ManifestIterator {
            assays: self.assays,
            count: 0,
            first: true,
            line: None,
            width: self.columns.len() as i32,
            parser: self.parser.clone(),
            lookup: self.lookup.clone(),
        }
    }
    fn readHeader(&mut self) -> NativeResult<()> {
        let mut parser = CsvInputParser::streams(false, vec![Box::new(File::open(&self.file)?)])
            .map_err(parser_error)?;
        while parser.has_next().map_err(parser_error)? {
            let row = parser.next_fields().map_err(parser_error)?;
            let tag=row.first().ok_or("java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0")?.as_deref().ok_or(r#"java.lang.NullPointerException: Cannot invoke "String.trim()" because "row[0]" is null"#)?.trim_matches(|c|c<=' ');
            let field = || {
                row.get(1).cloned().ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index 1 out of bounds for length {}",row.len()))
            };
            let stop = tag == "Loci Count";
            match tag {
                "Descriptor File Name" => self.setDescriptorFileName(field()?),
                "Assay Format" => self.setAssayFormat(field()?),
                "Date Manufactured" => self.setDateManufactured(field()?),
                "Loci Count" => {
                    let raw = field()?;
                    let raw = raw.as_deref().map(JStr::from);
                    let count = parseInt(raw.as_ref())?;
                    self.setLociCount(count);
                }
                _ => {}
            }
            self.header.push(row);
            if stop {
                break;
            }
        }
        Ok(())
    }
    fn validateManifestRecordHeader(&mut self, line: &str) -> NativeResult<()> {
        let line = line.trim_matches(|c| c <= ' ');
        let mut columns: Vec<_> = line.split(',').map(String::from).collect();
        // String.split with limit zero drops every trailing empty field.
        if !line.is_empty() {
            while columns.last().is_some_and(String::is_empty) {
                columns.pop();
            }
        }
        let valid = self.getAllPossibleHeaderNames();
        let mut map = ColumnMap::new();
        for (i, col) in columns.iter().enumerate() {
            if !valid.contains(&col.as_str()) {
                return Err(format!(
                    "picard.PicardException: Unrecognized Column '{col}' in Manifest file: {}",
                    self.file.display()
                )
                .into());
            }
            map.insert(col.clone(), i as i32);
        }
        if !map.contains_key("RefStrand") {
            eprintln!(
                "WARNING\tIlluminaManifest\tIllumina Manifest does not contain 'RefStrand' - we will attempt to calculate it"
            );
        }
        self.columns = columns;
        self.lookup = Rc::new(map);
        Ok(())
    }
    pub fn getManifestFileHeaderNames(&self) -> &[String] {
        &self.columns
    }
    fn advanceDataStream(stream: &mut impl BufRead, section: &str) -> NativeResult<()> {
        while !Self::readLineFromStream(stream)?.contains(section) {}
        Ok(())
    }
    fn readLineFromStream(stream: &mut impl BufRead) -> NativeResult<String> {
        let mut bytes = vec![];
        stream.read_until(b'\n', &mut bytes)?;
        if bytes.pop() != Some(b'\n') {
            return Err("picard.PicardException: Unexpected end of file".into());
        }
        Ok(bytes.into_iter().map(char::from).collect())
    }
    pub fn getManifestFile(&self) -> &Path {
        &self.file
    }
    pub fn getManifestFileParser(&self) -> RefMut<'_, BasicInputParser> {
        borrow_parser(&self.parser)
    }
    pub fn setManifestFileParser(&mut self, p: BasicInputParser) {
        self.parser.replace(Some(p));
    }
    pub fn getDescriptorFileName(&self) -> Option<&str> {
        self.descriptor.as_deref()
    }
    pub fn setDescriptorFileName(&mut self, v: Option<String>) {
        self.descriptor = v;
    }
    pub fn getAssayFormat(&self) -> Option<&str> {
        self.format.as_deref()
    }
    pub fn setAssayFormat(&mut self, v: Option<String>) {
        self.format = v;
    }
    pub fn getDateManufactured(&self) -> Option<&str> {
        self.date.as_deref()
    }
    pub fn setDateManufactured(&mut self, v: Option<String>) {
        self.date = v;
    }
    pub fn setLociCount(&mut self, v: i32) {
        self.loci = v;
    }
    pub fn getLociCount(&self) -> i32 {
        self.loci
    }
    pub fn getNumAssays(&self) -> i32 {
        self.assays
    }
    pub fn setNumAssays(&mut self, v: i32) {
        self.assays = v;
    }
    pub fn getHeaderContents(&self) -> &[Fields] {
        &self.header
    }
}
pub struct ManifestIterator {
    parser: Parser,
    lookup: Rc<ColumnMap>,
    width: i32,
    assays: i32,
    count: i32,
    first: bool,
    line: Option<Fields>,
}
impl ManifestIterator {
    pub fn hasNext(&mut self) -> NativeResult<bool> {
        if self.first {
            self.first = false;
            self.line = Some(
                borrow_parser(&self.parser)
                    .next_fields()
                    .map_err(parser_error)?,
            );
        }
        Ok(self.count < self.assays
            && IlluminaManifestRecord::isValidManifestRecordLine(self.width, self.line.as_deref())?)
    }
    // The upstream iterator advances before constructing the current record.
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<IlluminaManifestRecord> {
        let index = self.count;
        self.count = self.count.wrapping_add(1);
        let mut parser = borrow_parser(&self.parser);
        let next = if parser.has_next().map_err(parser_error)? {
            Some(parser.next_fields().map_err(parser_error)?)
        } else {
            None
        };
        let current = std::mem::replace(&mut self.line, next);
        IlluminaManifestRecord::from_shared(
            self.lookup.as_ref(),
            current.map(|f| Rc::new(RefCell::new(f))),
            index,
        )
    }
    pub fn remove(&self) -> NativeResult<()> {
        Err("java.lang.UnsupportedOperationException: remove".into())
    }
}
