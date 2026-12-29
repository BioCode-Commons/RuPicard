//! Illumina assay rows and the extra fields computed from them.
#![allow(non_snake_case)]

use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
pub use crate::picard::util::abstract_input_parser::Fields;
use ruhtsjdk::htsjdk::tribble::annotation::Strand;
use rupicard_jdk::java::lang::throwable::JavaException;
use rupicard_jdk::java::lang::{integer, j_str::JStr};
use std::{cell::RefCell, collections::HashMap, fmt, rc::Rc};

pub type ColumnMap = HashMap<String, i32>;
pub type SharedLine = Rc<RefCell<Fields>>;

/// The strand enum from IlluminaManifestRecord. The CSV record parser remains
/// separate from the native BPM reader.
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub enum IlluminaStrand {
    PLUS,
    MINUS,
    TOP,
    BOT,
    NONE,
}

impl IlluminaStrand {
    pub const VALUES: [Self; 5] = [Self::PLUS, Self::MINUS, Self::TOP, Self::BOT, Self::NONE];

    pub const fn name(self) -> &'static str {
        match self {
            Self::PLUS => "PLUS",
            Self::MINUS => "MINUS",
            Self::TOP => "TOP",
            Self::BOT => "BOT",
            Self::NONE => "NONE",
        }
    }

    #[allow(non_snake_case)]
    pub fn valueOf(name: &str) -> Result<Self, JavaException> {
        Self::VALUES.into_iter().find(|v| v.name() == name).ok_or_else(|| {
            exceptions::illegal_argument(format!("No enum constant picard.arrays.illumina.IlluminaManifestRecord.IlluminaStrand.{name}"))
        })
    }
}

impl std::fmt::Display for IlluminaStrand {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(self.name())
    }
}

/// Only getLine() consults the original mutable String[]. All column values
/// are captured on construction, even when the line is shared with a copy.
#[derive(Clone, Debug)]
pub struct IlluminaManifestRecord {
    pub(super) original_line: SharedLine,
    index: i32,
    ilmn_id: Option<String>,
    name: Option<String>,
    ilmn_strand: IlluminaStrand,
    snp: String,
    address_a_id: Option<String>,
    allele_a_probe_seq: Option<String>,
    address_b_id: Option<String>,
    allele_b_probe_seq: Option<String>,
    genome_build: String,
    chr: Option<String>,
    position: i32,
    ploidy: Option<String>,
    species: Option<String>,
    source: Option<String>,
    source_version: Option<String>,
    source_strand: IlluminaStrand,
    source_seq: Option<String>,
    top_genomic_seq: Option<String>,
    bead_set_id: i32,
    exp_clusters: Option<String>,
    ref_strand: Strand,
    intensity_only: bool,
    major_genome_build: String,
    hg_genome_build: Option<String>,
}

pub(super) fn field_at(line: &Fields, i: i32) -> NativeResult<Option<String>> {
    line.get(i as usize).cloned().ok_or_else(|| {
        exceptions::error(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", line.len()),
        )
        .into()
    })
}

impl IlluminaManifestRecord {
    pub const ILLUMINA_FLAGGED_BAD_CHR: &'static str = "0";
    pub fn new(columns: &ColumnMap, line: Fields, index: i32) -> NativeResult<Self> {
        Self::from_shared(columns, Rc::new(RefCell::new(line)), index)
    }

    pub fn from_shared<'a>(
        columns: impl Into<Option<&'a ColumnMap>>,
        line: impl Into<Option<SharedLine>>,
        index: i32,
    ) -> NativeResult<Self> {
        let columns = columns.into().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                r#"Cannot invoke "java.util.Map.get(Object)" because "columnNameToIndex" is null"#,
            )
        })?;
        let Some(original_line) = line.into() else {
            // Java evaluates the map lookup and unboxing before the array load.
            columns.get("IlmnID").ok_or_else(Self::missing_column)?;
            return Err(exceptions::error(
                "java.lang.NullPointerException",
                r#"Cannot load from object array because "this.originalLine" is null"#,
            )
            .into());
        };
        let row = original_line.borrow();
        let get = |key| Self::getColumnValue(columns, &row, key);
        let required_int = |key| -> NativeResult<i32> {
            Self::parseIntOrNull(get(key)?.as_deref()).ok_or_else(||exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "java.lang.Integer.intValue()" because the return value of "picard.arrays.illumina.IlluminaManifestRecord.parseIntOrNull(String)" is null"#).into())
        };
        // Evaluation order matters for malformed rows with several errors.
        let ilmn_id = get("IlmnID")?;
        let name = get("Name")?;
        let ilmn_strand = Self::getIlmnStrandFromManifest(columns, &row)?;
        let snp=get("SNP")?.ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "String.toUpperCase()" because the return value of "picard.arrays.illumina.IlluminaManifestRecord.getColumnValue(java.util.Map, String)" is null"#))?.to_uppercase();
        let address_a_id = get("AddressA_ID")?;
        let allele_a_probe_seq = get("AlleleA_ProbeSeq")?;
        let address_b_id = get("AddressB_ID")?;
        let allele_b_probe_seq = get("AlleleB_ProbeSeq")?;
        let genome_build = get("GenomeBuild")?;
        let chr = get("Chr")?;
        let position = required_int("MapInfo")?;
        let ploidy = get("Ploidy")?;
        let species = get("Species")?;
        let source = get("Source")?;
        let source_version = get("SourceVersion")?;
        let source_strand = Self::getSourceStrandFromManifest(columns, &row)?;
        let source_seq = get("SourceSeq")?;
        let top_genomic_seq = get("TopGenomicSeq")?;
        let bead_set_id = required_int("BeadSetID")?;
        let exp_clusters = Self::getColumnValueIfPresentInManifest(columns, &row, "Exp_Clusters")?;
        let ref_strand = Self::getRefStrandFromManifest(columns, &row)?;
        let intensity_only = Self::getIntensityOnlyFromManifest(columns, &row)?;
        let major_genome_build = Self::getMajorGenomeBuildFor(genome_build.as_deref())?.to_owned();
        let hg_genome_build = Some(Self::getHgGenomeBuildFor(Some(&major_genome_build)).to_owned());
        drop(row);
        Ok(Self {
            original_line,
            index,
            ilmn_id,
            name,
            ilmn_strand,
            snp,
            address_a_id,
            allele_a_probe_seq,
            address_b_id,
            allele_b_probe_seq,
            genome_build: genome_build.unwrap_or_default(),
            chr,
            position,
            ploidy,
            species,
            source,
            source_version,
            source_strand,
            source_seq,
            top_genomic_seq,
            bead_set_id,
            exp_clusters,
            ref_strand,
            intensity_only,
            major_genome_build,
            hg_genome_build,
        })
    }

    fn getIlmnStrandFromManifest(
        columns: &ColumnMap,
        line: &Fields,
    ) -> NativeResult<IlluminaStrand> {
        Self::getIlluminaStrandFromManifest(columns, line, "IlmnStrand")
    }

    fn getRefStrandFromManifest(columns: &ColumnMap, line: &Fields) -> NativeResult<Strand> {
        let Some(s) = Self::getColumnValueIfPresentInManifest(columns, line, "RefStrand")? else {
            return Ok(Strand::NONE);
        };
        Ok(Strand::decodeChar(s.chars().next().ok_or_else(|| {
            exceptions::error(
                "java.lang.StringIndexOutOfBoundsException",
                "String index out of range: 0",
            )
        })?))
    }

    fn getSourceStrandFromManifest(
        columns: &ColumnMap,
        line: &Fields,
    ) -> NativeResult<IlluminaStrand> {
        Self::getIlluminaStrandFromManifest(columns, line, "SourceStrand")
    }

    fn getIlluminaStrandFromManifest(
        columns: &ColumnMap,
        line: &Fields,
        key: &str,
    ) -> NativeResult<IlluminaStrand> {
        match Self::getColumnValueIfPresentInManifest(columns, line, key)? {
            Some(s) => Ok(IlluminaStrand::valueOf(&s)?),
            None => Ok(IlluminaStrand::NONE),
        }
    }
    fn getIntensityOnlyFromManifest(columns: &ColumnMap, line: &Fields) -> NativeResult<bool> {
        match Self::getColumnValueIfPresentInManifest(columns, line, "Intensity_Only")?.as_deref() {
            Some("1") => Ok(true),
            None | Some("0") => Ok(false),
            Some(value) => Err(exceptions::error(
                "picard.PicardException",
                format!("Unrecognized value ('{value}') for 'Intensity_Only'"),
            )
            .into()),
        }
    }
    fn getColumnValueIfPresentInManifest(
        columns: &ColumnMap,
        line: &Fields,
        key: &str,
    ) -> NativeResult<Option<String>> {
        match columns.get(key) {
            Some(&i) => field_at(line, i),
            None => Ok(None),
        }
    }
    fn missing_column() -> JavaException {
        exceptions::error(
            "java.lang.NullPointerException",
            r#"Cannot invoke "java.lang.Integer.intValue()" because the return value of "java.util.Map.get(Object)" is null"#,
        )
    }

    fn getColumnValue(
        columns: &ColumnMap,
        line: &Fields,
        key: &str,
    ) -> NativeResult<Option<String>> {
        let i = *columns.get(key).ok_or_else(Self::missing_column)?;
        field_at(line, i)
    }

    pub fn parseIntOrNull(s: Option<&str>) -> Option<i32> {
        let value = s?;
        if value.is_ascii() {
            value.parse().ok()
        } else {
            integer::parseInt(&JStr::from(value)).ok()
        }
    }
    pub fn isValidManifestRecordLine(
        num_columns: i32,
        line: Option<&[Option<String>]>,
    ) -> NativeResult<bool> {
        let Some(row) = line.filter(|r| r.len() as i32 == num_columns) else {
            return Ok(false);
        };
        let first = row.first().ok_or_else(|| {
            exceptions::error(
                "java.lang.ArrayIndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        Ok(!first
            .as_deref()
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    r#"Cannot invoke "String.startsWith(String)" because "line[0]" is null"#,
                )
            })?
            .starts_with('['))
    }

    pub fn copy<'a>(record: impl Into<Option<&'a Self>>) -> NativeResult<Self> {
        let record=record.into().ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "picard.arrays.illumina.IlluminaManifestRecord.getIndex()" because "record" is null"#))?;
        // The copy constructor calls getChr(), while toString() uses the raw field.
        Ok(Self {
            chr: Some(record.getChr()?.to_owned()),
            ..record.clone()
        })
    }
    pub fn getLine(&self) -> String {
        let fields = self.original_line.borrow();
        let mut result = String::new();
        for (i, value) in fields.iter().enumerate() {
            if i != 0 {
                result.push(',');
            }
            if let Some(value) = value {
                result.push_str(value);
            }
        }
        result
    }
    pub fn getIlmnId(&self) -> Option<&str> {
        self.ilmn_id.as_deref()
    }
    pub fn getName(&self) -> Option<&str> {
        self.name.as_deref()
    }
    pub fn getIlmnStrand(&self) -> IlluminaStrand {
        self.ilmn_strand
    }
    pub fn getSnp(&self) -> &str {
        &self.snp
    }
    pub fn isIndel(&self) -> bool {
        matches!(self.snp.as_str(), "[D/I]" | "[I/D]")
    }
    pub fn isAmbiguous(&self) -> bool {
        matches!(self.snp.as_str(), "[A/T]" | "[T/A]" | "[C/G]" | "[G/C]")
    }
    pub fn isSnp(&self) -> bool {
        !self.isIndel()
    }
    pub fn getAddressAId(&self) -> Option<&str> {
        self.address_a_id.as_deref()
    }
    pub fn getAlleleAProbeSeq(&self) -> Option<&str> {
        self.allele_a_probe_seq.as_deref()
    }
    pub fn getAddressBId(&self) -> Option<&str> {
        self.address_b_id.as_deref()
    }
    pub fn getAlleleBProbeSeq(&self) -> Option<&str> {
        self.allele_b_probe_seq.as_deref()
    }
    pub fn getGenomeBuild(&self) -> &str {
        &self.genome_build
    }
    pub fn getMajorGenomeBuild(&self) -> &str {
        &self.major_genome_build
    }
    pub fn getHgGenomeBuild(&self) -> Option<&str> {
        self.hg_genome_build.as_deref()
    }
    pub fn setHgGenomeBuild(&mut self, value: Option<String>) {
        self.hg_genome_build = value;
    }
    pub fn getChr(&self) -> NativeResult<&str> {
        let chr = self.chr.as_deref().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                r#"Cannot invoke "String.trim()" because "this.chr" is null"#,
            )
        })?;
        Ok(if chr.trim_matches(|c| c <= ' ') == "XY" {
            "X"
        } else {
            chr
        })
    }
    pub fn getPosition(&self) -> i32 {
        self.position
    }
    pub fn getPloidy(&self) -> Option<&str> {
        self.ploidy.as_deref()
    }
    pub fn getSpecies(&self) -> Option<&str> {
        self.species.as_deref()
    }
    pub fn getSource(&self) -> Option<&str> {
        self.source.as_deref()
    }
    pub fn getSourceVersion(&self) -> Option<&str> {
        self.source_version.as_deref()
    }
    pub fn getSourceStrand(&self) -> IlluminaStrand {
        self.source_strand
    }
    pub fn getSourceSeq(&self) -> Option<&str> {
        self.source_seq.as_deref()
    }
    pub fn getTopGenomicSeq(&self) -> Option<&str> {
        self.top_genomic_seq.as_deref()
    }
    pub fn getBeadSetId(&self) -> i32 {
        self.bead_set_id
    }
    pub fn getExpClusters(&self) -> Option<&str> {
        self.exp_clusters.as_deref()
    }
    pub fn getRefStrand(&self) -> Strand {
        self.ref_strand
    }
    pub fn getIntensityOnly(&self) -> bool {
        self.intensity_only
    }

    pub fn getMajorGenomeBuildFor(genome_build: Option<&str>) -> NativeResult<&str> {
        let build = genome_build.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                r#"Cannot invoke "String.indexOf(int)" because "genomeBuild" is null"#,
            )
        })?;
        Ok(build
            .split_once('.')
            .map_or(build, |(major, _)| major)
            .trim_matches(|c| c <= ' '))
    }
    pub fn getHgGenomeBuildFor(major: Option<&str>) -> &'static str {
        match major {
            Some("35") => "HG17",
            Some("36") => "HG18",
            Some("37") => "HG19",
            _ => "UNKNOWN",
        }
    }
    pub fn getIndex(&self) -> i32 {
        self.index
    }
    pub fn toString(&self) -> String {
        format!(
            "IlluminaManifestRecord{{name='{}', snp='{}', chr='{}', position={}}}",
            self.name.as_deref().unwrap_or("null"),
            self.snp,
            self.chr.as_deref().unwrap_or("null"),
            self.position
        )
    }
}

impl fmt::Display for IlluminaManifestRecord {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.toString())
    }
}
