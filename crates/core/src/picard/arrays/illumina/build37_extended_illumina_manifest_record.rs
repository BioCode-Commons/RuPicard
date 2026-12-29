//! Extra Build37 columns on an Illumina assay row.
#![allow(non_snake_case)]

use super::illumina_manifest_record::{
    ColumnMap, Fields, IlluminaManifestRecord, SharedLine, field_at,
};
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{tribble::annotation::Strand, variant::variantcontext::Allele};
use std::{
    cell::{OnceCell, RefCell},
    fmt,
    ops::{Deref, DerefMut},
    rc::Rc,
};

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub enum Flag {
    PASS,
    DUPE,
    ILLUMINA_FLAGGED,
    LIFTOVER_FAILED,
    UNSUPPORTED_GENOME_BUILD,
    PROBE_SEQUENCE_MISMATCH,
    MISSING_ALLELE_B_PROBESEQ,
    SOURCE_SEQUENCE_INVALID,
    INDEL_NOT_FOUND,
    INDEL_CONFLICT,
    // Historical flags still found in existing manifests.
    PROBE_SEQUENCE_STRAND_INVALID,
    SOURCE_SEQUENCE_MISMATCH,
    SOURCE_SEQUENCE_STRAND_INVALID,
    SEQUENCE_MISMATCH,
    INDEL_SEQ_MISMATCH,
    INDEL_EXTENSION_ERROR,
}

impl Flag {
    pub const VALUES: [Self; 16] = [
        Self::PASS,
        Self::DUPE,
        Self::ILLUMINA_FLAGGED,
        Self::LIFTOVER_FAILED,
        Self::UNSUPPORTED_GENOME_BUILD,
        Self::PROBE_SEQUENCE_MISMATCH,
        Self::MISSING_ALLELE_B_PROBESEQ,
        Self::SOURCE_SEQUENCE_INVALID,
        Self::INDEL_NOT_FOUND,
        Self::INDEL_CONFLICT,
        Self::PROBE_SEQUENCE_STRAND_INVALID,
        Self::SOURCE_SEQUENCE_MISMATCH,
        Self::SOURCE_SEQUENCE_STRAND_INVALID,
        Self::SEQUENCE_MISMATCH,
        Self::INDEL_SEQ_MISMATCH,
        Self::INDEL_EXTENSION_ERROR,
    ];
    pub const fn name(self) -> &'static str {
        match self {
            Self::PASS => "PASS",
            Self::DUPE => "DUPE",
            Self::ILLUMINA_FLAGGED => "ILLUMINA_FLAGGED",
            Self::LIFTOVER_FAILED => "LIFTOVER_FAILED",
            Self::UNSUPPORTED_GENOME_BUILD => "UNSUPPORTED_GENOME_BUILD",
            Self::PROBE_SEQUENCE_MISMATCH => "PROBE_SEQUENCE_MISMATCH",
            Self::MISSING_ALLELE_B_PROBESEQ => "MISSING_ALLELE_B_PROBESEQ",
            Self::SOURCE_SEQUENCE_INVALID => "SOURCE_SEQUENCE_INVALID",
            Self::INDEL_NOT_FOUND => "INDEL_NOT_FOUND",
            Self::INDEL_CONFLICT => "INDEL_CONFLICT",
            Self::PROBE_SEQUENCE_STRAND_INVALID => "PROBE_SEQUENCE_STRAND_INVALID",
            Self::SOURCE_SEQUENCE_MISMATCH => "SOURCE_SEQUENCE_MISMATCH",
            Self::SOURCE_SEQUENCE_STRAND_INVALID => "SOURCE_SEQUENCE_STRAND_INVALID",
            Self::SEQUENCE_MISMATCH => "SEQUENCE_MISMATCH",
            Self::INDEL_SEQ_MISMATCH => "INDEL_SEQ_MISMATCH",
            Self::INDEL_EXTENSION_ERROR => "INDEL_EXTENSION_ERROR",
        }
    }
    pub fn valueOf<'a>(name: impl Into<Option<&'a str>>) -> NativeResult<Self> {
        let name = name
            .into()
            .ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Name is null"))?;
        Self::VALUES.into_iter().find(|flag|flag.name()==name).ok_or_else(||exceptions::error("java.lang.IllegalArgumentException", format!("No enum constant picard.arrays.illumina.Build37ExtendedIlluminaManifestRecord.Flag.{name}")).into())
    }
}
impl fmt::Display for Flag {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

#[derive(Clone, Debug)]
pub struct Build37ExtendedIlluminaManifestRecord {
    base: IlluminaManifestRecord,
    pub b37Chr: Option<String>,
    pub b37Pos: Option<i32>,
    pub snpRefAllele: Option<String>,
    pub snpAlleleA: Option<String>,
    pub snpAlleleB: Option<String>,
    pub rsId: Option<String>,
    pub flag: Option<Flag>,
    a_allele: OnceCell<Allele>,
    b_allele: OnceCell<Allele>,
    ref_allele: OnceCell<Allele>,
    pub referenceStrand: Option<Strand>,
}
impl Deref for Build37ExtendedIlluminaManifestRecord {
    type Target = IlluminaManifestRecord;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}
impl DerefMut for Build37ExtendedIlluminaManifestRecord {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}
impl fmt::Display for Build37ExtendedIlluminaManifestRecord {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.base.fmt(f)
    }
}

impl Build37ExtendedIlluminaManifestRecord {
    pub fn new(columns: &ColumnMap, line: Fields, index: i32) -> NativeResult<Self> {
        Self::from_shared(columns, Rc::new(RefCell::new(line)), index)
    }
    pub fn from_shared<'a>(
        columns: impl Into<Option<&'a ColumnMap>>,
        line: impl Into<Option<SharedLine>>,
        index: i32,
    ) -> NativeResult<Self> {
        let base = IlluminaManifestRecord::from_shared(columns, line, index)?;
        let line = base.original_line.borrow();
        let end = line.len() as i32;
        let field = |offset: i32| field_at(&line, end - offset);
        let flag = Flag::valueOf(field(1)?.as_deref())?;
        // Failed rows skip all six preceding columns and keep explicit empty strings.
        let (b37Chr, b37Pos, snpRefAllele, snpAlleleA, snpAlleleB, rsId) =
            if matches!(flag, Flag::PASS | Flag::DUPE) {
                (
                    field(7)?,
                    IlluminaManifestRecord::parseIntOrNull(field(6)?.as_deref()),
                    field(5)?,
                    field(4)?,
                    field(3)?,
                    field(2)?,
                )
            } else {
                (
                    Some("0".to_owned()),
                    Some(0),
                    Some(String::new()),
                    Some(String::new()),
                    Some(String::new()),
                    Some(String::new()),
                )
            };
        drop(line);
        Ok(Self {
            base,
            b37Chr,
            b37Pos,
            snpRefAllele,
            snpAlleleA,
            snpAlleleB,
            rsId,
            flag: Some(flag),
            a_allele: OnceCell::new(),
            b_allele: OnceCell::new(),
            ref_allele: OnceCell::new(),
            referenceStrand: None,
        })
    }

    #[allow(clippy::too_many_arguments)]
    pub fn from_record<'a>(
        record: impl Into<Option<&'a IlluminaManifestRecord>>,
        flag: impl Into<Option<Flag>>,
        b37Chr: Option<String>,
        b37Pos: Option<i32>,
        snpRefAllele: Option<String>,
        snpAlleleA: Option<String>,
        snpAlleleB: Option<String>,
        rsId: Option<String>,
    ) -> NativeResult<Self> {
        Ok(Self {
            base: IlluminaManifestRecord::copy(record)?,
            flag: flag.into(),
            b37Chr,
            b37Pos,
            snpRefAllele,
            snpAlleleA,
            snpAlleleB,
            rsId,
            a_allele: OnceCell::new(),
            b_allele: OnceCell::new(),
            ref_allele: OnceCell::new(),
            referenceStrand: None,
        })
    }

    // The Java field is set to NO_CALL *before* Allele.create. Even if the
    // factory throws, subsequent accesses observe that cached no-call value.
    fn allele<'a>(
        &self,
        cache: &'a OnceCell<Allele>,
        value: Option<&str>,
    ) -> NativeResult<&'a Allele> {
        if let Some(allele) = cache.get() {
            return Ok(allele);
        }
        let Some(bases) = value.filter(|v| !self.isFail() && !v.is_empty()) else {
            return Ok(cache.get_or_init(|| Allele::NO_CALL));
        };
        match Allele::create(bases, Some(bases) == self.getSnpRefAllele()) {
            Ok(allele) => Ok(cache.get_or_init(|| allele)),
            Err(e) => {
                cache.get_or_init(|| Allele::NO_CALL);
                Err(format!("{}: {}", e.className(), e.getMessage()).into())
            }
        }
    }
    pub fn getAlleleA(&self) -> NativeResult<&Allele> {
        self.allele(&self.a_allele, self.getSnpAlleleA())
    }
    pub fn getAlleleB(&self) -> NativeResult<&Allele> {
        self.allele(&self.b_allele, self.getSnpAlleleB())
    }
    pub fn getRefAllele(&self) -> NativeResult<&Allele> {
        self.allele(&self.ref_allele, self.getSnpRefAllele())
    }
    pub fn getReferenceStrand(&self) -> Option<Strand> {
        self.referenceStrand
    }
    pub fn getB37Chr(&self) -> Option<&str> {
        self.b37Chr.as_deref()
    }
    pub fn getB37Pos(&self) -> Option<i32> {
        self.b37Pos
    }
    pub fn getSnpRefAllele(&self) -> Option<&str> {
        self.snpRefAllele.as_deref()
    }
    pub fn getSnpAlleleA(&self) -> Option<&str> {
        self.snpAlleleA.as_deref()
    }
    pub fn getSnpAlleleB(&self) -> Option<&str> {
        self.snpAlleleB.as_deref()
    }
    pub fn getRsId(&self) -> Option<&str> {
        self.rsId.as_deref()
    }
    pub fn isFail(&self) -> bool {
        !matches!(self.flag, Some(Flag::DUPE | Flag::PASS))
    }
    pub fn isDupe(&self) -> bool {
        self.flag == Some(Flag::DUPE)
    }
    pub fn getFlag(&self) -> Option<Flag> {
        self.flag
    }
    pub fn setRsId(&mut self, value: Option<String>) {
        self.rsId = value
    }
    pub fn setDupe(&mut self, is_dupe: bool) {
        if !self.isFail() && is_dupe {
            self.flag = Some(Flag::DUPE)
        }
    }
    pub fn getLine(&self) -> NativeResult<String> {
        // StringUtils.join emits empty base fields; String.join renders null
        // extensions as "null". The original line includes any old suffix.
        let mut line = self.base.getLine();
        let position = self.b37Pos.map(|n| n.to_string());
        let flag=self.flag.ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "picard.arrays.illumina.Build37ExtendedIlluminaManifestRecord$Flag.name()" because "this.flag" is null"#))?;
        for value in [
            self.getB37Chr(),
            position.as_deref(),
            self.getSnpRefAllele(),
            self.getSnpAlleleA(),
            self.getSnpAlleleB(),
            self.getRsId(),
            Some(flag.name()),
        ] {
            line.push(',');
            line.push_str(value.unwrap_or("null"));
        }
        Ok(line)
    }
}
