//! Port of picard.arrays.illumina.IlluminaBPMFile.
#![allow(non_snake_case)]

use super::{
    illumina_bpm_locus_entry::IlluminaBPMLocusEntry, illumina_manifest_record::IlluminaStrand,
    infinium_data_file::InfiniumDataFile,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::tribble::annotation::Strand;
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
use std::{collections::BTreeSet, fs::File, ops::Deref, path::Path};

pub struct IlluminaBPMFile {
    data: InfiniumDataFile,
    manifestName: String,
    controlConfig: String,
    numLoci: i32,
    locusEntries: Vec<IlluminaBPMLocusEntry>,
    allNormalizationIds: Vec<i32>,
    uniqueNormalizationIds: Vec<i32>,
}

impl Deref for IlluminaBPMFile {
    type Target = InfiniumDataFile;

    fn deref(&self) -> &Self::Target {
        &self.data
    }
}

impl IlluminaBPMFile {
    const BPM_IDENTIFIER: &'static str = "BPM";

    pub fn new(bpmFile: impl AsRef<Path>) -> NativeResult<Self> {
        let path = bpmFile.as_ref();
        let stream = File::open(path).map_err(|err| {
            let reason = err.to_string();
            let reason = reason.split(" (os error ").next().unwrap_or(&reason);
            format!(
                "java.io.FileNotFoundException: {} ({reason})",
                path.display()
            )
        })?;
        if stream.metadata().is_ok_and(|m| m.is_dir()) {
            return Err(format!(
                "java.io.FileNotFoundException: {} (Is a directory)",
                path.display()
            )
            .into());
        }
        let mut bpm = Self {
            data: InfiniumDataFile::new(stream, true)?,
            manifestName: String::new(),
            controlConfig: String::new(),
            numLoci: 0,
            locusEntries: Vec::new(),
            allNormalizationIds: Vec::new(),
            uniqueNormalizationIds: Vec::new(),
        };
        bpm.parse()?;
        Ok(bpm)
    }

    pub fn close(&mut self) -> NativeResult<()> {
        self.data.close()
    }

    fn parse(&mut self) -> NativeResult<()> {
        let result = (|| {
            let mut bytes = [0; Self::BPM_IDENTIFIER.len()];
            for byte in &mut bytes {
                *byte = self.data.parseByte()? as u8;
            }
            // This identifier alone uses Java's default UTF-8 decoder. A UTF-8
            // surrogate triplet consumes three bytes for one replacement char.
            let identifier = match bytes {
                [0xed, 0xa0..=0xbf, 0x80..=0xbf] => "\u{fffd}".to_owned(),
                _ => String::from_utf8_lossy(&bytes).into_owned(),
            };
            self.data.setIdentifier(Some(identifier.clone()));
            if identifier != Self::BPM_IDENTIFIER {
                return Err(format!(
                    "picard.PicardException: Invalid identifier '{identifier}' for BPM file"
                )
                .into());
            }
            let fileVersion = i32::from(self.data.parseByte()?);
            self.data.setFileVersion(fileVersion);
            if self.data.getFileVersion() != 1 {
                return Err(format!(
                    "picard.PicardException: Unknown BPM version ({})",
                    self.data.getFileVersion()
                )
                .into());
            }
            let version = self.data.parseInt()? & !0x1000;
            if !(3..=5).contains(&version) {
                return Err(
                    format!("picard.PicardException: Unsupported BPM version ({version})").into(),
                );
            }
            self.manifestName = self.data.parseString()?;
            self.controlConfig = self.data.parseString()?;
            self.numLoci = self.data.parseInt()?;
            self.readData()
        })();
        // parse() closes the cached stream in a finally block, even on failure.
        self.data.close()?;
        result
    }

    fn readData(&mut self) -> NativeResult<()> {
        self.data.skipBytes(self.numLoci.wrapping_mul(4))?;
        if self.numLoci < 0 {
            return Err(format!("java.lang.NegativeArraySizeException: {}", self.numLoci).into());
        }
        if self.numLoci >= i32::MAX - 1 {
            return Err("java.lang.OutOfMemoryError: Requested array size exceeds VM limit".into());
        }
        let n = self.numLoci as usize;
        // Grow only as names are received. A damaged count must not allocate
        // a whole manifest before the first missing name reports EOF.
        let mut names = Vec::new();
        for _ in 0..n {
            let name = self.data.parseString()?;
            names
                .try_reserve(1)
                .map_err(|_| "java.lang.OutOfMemoryError: Java heap space")?;
            names.push(name);
        }
        self.allNormalizationIds = self.data.parseByteArrayAsInts(self.numLoci)?;
        let mut unique = BTreeSet::new();
        self.locusEntries
            .try_reserve_exact(n)
            .map_err(|_| "java.lang.OutOfMemoryError: Java heap space")?;
        // A default entry has index -1. A real entry cannot use this value,
        // since the array access below performs Java's bounds check first.
        self.locusEntries.resize_with(n, IlluminaBPMLocusEntry::new);
        for _ in 0..n {
            let mut entry = self.parseLocusEntry()?;
            let index = entry.index;
            let i = index as usize;
            let normId = self.allNormalizationIds.get_mut(i).ok_or_else(|| {
                format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {n}")
            })?;
            if *normId > 100 {
                return Err(format!(
                    "picard.PicardException: Invalid normalization ID: {normId} for name: {}",
                    entry.name
                )
                .into());
            }
            entry.normalizationId = *normId + 100 * entry.assayType;
            *normId = entry.normalizationId;
            unique.insert(entry.normalizationId);
            if self.locusEntries[i].index != -1 {
                return Err(format!(
                    "picard.PicardException: Duplicate locus entry for index: {index} '{}",
                    entry.name
                )
                .into());
            }
            self.locusEntries[i] = entry;
            if names[i] != self.locusEntries[i].name {
                return Err(
                    format!("picard.PicardException: Mismatch in names at index: {index}").into(),
                );
            }
        }
        self.uniqueNormalizationIds = unique.into_iter().collect();
        Ok(())
    }

    fn parseLocusEntry(&mut self) -> NativeResult<IlluminaBPMLocusEntry> {
        let data = &mut self.data;
        let mut entry = IlluminaBPMLocusEntry::new();
        entry.version = data.parseInt()?;
        if !(6..=8).contains(&entry.version) {
            return Err(format!(
                "picard.PicardException: Unsupported Locus version: {}",
                entry.version
            )
            .into());
        }
        entry.ilmnId = data.parseString()?;
        entry.name = data.parseString()?;
        data.parseString()?;
        data.parseString()?;
        data.parseString()?;
        entry.index = data.parseInt()?.wrapping_sub(1);
        data.parseString()?;
        let ilmnStrand = data.parseString()?;
        if !ilmnStrand.is_empty() {
            entry.ilmnStrand = IlluminaStrand::valueOf(&ilmnStrand)?;
        }
        entry.snp = data.parseString()?;
        entry.chrom = data.parseString()?;
        entry.ploidy = data.parseString()?;
        entry.species = data.parseString()?;
        entry.mapInfo = parseInt(&JStr::from(data.parseString()?.as_str()))?;
        entry.topGenomicSeq = Some(data.parseString()?);
        entry.customerStrand = data.parseString()?;
        entry.addressA = data.parseInt()?;
        entry.addressB = data.parseInt()?;
        entry.alleleAProbeSeq = Some(data.parseString()?);
        entry.alleleBProbeSeq = Some(data.parseString()?);
        entry.genomeBuild = data.parseString()?;
        entry.source = data.parseString()?;
        entry.sourceVersion = data.parseString()?;
        let sourceStrand = data.parseString()?;
        if !sourceStrand.is_empty() {
            entry.sourceStrand = IlluminaStrand::valueOf(&sourceStrand)?;
        }
        entry.sourceSeq = Some(data.parseString()?);
        data.parseByte()?;
        entry.expClusters = i32::from(data.parseByte()?);
        entry.intensityOnly =
            match data.parseByte()? {
                0 => false,
                1 => true,
                value => return Err(format!(
                    "picard.PicardException: Unexpected value ('{value}') for intensity_only field"
                )
                .into()),
            };
        entry.assayType = i32::from(data.parseByte()?);
        if entry.version >= 7 {
            entry.fracA = data.parseFloat()?;
            entry.fracC = data.parseFloat()?;
            entry.fracT = data.parseFloat()?;
            entry.fracG = data.parseFloat()?;
        }
        if entry.version == 8 {
            let refStrand = data.parseString()?;
            entry.refStrand = refStrand
                .chars()
                .next()
                .map_or(Strand::NONE, Strand::decodeChar);
        }
        if !(0..=2).contains(&entry.assayType) {
            return Err(format!(
                "picard.PicardException: Invalid assay_type '{}' in BPM file",
                entry.assayType
            )
            .into());
        }
        if (entry.assayType == 0) != (entry.addressB == 0) {
            return Err(format!(
                "picard.PicardException: Invalid assay_type '{}' for address B '{}' in BPM file",
                entry.assayType, entry.addressB
            )
            .into());
        }
        Ok(entry)
    }

    pub fn getManifestName(&self) -> &str {
        &self.manifestName
    }

    pub fn getControlConfig(&self) -> &str {
        &self.controlConfig
    }

    pub fn getLocusEntries(&self) -> &[IlluminaBPMLocusEntry] {
        &self.locusEntries
    }

    pub fn getAllNormalizationIds(&self) -> &[i32] {
        &self.allNormalizationIds
    }

    pub fn getUniqueNormalizationIds(&self) -> &[i32] {
        &self.uniqueNormalizationIds
    }

    pub fn getLocusEntriesMut(&mut self) -> &mut [IlluminaBPMLocusEntry] {
        &mut self.locusEntries
    }

    pub fn getAllNormalizationIdsMut(&mut self) -> &mut [i32] {
        &mut self.allNormalizationIds
    }

    pub fn getUniqueNormalizationIdsMut(&mut self) -> &mut [i32] {
        &mut self.uniqueNormalizationIds
    }
}
