//! Port of picard.arrays.illumina.InfiniumGTCFile.
#![allow(non_snake_case)]

use super::{
    illumina_bpm_file::IlluminaBPMFile, infinium_data_file::InfiniumDataFile,
    infinium_file_toc::InfiniumFileTOC, infinium_gtc_record::InfiniumGTCRecord,
    infinium_transformation::InfiniumTransformation,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use std::{
    cell::Cell,
    fs::File,
    io::{self, Read},
    ops::{Deref, DerefMut},
    path::{Path, absolute},
    rc::Rc,
};

// A cached DataInputStream over ByteArrayInputStream can reset to its original
// mark after any amount of reading. Reuse the same bytes for every TOC entry.
struct MarkedInput {
    bytes: Vec<u8>,
    position: Rc<Cell<usize>>,
}

impl Read for MarkedInput {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let start = self.position.get();
        let n = (&self.bytes[start..]).read(buffer)?;
        self.position.set(start + n);
        Ok(n)
    }
}

struct IntensityPercentiles {
    p05: i32,
    p50: i32,
    p95: i32,
}

impl IntensityPercentiles {
    fn new(p05: i32, p50: i32, p95: i32) -> Self {
        Self { p05, p50, p95 }
    }
}

pub struct InfiniumGTCFile {
    data: InfiniumDataFile,
    position: Rc<Cell<usize>>,
    fields: GtcFields,
}

#[derive(Default)]
struct GtcFields {
    allNormalizationIds: Vec<i32>,
    uniqueNormalizationIds: Vec<i32>,
    normalizationTransformations: Option<Vec<InfiniumTransformation>>,
    redIntensityPercentiles: Option<IntensityPercentiles>,
    greenIntensityPercentiles: Option<IntensityPercentiles>,
    aaCalls: i32,
    abCalls: i32,
    bbCalls: i32,
    sampleName: Option<String>,
    samplePlate: Option<String>,
    sampleWell: Option<String>,
    clusterFile: Option<String>,
    snpManifest: Option<String>,
    imagingDate: Option<String>,
    autoCallDate: Option<String>,
    autoCallVersion: Option<String>,
    rawControlXIntensities: Option<Vec<i32>>,
    rawControlYIntensities: Option<Vec<i32>>,
    scannerName: Option<String>,
    pmtGreen: i32,
    pmtRed: i32,
    scannerVersion: Option<String>,
    imagingUser: Option<String>,
    callRate: f64,
    gender: Option<String>,
    numberOfSnps: i32,
    numCalls: i32,
    numNoCalls: i32,
    ploidy: i32,
    ploidyType: i32,
    logRDev: f32,
    p10GC: f32,
    p50GC: f32,
    numIntensityOnly: i32,
    sentrixBarcode: Option<String>,
    dx: i32,
    baseCalls: Option<Vec<[i8; 2]>>,
    rawXIntensities: Option<Vec<i32>>,
    rawYIntensities: Option<Vec<i32>>,
    normalizedXIntensities: Vec<f32>,
    normalizedYIntensities: Vec<f32>,
    bAlleleFreqs: Option<Vec<f32>>,
    logRRatios: Option<Vec<f32>>,
    RIlmn: Vec<f32>,
    thetaIlmn: Vec<f32>,
    genotypeBytes: Option<Vec<i8>>,
    genotypeScores: Option<Vec<f32>>,
}

impl Deref for InfiniumGTCFile {
    type Target = InfiniumDataFile;
    fn deref(&self) -> &Self::Target {
        &self.data
    }
}

impl DerefMut for InfiniumGTCFile {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.data
    }
}

fn bounds(index: i32, length: usize) -> Box<dyn std::error::Error> {
    format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"
    )
    .into()
}

fn element<T: Copy>(values: Option<&[T]>, index: i32, kind: &str, name: &str) -> NativeResult<T> {
    let values = values.ok_or_else(|| format!(
        "java.lang.NullPointerException: Cannot load from {kind} array because \"this.{name}\" is null"))?;
    values
        .get(index as usize)
        .copied()
        .ok_or_else(|| bounds(index, values.len()))
}

fn length(count: i32) -> NativeResult<usize> {
    if count < 0 {
        return Err(format!("java.lang.NegativeArraySizeException: {count}").into());
    }
    if count >= i32::MAX - 1 {
        return Err("java.lang.OutOfMemoryError: Requested array size exceeds VM limit".into());
    }
    Ok(count as usize)
}

impl InfiniumGTCFile {
    const NUM_SNPS: i16 = 1;
    const PLOIDY: i16 = 2;
    const PLOIDY_TYPE: i16 = 3;
    const SAMPLE_NAME: i16 = 10;
    const SAMPLE_PLATE: i16 = 11;
    const SAMPLE_WELL: i16 = 12;
    const CLUSTER_FILE: i16 = 100;
    const SNP_MANIFEST: i16 = 101;
    const IMAGING_DATE: i16 = 200;
    const AUTOCALL_DATE: i16 = 201;
    const AUTOCALL_VERSION: i16 = 300;
    const TRANSFORMATIONS: i16 = 400;
    const RAW_CONTROL_X_INTENSITIES: i16 = 500;
    const RAW_CONTROL_Y_INTENSITIES: i16 = 501;
    const RAW_X_INTENSITIES: i16 = 1000;
    const RAW_Y_INTESITIES: i16 = 1001;
    const GENOTYPES: i16 = 1002;
    const BASE_CALLS: i16 = 1003;
    const GENOTYPE_SCORES: i16 = 1004;
    const SCANNER_INFO: i16 = 1005;
    const CALL_RATE: i16 = 1006;
    const GENDER: i16 = 1007;
    const LOG_R_DEV: i16 = 1008;
    const P_10_GC: i16 = 1009;
    const DX: i16 = 1010;
    const EXTENDED_SAMPLE_DATA: i16 = 1011;
    const B_ALLELE_FREQS: i16 = 1012;
    const LOG_R_RATIOS: i16 = 1013;
    const INTENSITY_X_PERCENTILES: i16 = 1014;
    const INTENSITY_Y_PERCENTILES: i16 = 1015;
    const SENTRIX_ID: i16 = 1016;
    const IDENTIFIER_LENGTH: usize = 3;
    const NO_CALL_CHAR: i8 = b'-' as i8;
    const GTC_IDENTIFIER: &'static str = "gtc";
    pub const NO_CALL: i8 = 0;
    pub const AA_CALL: i8 = 1;
    pub const AB_CALL: i8 = 2;
    pub const BB_CALL: i8 = 3;

    pub fn new(gtc_file: impl AsRef<Path>, bpm_file: impl AsRef<Path>) -> NativeResult<Self> {
        let path = gtc_file.as_ref();
        let mut file = File::open(path).map_err(|e| {
            let reason = e.to_string();
            let reason = reason.split(" (os error ").next().unwrap_or(&reason);
            format!(
                "java.io.FileNotFoundException: {} ({reason})",
                path.display()
            )
        })?;
        if file.metadata().is_ok_and(|m| m.is_dir()) {
            return Err(format!(
                "java.io.FileNotFoundException: {} (Is a directory)",
                path.display()
            )
            .into());
        }
        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes)
            .map_err(|e| format!("java.io.IOException: {e}"))?;
        drop(file);
        let position = Rc::new(Cell::new(0));
        let data = InfiniumDataFile::new(
            MarkedInput {
                bytes,
                position: Rc::clone(&position),
            },
            false,
        )?;
        let mut gtc = Self {
            data,
            position,
            fields: GtcFields::default(),
        };
        gtc.loadNormalizationIds(bpm_file.as_ref())?;
        gtc.parse()?;
        gtc.normalizeAndCalculateStatistics()?;
        Ok(gtc)
    }

    pub fn close(&mut self) -> NativeResult<()> {
        // The original cached ByteArrayInputStream stays readable after close().
        Ok(())
    }

    fn loadNormalizationIds(&mut self, bpm_file: &Path) -> NativeResult<()> {
        let mut bpm = IlluminaBPMFile::new(bpm_file).map_err(|error| {
            if error.is::<io::Error>() || error.to_string().starts_with("java.io.") {
                let path = absolute(bpm_file).unwrap_or_else(|_| bpm_file.to_owned());
                format!(
                    "picard.PicardException: Error reading bpm file '{}'\nCaused by: {error}",
                    path.display()
                )
                .into()
            } else {
                error
            }
        })?;
        self.fields.allNormalizationIds = bpm.getAllNormalizationIds().to_owned();
        self.fields.uniqueNormalizationIds = bpm.getUniqueNormalizationIds().to_owned();
        bpm.close()
    }

    fn calculateStatistics(&mut self) {
        self.calculateRandTheta();
    }

    fn calculateRandTheta(&mut self) {
        let f = &mut self.fields;
        let n = f.normalizedXIntensities.len();
        f.thetaIlmn = Vec::with_capacity(n);
        f.RIlmn = Vec::with_capacity(n);
        for (&x, &y) in f
            .normalizedXIntensities
            .iter()
            .zip(&f.normalizedYIntensities)
        {
            let (x, y) = (f64::from(x), f64::from(y));
            f.thetaIlmn
                .push((2.0 * ((y / x).atan() / std::f64::consts::PI)) as f32);
            f.RIlmn.push((x + y) as f32);
        }
    }

    fn parse(&mut self) -> NativeResult<()> {
        let result = (|| -> NativeResult<()> {
            let mut bytes = [0; Self::IDENTIFIER_LENGTH];
            for byte in &mut bytes {
                *byte = self.data.parseByte()? as u8;
            }
            let identifier = match bytes {
                [0xed, 0xa0..=0xbf, 0x80..=0xbf] => "\u{fffd}".to_owned(),
                _ => String::from_utf8_lossy(&bytes).into_owned(),
            };
            self.data.setIdentifier(Some(identifier.clone()));
            if identifier != Self::GTC_IDENTIFIER {
                return Err(format!(
                    "picard.PicardException: Invalid identifier '{identifier}' for GTC file"
                )
                .into());
            }
            let version = self.data.parseByte()?;
            self.data.setFileVersion(i32::from(version));
            let count = self.data.parseInt()?;
            self.data.setNumberOfEntries(count);
            for toc in self.data.getTableOfContents()? {
                self.position.set(0);
                self.readData(&toc)?;
            }
            let f = &mut self.fields;
            if f.numCalls == 0 {
                f.numCalls = f.aaCalls.wrapping_add(f.abCalls).wrapping_add(f.bbCalls);
            }
            Ok(())
        })();
        self.close()?;
        result?;
        self.normalizeIntensities()
    }

    fn normalizeIntensities(&mut self) -> NativeResult<()> {
        let f = &self.fields;
        let n = length(f.numberOfSnps)?;
        let xs = f.rawXIntensities.as_deref().ok_or(
            "java.lang.NullPointerException: Cannot read the array length because \"this.rawXIntensities\" is null")?;
        // Do not trust a malformed inline count as an initial capacity.
        let mut nx = Vec::with_capacity(n.min(xs.len()));
        let mut ny = Vec::with_capacity(n.min(xs.len()));
        for (i, &raw_x) in xs.iter().enumerate() {
            let raw_y = element(
                f.rawYIntensities.as_deref(),
                i as i32,
                "int",
                "rawYIntensities",
            )?;
            let norm_index = f
                .allNormalizationIds
                .get(i)
                .map_or(-1, |&id| self.getAllNormIndex(id));
            let (x, y) = if norm_index != -1 {
                let transform = element(
                    f.normalizationTransformations.as_deref(),
                    norm_index,
                    "object",
                    "normalizationTransformations",
                )?;
                // Java rounds the subtraction to float, then widens before rotation.
                let temp_x = f64::from(raw_x as f32 - transform.getOffsetX());
                let temp_y = f64::from(raw_y as f32 - transform.getOffsetY());
                let theta = f64::from(transform.getTheta());
                let cos = theta.cos();
                let sin = theta.sin();
                let x2 = cos * temp_x + sin * temp_y;
                let mut y2 = -sin * temp_x + cos * temp_y;
                let mut x3 = x2 - f64::from(transform.getShear()) * y2;
                if x3 < 0.0 {
                    x3 = 0.0;
                }
                if y2 < 0.0 {
                    y2 = 0.0;
                }
                (
                    (x3 / f64::from(transform.getScaleX())) as f32,
                    (y2 / f64::from(transform.getScaleY())) as f32,
                )
            } else {
                (raw_x as f32, raw_y as f32)
            };
            if i >= n {
                return Err(bounds(i as i32, n));
            }
            nx.push(x);
            ny.push(y);
        }
        // The output length comes from NUM_SNPS even when the intensity arrays are shorter.
        for values in [&mut nx, &mut ny] {
            values
                .try_reserve_exact(n - values.len())
                .map_err(|_| "java.lang.OutOfMemoryError: Java heap space")?;
            values.resize(n, 0.0);
        }
        self.fields.normalizedXIntensities = nx;
        self.fields.normalizedYIntensities = ny;
        Ok(())
    }

    fn getAllNormIndex(&self, norm_id: i32) -> i32 {
        self.fields
            .uniqueNormalizationIds
            .iter()
            .position(|&id| id == norm_id)
            .map_or(-1, |i| i as i32)
    }

    fn readData(&mut self, toc: &InfiniumFileTOC) -> NativeResult<()> {
        match toc.getTableOfContentsId() {
            Self::NUM_SNPS => self.fields.numberOfSnps = toc.getOffset(),
            Self::PLOIDY => self.fields.ploidy = toc.getOffset(),
            Self::PLOIDY_TYPE => self.fields.ploidyType = toc.getOffset(),
            Self::SAMPLE_NAME => self.fields.sampleName = Some(self.data.parseStringAt(toc)?),
            Self::SAMPLE_PLATE => self.fields.samplePlate = Some(self.data.parseStringAt(toc)?),
            Self::SAMPLE_WELL => self.fields.sampleWell = Some(self.data.parseStringAt(toc)?),
            Self::CLUSTER_FILE => self.fields.clusterFile = Some(self.data.parseStringAt(toc)?),
            Self::SNP_MANIFEST => self.fields.snpManifest = Some(self.data.parseStringAt(toc)?),
            Self::IMAGING_DATE => self.fields.imagingDate = Some(self.data.parseStringAt(toc)?),
            Self::AUTOCALL_DATE => self.fields.autoCallDate = Some(self.data.parseStringAt(toc)?),
            Self::AUTOCALL_VERSION => {
                self.fields.autoCallVersion = Some(self.data.parseStringAt(toc)?)
            }
            Self::TRANSFORMATIONS => self.parseTransformations(toc)?,
            Self::RAW_CONTROL_X_INTENSITIES => {
                self.fields.rawControlXIntensities = Some(self.data.parseUnsignedShortArray(toc)?)
            }
            Self::RAW_CONTROL_Y_INTENSITIES => {
                self.fields.rawControlYIntensities = Some(self.data.parseUnsignedShortArray(toc)?)
            }
            Self::RAW_X_INTENSITIES => {
                self.fields.rawXIntensities = Some(self.data.parseUnsignedShortArray(toc)?)
            }
            Self::RAW_Y_INTESITIES => {
                self.fields.rawYIntensities = Some(self.data.parseUnsignedShortArray(toc)?)
            }
            Self::GENOTYPES => self.fields.genotypeBytes = Some(self.parseGenotypes(toc)?),
            Self::BASE_CALLS => self.fields.baseCalls = Some(self.parseBaseCalls(toc)?),
            Self::GENOTYPE_SCORES => {
                self.fields.genotypeScores = Some(self.data.parseFloatArray(toc)?)
            }
            Self::SCANNER_INFO => self.parseScannerInfo(toc)?,
            Self::CALL_RATE => self.fields.callRate = f64::from(self.data.parseFloatAt(toc)?),
            Self::GENDER => {
                self.data.skipBytes(toc.getOffset())?;
                // InputStream.read() yields an unsigned byte, or -1 at EOF.
                let c = match self.data.parseByte() {
                    Ok(b) => char::from(b as u8),
                    Err(e) if e.to_string() == "java.io.EOFException" => '\u{ffff}',
                    Err(e) => return Err(e),
                };
                self.fields.gender = Some(c.to_string());
            }
            Self::LOG_R_DEV => self.fields.logRDev = self.data.parseFloatAt(toc)?,
            Self::P_10_GC => self.fields.p10GC = self.data.parseFloatAt(toc)?,
            Self::DX => self.fields.dx = self.data.parseIntAt(toc)?,
            Self::EXTENDED_SAMPLE_DATA => self.parseExtendedSampleData(toc)?,
            Self::B_ALLELE_FREQS => {
                self.fields.bAlleleFreqs = Some(self.data.parseFloatArray(toc)?)
            }
            Self::LOG_R_RATIOS => self.fields.logRRatios = Some(self.data.parseFloatArray(toc)?),
            Self::INTENSITY_X_PERCENTILES | Self::INTENSITY_Y_PERCENTILES => {
                let p = IntensityPercentiles::new(
                    self.data.parseShortAt(toc)?,
                    self.data.parseShort()?,
                    self.data.parseShort()?,
                );
                if toc.getTableOfContentsId() == Self::INTENSITY_X_PERCENTILES {
                    self.fields.redIntensityPercentiles = Some(p);
                } else {
                    self.fields.greenIntensityPercentiles = Some(p);
                }
            }
            Self::SENTRIX_ID => self.fields.sentrixBarcode = Some(self.data.parseStringAt(toc)?),
            _ => {}
        }
        Ok(())
    }

    fn parseExtendedSampleData(&mut self, toc: &InfiniumFileTOC) -> NativeResult<()> {
        let f = &mut self.fields;
        f.p50GC = self.data.parseFloatAt(toc)?;
        f.numCalls = self.data.parseInt()?;
        f.numNoCalls = self.data.parseInt()?;
        f.numIntensityOnly = self.data.parseInt()?;
        Ok(())
    }

    fn parseScannerInfo(&mut self, toc: &InfiniumFileTOC) -> NativeResult<()> {
        let f = &mut self.fields;
        f.scannerName = Some(self.data.parseStringAt(toc)?);
        f.pmtGreen = self.data.parseInt()?;
        f.pmtRed = self.data.parseInt()?;
        f.scannerVersion = Some(self.data.parseString()?);
        f.imagingUser = Some(self.data.parseString()?);
        Ok(())
    }

    fn parseGenotypes(&mut self, toc: &InfiniumFileTOC) -> NativeResult<Vec<i8>> {
        let mut calls = Vec::new();
        let f = &mut self.fields;
        for byte in self.data.parseByteArray(toc)? {
            let value = byte as i8;
            match value {
                Self::AA_CALL => f.aaCalls = f.aaCalls.wrapping_add(1),
                Self::AB_CALL => f.abCalls = f.abCalls.wrapping_add(1),
                Self::BB_CALL => f.bbCalls = f.bbCalls.wrapping_add(1),
                _ => {}
            }
            calls.push(value);
        }
        Ok(calls)
    }

    fn parseBaseCalls(&mut self, toc: &InfiniumFileTOC) -> NativeResult<Vec<[i8; 2]>> {
        let count = length(self.data.parseIntAt(toc)?)?;
        let mut calls = Vec::with_capacity(count.min(8192));
        for _ in 0..count {
            let mut pair = [self.data.parseByte()?, self.data.parseByte()?];
            for c in &mut pair {
                if *c == 0 {
                    *c = Self::NO_CALL_CHAR;
                }
            }
            calls.push(pair);
        }
        Ok(calls)
    }

    fn parseTransformations(&mut self, toc: &InfiniumFileTOC) -> NativeResult<()> {
        let count = length(self.data.parseIntAt(toc)?)?;
        let mut transforms = Vec::with_capacity(count.min(8192));
        for _ in 0..count {
            let mut x = InfiniumTransformation::default();
            x.setVersion(self.data.parseInt()?);
            x.setOffsetX(self.data.parseFloat()?);
            x.setOffsetY(self.data.parseFloat()?);
            x.setScaleX(self.data.parseFloat()?);
            x.setScaleY(self.data.parseFloat()?);
            x.setShear(self.data.parseFloat()?);
            x.setTheta(self.data.parseFloat()?);
            x.setReserved1(self.data.parseFloat()?);
            x.setReserved2(self.data.parseFloat()?);
            x.setReserved3(self.data.parseFloat()?);
            x.setReserved4(self.data.parseFloat()?);
            x.setReserved5(self.data.parseFloat()?);
            x.setReserved6(self.data.parseFloat()?);
            transforms.push(x);
        }
        self.fields.normalizationTransformations = Some(transforms);
        Ok(())
    }

    fn normalizeAndCalculateStatistics(&mut self) -> NativeResult<()> {
        // The original constructor performs this normalization again after parse().
        self.normalizeIntensities()?;
        self.calculateStatistics();
        Ok(())
    }

    pub fn getRecord(&self, index: i32) -> NativeResult<InfiniumGTCRecord> {
        Ok(InfiniumGTCRecord::new(
            element(self.getRawXIntensities(), index, "int", "rawXIntensities")?,
            element(self.getRawYIntensities(), index, "int", "rawYIntensities")?,
            element(
                self.getGenotypeBytes(),
                index,
                "byte/boolean",
                "genotypeBytes",
            )?,
            element(self.getGenotypeScores(), index, "float", "genotypeScores")?,
            element(
                self.getNormalizedXIntensities(),
                index,
                "float",
                "normalizedXIntensities",
            )?,
            element(
                self.getNormalizedYIntensities(),
                index,
                "float",
                "normalizedYIntensities",
            )?,
            element(self.getRIlmn(), index, "float", "RIlmn")?,
            element(self.getThetaIlmn(), index, "float", "thetaIlmn")?,
            element(self.getbAlleleFreqs(), index, "float", "bAlleleFreqs")?,
            element(self.getLogRRatios(), index, "float", "logRRatios")?,
        ))
    }

    pub fn getHetPercent(&self) -> f64 {
        f64::from(self.fields.abCalls) / f64::from(self.fields.numCalls)
    }

    pub fn getSampleName(&self) -> Option<&str> {
        self.fields.sampleName.as_deref()
    }
    pub fn getSamplePlate(&self) -> Option<&str> {
        self.fields.samplePlate.as_deref()
    }
    pub fn getSampleWell(&self) -> Option<&str> {
        self.fields.sampleWell.as_deref()
    }
    pub fn getClusterFile(&self) -> Option<&str> {
        self.fields.clusterFile.as_deref()
    }
    pub fn getSnpManifest(&self) -> Option<&str> {
        self.fields.snpManifest.as_deref()
    }
    pub fn getImagingDate(&self) -> Option<&str> {
        self.fields.imagingDate.as_deref()
    }
    pub fn getAutoCallDate(&self) -> Option<&str> {
        self.fields.autoCallDate.as_deref()
    }
    pub fn getAutoCallVersion(&self) -> Option<&str> {
        self.fields.autoCallVersion.as_deref()
    }
    pub fn getRawControlXIntensitiesMut(&mut self) -> Option<&mut [i32]> {
        self.fields.rawControlXIntensities.as_deref_mut()
    }
    pub fn getRawControlXIntensities(&self) -> Option<&[i32]> {
        self.fields.rawControlXIntensities.as_deref()
    }
    pub fn getRawControlYIntensitiesMut(&mut self) -> Option<&mut [i32]> {
        self.fields.rawControlYIntensities.as_deref_mut()
    }
    pub fn getRawControlYIntensities(&self) -> Option<&[i32]> {
        self.fields.rawControlYIntensities.as_deref()
    }
    pub fn getScannerName(&self) -> Option<&str> {
        self.fields.scannerName.as_deref()
    }
    pub fn getPmtGreen(&self) -> i32 {
        self.fields.pmtGreen
    }
    pub fn getPmtRed(&self) -> i32 {
        self.fields.pmtRed
    }
    pub fn getScannerVersion(&self) -> Option<&str> {
        self.fields.scannerVersion.as_deref()
    }
    pub fn getImagingUser(&self) -> Option<&str> {
        self.fields.imagingUser.as_deref()
    }
    pub fn getCallRate(&self) -> f64 {
        self.fields.callRate
    }
    pub fn getGender(&self) -> Option<&str> {
        self.fields.gender.as_deref()
    }
    pub fn getNumberOfSnps(&self) -> i32 {
        self.fields.numberOfSnps
    }
    pub fn getNumCalls(&self) -> i32 {
        self.fields.numCalls
    }
    pub fn getNumNoCalls(&self) -> i32 {
        self.fields.numNoCalls
    }
    pub fn getPloidy(&self) -> i32 {
        self.fields.ploidy
    }
    pub fn getPloidyType(&self) -> i32 {
        self.fields.ploidyType
    }
    pub fn getLogRDev(&self) -> f32 {
        self.fields.logRDev
    }
    pub fn getP10GC(&self) -> f32 {
        self.fields.p10GC
    }
    pub fn getP50GC(&self) -> f32 {
        self.fields.p50GC
    }
    pub fn getNumIntensityOnly(&self) -> i32 {
        self.fields.numIntensityOnly
    }
    pub fn getAaCalls(&self) -> i64 {
        i64::from(self.fields.aaCalls)
    }
    pub fn getBbCalls(&self) -> i64 {
        i64::from(self.fields.bbCalls)
    }
    pub fn getSentrixBarcode(&self) -> Option<&str> {
        self.fields.sentrixBarcode.as_deref()
    }
    pub fn getDx(&self) -> i32 {
        self.fields.dx
    }
    pub fn getBaseCallsMut(&mut self) -> Option<&mut [[i8; 2]]> {
        self.fields.baseCalls.as_deref_mut()
    }
    pub fn getBaseCalls(&self) -> Option<&[[i8; 2]]> {
        self.fields.baseCalls.as_deref()
    }
    pub fn getAbCalls(&self) -> i32 {
        self.fields.abCalls
    }
    pub fn getRawXIntensitiesMut(&mut self) -> Option<&mut [i32]> {
        self.fields.rawXIntensities.as_deref_mut()
    }
    pub fn getRawXIntensities(&self) -> Option<&[i32]> {
        self.fields.rawXIntensities.as_deref()
    }
    pub fn getRawYIntensitiesMut(&mut self) -> Option<&mut [i32]> {
        self.fields.rawYIntensities.as_deref_mut()
    }
    pub fn getRawYIntensities(&self) -> Option<&[i32]> {
        self.fields.rawYIntensities.as_deref()
    }
    pub fn getNormalizedXIntensitiesMut(&mut self) -> Option<&mut [f32]> {
        Some(&mut self.fields.normalizedXIntensities)
    }
    pub fn getNormalizedXIntensities(&self) -> Option<&[f32]> {
        Some(&self.fields.normalizedXIntensities)
    }
    pub fn getNormalizedYIntensitiesMut(&mut self) -> Option<&mut [f32]> {
        Some(&mut self.fields.normalizedYIntensities)
    }
    pub fn getNormalizedYIntensities(&self) -> Option<&[f32]> {
        Some(&self.fields.normalizedYIntensities)
    }
    pub fn getbAlleleFreqsMut(&mut self) -> Option<&mut [f32]> {
        self.fields.bAlleleFreqs.as_deref_mut()
    }
    pub fn getbAlleleFreqs(&self) -> Option<&[f32]> {
        self.fields.bAlleleFreqs.as_deref()
    }
    pub fn getLogRRatiosMut(&mut self) -> Option<&mut [f32]> {
        self.fields.logRRatios.as_deref_mut()
    }
    pub fn getLogRRatios(&self) -> Option<&[f32]> {
        self.fields.logRRatios.as_deref()
    }
    pub fn getRIlmnMut(&mut self) -> Option<&mut [f32]> {
        Some(&mut self.fields.RIlmn)
    }
    pub fn getRIlmn(&self) -> Option<&[f32]> {
        Some(&self.fields.RIlmn)
    }
    pub fn getThetaIlmnMut(&mut self) -> Option<&mut [f32]> {
        Some(&mut self.fields.thetaIlmn)
    }
    pub fn getThetaIlmn(&self) -> Option<&[f32]> {
        Some(&self.fields.thetaIlmn)
    }
    pub fn getGenotypeBytesMut(&mut self) -> Option<&mut [i8]> {
        self.fields.genotypeBytes.as_deref_mut()
    }
    pub fn getGenotypeBytes(&self) -> Option<&[i8]> {
        self.fields.genotypeBytes.as_deref()
    }
    pub fn getGenotypeScoresMut(&mut self) -> Option<&mut [f32]> {
        self.fields.genotypeScores.as_deref_mut()
    }
    pub fn getGenotypeScores(&self) -> Option<&[f32]> {
        self.fields.genotypeScores.as_deref()
    }
    pub fn getRawControlXIntensity(&self, index: i32) -> NativeResult<i32> {
        element(
            self.getRawControlXIntensities(),
            index,
            "int",
            "rawControlXIntensities",
        )
    }
    pub fn getRawControlYIntensity(&self, index: i32) -> NativeResult<i32> {
        element(
            self.getRawControlYIntensities(),
            index,
            "int",
            "rawControlYIntensities",
        )
    }
    pub fn getP05Red(&self) -> NativeResult<i32> {
        self.fields.redIntensityPercentiles.as_ref().map(|p|p.p05).ok_or_else(||r#"java.lang.NullPointerException: Cannot read field "p05" because "this.redIntensityPercentiles" is null"#.into())
    }
    pub fn getP50Red(&self) -> NativeResult<i32> {
        self.fields.redIntensityPercentiles.as_ref().map(|p|p.p50).ok_or_else(||r#"java.lang.NullPointerException: Cannot read field "p50" because "this.redIntensityPercentiles" is null"#.into())
    }
    pub fn getP95Red(&self) -> NativeResult<i32> {
        self.fields.redIntensityPercentiles.as_ref().map(|p|p.p95).ok_or_else(||r#"java.lang.NullPointerException: Cannot read field "p95" because "this.redIntensityPercentiles" is null"#.into())
    }
    pub fn getP05Green(&self) -> NativeResult<i32> {
        self.fields.greenIntensityPercentiles.as_ref().map(|p|p.p05).ok_or_else(||r#"java.lang.NullPointerException: Cannot read field "p05" because "this.greenIntensityPercentiles" is null"#.into())
    }
    pub fn getP50Green(&self) -> NativeResult<i32> {
        self.fields.greenIntensityPercentiles.as_ref().map(|p|p.p50).ok_or_else(||r#"java.lang.NullPointerException: Cannot read field "p50" because "this.greenIntensityPercentiles" is null"#.into())
    }
    pub fn getP95Green(&self) -> NativeResult<i32> {
        self.fields.greenIntensityPercentiles.as_ref().map(|p|p.p95).ok_or_else(||r#"java.lang.NullPointerException: Cannot read field "p95" because "this.greenIntensityPercentiles" is null"#.into())
    }
}

// Temporary value conversion for the existing GtcToVcf caller.
pub(in crate::picard::arrays) use legacy::{Field, Gtc, load};
mod legacy {
    use super::InfiniumGTCFile;
    use crate::helpers::hts_records::exception;
    use rupicard_boundary::{
        channel::{Channel, Fault, Transport},
        value::Value,
        wire::JavaString,
    };
    use std::collections::BTreeMap;
    pub(in crate::picard::arrays) enum Field {
        Scalar(Value),
        Integers(Vec<i32>),
        Bases(Vec<[u8; 2]>),
        Floats(Vec<f32>),
    }
    pub(in crate::picard::arrays) struct Gtc {
        pub fields: BTreeMap<&'static str, Field>,
        pub snps: i32,
        pub calls: i32,
    }
    pub(in crate::picard::arrays) fn load<T: Transport>(
        ch: &mut Channel<T>,
        path: &JavaString,
        bpm: &JavaString,
    ) -> Result<Gtc, Fault> {
        let file =
            InfiniumGTCFile::new(path.to_string_lossy(), bpm.to_string_lossy()).map_err(|e| {
                let error = e.to_string();
                let (class, text) = error
                    .split_once(": ")
                    .map_or((error.as_str(), None), |(class, text)| {
                        (class, Some(text.to_owned()))
                    });
                exception(ch, class, text)
            })?;
        let het = file.getHetPercent();
        let f = file.fields;
        let mut fields = BTreeMap::new();
        fields.insert("Identifier", Field::Scalar(Value::str("gtc")));
        fields.insert("HetPercent", Field::Scalar(Value::double(het)));
        fields.insert("CallRate", Field::Scalar(Value::double(f.callRate)));
        fields.insert("AaCalls", Field::Scalar(Value::Long(i64::from(f.aaCalls))));
        fields.insert("BbCalls", Field::Scalar(Value::Long(i64::from(f.bbCalls))));
        if let Some(p) = f.redIntensityPercentiles {
            fields.insert("P05Red", Field::Scalar(Value::Int(p.p05)));
            fields.insert("P50Red", Field::Scalar(Value::Int(p.p50)));
            fields.insert("P95Red", Field::Scalar(Value::Int(p.p95)));
        }
        if let Some(p) = f.greenIntensityPercentiles {
            fields.insert("P05Green", Field::Scalar(Value::Int(p.p05)));
            fields.insert("P50Green", Field::Scalar(Value::Int(p.p50)));
            fields.insert("P95Green", Field::Scalar(Value::Int(p.p95)));
        }
        for (k, v) in [
            ("SampleName", f.sampleName),
            ("SamplePlate", f.samplePlate),
            ("SampleWell", f.sampleWell),
            ("ClusterFile", f.clusterFile),
            ("SnpManifest", f.snpManifest),
            ("ImagingDate", f.imagingDate),
            ("AutoCallDate", f.autoCallDate),
            ("AutoCallVersion", f.autoCallVersion),
            ("ScannerName", f.scannerName),
            ("ScannerVersion", f.scannerVersion),
            ("ImagingUser", f.imagingUser),
            ("Gender", f.gender),
            ("SentrixBarcode", f.sentrixBarcode),
        ] {
            if let Some(s) = v {
                fields.insert(k, Field::Scalar(Value::str(&s)));
            }
        }
        for (k, v) in [
            ("PmtGreen", f.pmtGreen),
            ("PmtRed", f.pmtRed),
            ("NumberOfSnps", f.numberOfSnps),
            ("NumCalls", f.numCalls),
            ("NumNoCalls", f.numNoCalls),
            ("Ploidy", f.ploidy),
            ("PloidyType", f.ploidyType),
            ("NumIntensityOnly", f.numIntensityOnly),
            ("Dx", f.dx),
            ("AbCalls", f.abCalls),
        ] {
            fields.insert(k, Field::Scalar(Value::Int(v)));
        }
        for (k, v) in [
            ("LogRDev", f.logRDev),
            ("P10GC", f.p10GC),
            ("P50GC", f.p50GC),
        ] {
            fields.insert(k, Field::Scalar(Value::Float(v.to_bits())));
        }
        for (k, v) in [
            ("RawControlXIntensities", f.rawControlXIntensities),
            ("RawControlYIntensities", f.rawControlYIntensities),
            ("RawXIntensities", f.rawXIntensities),
            ("RawYIntensities", f.rawYIntensities),
        ] {
            if let Some(a) = v {
                fields.insert(k, Field::Integers(a));
            }
        }
        for (k, v) in [
            ("NormalizedXIntensities", Some(f.normalizedXIntensities)),
            ("NormalizedYIntensities", Some(f.normalizedYIntensities)),
            ("bAlleleFreqs", f.bAlleleFreqs),
            ("LogRRatios", f.logRRatios),
            ("RIlmn", Some(f.RIlmn)),
            ("ThetaIlmn", Some(f.thetaIlmn)),
            ("GenotypeScores", f.genotypeScores),
        ] {
            if let Some(a) = v {
                fields.insert(k, Field::Floats(a));
            }
        }

        if let Some(v) = f.genotypeBytes {
            fields.insert(
                "GenotypeBytes",
                Field::Integers(v.into_iter().map(|b| i32::from(b as u8)).collect()),
            );
        }
        if let Some(v) = f.baseCalls {
            fields.insert(
                "BaseCalls",
                Field::Bases(v.into_iter().map(|pair| pair.map(|b| b as u8)).collect()),
            );
        }
        Ok(Gtc {
            fields,
            snps: f.numberOfSnps,
            calls: f.numCalls,
        })
    }
}
