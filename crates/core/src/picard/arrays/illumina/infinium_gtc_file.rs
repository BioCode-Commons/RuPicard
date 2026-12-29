//! Port of picard.arrays.illumina.InfiniumGTCFile.
#![allow(non_snake_case)]

use super::{
    illumina_bpm_file::IlluminaBPMFile, infinium_data_file::InfiniumDataFile,
    infinium_file_toc::InfiniumFileTOC, infinium_gtc_record::InfiniumGTCRecord,
    infinium_transformation::InfiniumTransformation,
};
use crate::helpers::exceptions::{self, caused, picard_error};
use crate::helpers::{jvm_heap, strings::decode_utf8};
use crate::picard::cmdline::command_line_program::NativeResult;
use std::{
    cell::Cell,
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
    exceptions::error(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
    .into()
}

fn element<T: Copy>(values: Option<&[T]>, index: i32, kind: &str, name: &str) -> NativeResult<T> {
    let values = values.ok_or_else(|| {
        exceptions::error(
            "java.lang.NullPointerException",
            format!("Cannot load from {kind} array because \"this.{name}\" is null"),
        )
    })?;
    values
        .get(index as usize)
        .copied()
        .ok_or_else(|| bounds(index, values.len()))
}

fn length(count: i32) -> NativeResult<usize> {
    if count < 0 {
        return Err(
            exceptions::error("java.lang.NegativeArraySizeException", count.to_string()).into(),
        );
    }
    if count >= i32::MAX - 1 {
        return Err(exceptions::error(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        )
        .into());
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
        let mut file = exceptions::file_input_stream(gtc_file)?;
        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes)
            .map_err(|e| exceptions::error("java.io.IOException", e.to_string()))?;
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
            if exceptions::is_instance(&*error, "java.io.IOException") {
                let path = absolute(bpm_file).unwrap_or_else(|_| bpm_file.to_owned());
                caused(
                    picard_error(format!("Error reading bpm file '{}'", path.display())),
                    error,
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

    // Equivalence: EQP-ARRAY-ANGLES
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
            let identifier = decode_utf8(&bytes).into_owned();
            self.data.setIdentifier(Some(identifier.clone()));
            if identifier != Self::GTC_IDENTIFIER {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("Invalid identifier '{identifier}' for GTC file"),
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

    // Equivalence: EQP-ARRAY-ANGLES
    fn normalizeIntensities(&mut self) -> NativeResult<()> {
        let f = &self.fields;
        let n = jvm_heap::array_length(f.numberOfSnps, size_of::<f32>())?;
        let xs = f.rawXIntensities.as_deref().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot read the array length because \"this.rawXIntensities\" is null",
            )
        })?;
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
                .map_err(|_| exceptions::error("java.lang.OutOfMemoryError", "Java heap space"))?;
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
                    Err(e) if exceptions::class_of(&*e) == Some("java.io.EOFException") => {
                        '\u{ffff}'
                    }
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
    pub fn getRawControlXIntensities(&self) -> Option<&[i32]> {
        self.fields.rawControlXIntensities.as_deref()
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
    pub fn getBaseCalls(&self) -> Option<&[[i8; 2]]> {
        self.fields.baseCalls.as_deref()
    }
    pub fn getAbCalls(&self) -> i32 {
        self.fields.abCalls
    }
    pub fn getRawXIntensities(&self) -> Option<&[i32]> {
        self.fields.rawXIntensities.as_deref()
    }
    pub fn getRawYIntensities(&self) -> Option<&[i32]> {
        self.fields.rawYIntensities.as_deref()
    }
    pub fn getNormalizedXIntensities(&self) -> Option<&[f32]> {
        Some(&self.fields.normalizedXIntensities)
    }
    pub fn getNormalizedYIntensities(&self) -> Option<&[f32]> {
        Some(&self.fields.normalizedYIntensities)
    }
    pub fn getbAlleleFreqs(&self) -> Option<&[f32]> {
        self.fields.bAlleleFreqs.as_deref()
    }
    pub fn getLogRRatios(&self) -> Option<&[f32]> {
        self.fields.logRRatios.as_deref()
    }
    pub fn getRIlmn(&self) -> Option<&[f32]> {
        Some(&self.fields.RIlmn)
    }
    pub fn getThetaIlmn(&self) -> Option<&[f32]> {
        Some(&self.fields.thetaIlmn)
    }
    pub fn getGenotypeBytes(&self) -> Option<&[i8]> {
        self.fields.genotypeBytes.as_deref()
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
        self.fields
            .redIntensityPercentiles
            .as_ref()
            .map(|p| p.p05)
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    r#"Cannot read field "p05" because "this.redIntensityPercentiles" is null"#,
                )
                .into()
            })
    }
    pub fn getP50Red(&self) -> NativeResult<i32> {
        self.fields
            .redIntensityPercentiles
            .as_ref()
            .map(|p| p.p50)
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    r#"Cannot read field "p50" because "this.redIntensityPercentiles" is null"#,
                )
                .into()
            })
    }
    pub fn getP95Red(&self) -> NativeResult<i32> {
        self.fields
            .redIntensityPercentiles
            .as_ref()
            .map(|p| p.p95)
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    r#"Cannot read field "p95" because "this.redIntensityPercentiles" is null"#,
                )
                .into()
            })
    }
    pub fn getP05Green(&self) -> NativeResult<i32> {
        self.fields
            .greenIntensityPercentiles
            .as_ref()
            .map(|p| p.p05)
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    r#"Cannot read field "p05" because "this.greenIntensityPercentiles" is null"#,
                )
                .into()
            })
    }
    pub fn getP50Green(&self) -> NativeResult<i32> {
        self.fields
            .greenIntensityPercentiles
            .as_ref()
            .map(|p| p.p50)
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    r#"Cannot read field "p50" because "this.greenIntensityPercentiles" is null"#,
                )
                .into()
            })
    }
    pub fn getP95Green(&self) -> NativeResult<i32> {
        self.fields
            .greenIntensityPercentiles
            .as_ref()
            .map(|p| p.p95)
            .ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    r#"Cannot read field "p95" because "this.greenIntensityPercentiles" is null"#,
                )
                .into()
            })
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::gtc_to_vcf::GtcToVcf;
    use super::*;

    /// SplitMix64
    struct Random(u64);
    impl Random {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }
        fn between(&mut self, low: f32, high: f32) -> f32 {
            low + (high - low) * ((self.next() >> 40) as f32 / 16_777_216.0)
        }
    }

    /// The four values of a SNP or of a cluster as they are printed
    fn printed(values: [f32; 4]) -> String {
        values.map(GtcToVcf::formatFloatForVcf).join(" ")
    }
    /// Their bits, which show more than three digits
    fn bits(values: [f32; 4]) -> String {
        let bits = |v: f32| if v.is_nan() { f32::NAN } else { v }.to_bits();
        values.map(|v| format!("{:x}", bits(v))).join(" ")
    }
    /// FNV-1a of the lines
    fn hash(lines: impl Iterator<Item = String>) -> u64 {
        lines.fold(0xcbf2_9ce4_8422_2325, |hash, line| {
            let bytes = line.bytes().chain(*b"\n");
            bytes.fold(hash, |hash, b| {
                (hash ^ u64::from(b)).wrapping_mul(0x0100_0000_01b3)
            })
        })
    }

    /// X, Y, R and theta of SNPs, of which `per` have the same transformation
    fn normalized(
        transformations: Vec<InfiniumTransformation>,
        x: Vec<i32>,
        y: Vec<i32>,
        per: usize,
    ) -> Vec<[f32; 4]> {
        let count = x.len();
        let mut file = InfiniumGTCFile {
            data: InfiniumDataFile::new(io::empty(), false).unwrap(),
            position: Rc::default(),
            fields: GtcFields {
                numberOfSnps: count as i32,
                allNormalizationIds: (0..count).map(|i| (i / per) as i32).collect(),
                uniqueNormalizationIds: (0..transformations.len() as i32).collect(),
                normalizationTransformations: Some(transformations),
                rawXIntensities: Some(x),
                rawYIntensities: Some(y),
                ..GtcFields::default()
            },
        };
        file.normalizeAndCalculateStatistics().unwrap();
        let f = &file.fields;
        let columns = [
            &f.normalizedXIntensities,
            &f.normalizedYIntensities,
            &f.RIlmn,
            &f.thetaIlmn,
        ];
        (0..count).map(|i| columns.map(|c| c[i])).collect()
    }

    /// The hashes for SNPs and for clusters
    fn hashes(seed: u64) -> [u64; 2] {
        const PER: usize = 50;
        let mut random = Random(seed);
        let (mut transformations, mut xs, mut ys) = (Vec::new(), Vec::new(), Vec::new());
        for _ in 0..400 {
            let mut t = InfiniumTransformation::default();
            t.setOffsetX(random.between(0.0, 1000.0));
            t.setOffsetY(random.between(0.0, 1000.0));
            t.setScaleX(random.between(500.0, 10_000.0));
            t.setScaleY(random.between(500.0, 10_000.0));
            t.setShear(random.between(-0.1, 0.1));
            t.setTheta(random.between(-0.1, 0.4));
            for i in 0..PER {
                let (x, mut y) = ((random.next() >> 48) as i32, (random.next() >> 48) as i32);
                if i % 2 == 0 {
                    // On the axis of a homozygous call the terms of y nearly cancel.
                    let theta = f64::from(t.getTheta());
                    let tangent = theta + theta * theta * theta / 3.0;
                    let along = (f64::from(x) - f64::from(t.getOffsetX())) * tangent;
                    y = (along + f64::from(t.getOffsetY())).max(0.0) as i32;
                }
                xs.push(x);
                ys.push(y);
            }
            transformations.push(t);
        }
        let snps = normalized(transformations, xs, ys, PER).into_iter();
        let tool = GtcToVcf::default();
        let clusters = (0..20_000).map(|i| {
            let r = random.between(0.0, 3.0);
            let deviation = random.between(0.0, 0.5);
            let theta = random.between(0.0, 1.0);
            let theta = match i % 32 {
                0 => 0.0,
                16 => 1.0,
                _ => theta,
            };
            let v = tool.polarToEuclidean(r, deviation, theta, random.between(0.0, 0.2));
            bits([v.meanX, v.meanY, v.devX, v.devY])
        });
        [hash(snps.map(bits)), hash(clusters)]
    }

    /// The hashes are those of the values that the same methods of Picard 3.5.0 give for the
    /// same numbers on JDK 17.
    #[test]
    fn angles_give_the_values_of_java() {
        assert_eq!(hashes(1), [0x31b0_40cb_fd8c_e1a4, 0x7822_2f0d_cd3a_e638]);
    }

    /// The known difference of EQP-ARRAY-ANGLES. The sine is rounded correctly here, but not in
    /// Java. With such a small scale this shows. If this test fails, the limit of the entry has
    /// gone or changed.
    #[test]
    fn a_tiny_scale_shows_the_last_bit_of_a_sine() {
        let mut t = InfiniumTransformation::default();
        t.setScaleX(1000.0);
        t.setScaleY(1e-9);
        t.setTheta(f32::from_bits(1_043_373_331));
        let values = normalized(vec![t], vec![64_183], vec![11_181], 1);
        // Java has 65.15 170161.203 170226.359 1.
        assert_eq!(printed(values[0]), "65.15 170161.219 170226.375 1");
    }
}
