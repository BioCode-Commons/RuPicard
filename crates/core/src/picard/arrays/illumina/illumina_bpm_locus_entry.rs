//! Port of picard.arrays.illumina.IlluminaBPMLocusEntry.
#![allow(non_snake_case)]

use super::illumina_manifest_record::IlluminaStrand;
use ruhtsjdk::htsjdk::tribble::annotation::Strand;

/// The four sequence fields left null by the no-argument constructor are
/// populated even for an empty string when decoding a BPM record.
#[derive(Clone, Debug)]
pub struct IlluminaBPMLocusEntry {
    pub(super) version: i32,
    pub(super) ilmnId: String,
    pub(super) name: String,
    pub(super) index: i32,
    pub(super) ilmnStrand: IlluminaStrand,
    pub(super) snp: String,
    pub(super) chrom: String,
    pub(super) ploidy: String,
    pub(super) species: String,
    pub(super) mapInfo: i32,
    pub(super) customerStrand: String,
    pub(super) addressA: i32,
    pub(super) alleleAProbeSeq: Option<String>,
    pub(super) addressB: i32,
    pub(super) alleleBProbeSeq: Option<String>,
    pub(super) genomeBuild: String,
    pub(super) source: String,
    pub(super) sourceVersion: String,
    pub(super) sourceStrand: IlluminaStrand,
    pub(super) sourceSeq: Option<String>,
    pub(super) topGenomicSeq: Option<String>,
    pub(super) expClusters: i32,
    pub(super) intensityOnly: bool,
    pub(super) assayType: i32,
    pub(super) fracA: f32,
    pub(super) fracC: f32,
    pub(super) fracT: f32,
    pub(super) fracG: f32,
    pub(super) refStrand: Strand,
    pub(super) normalizationId: i32,
}

impl Default for IlluminaBPMLocusEntry {
    fn default() -> Self {
        Self::new()
    }
}

impl IlluminaBPMLocusEntry {
    pub fn new() -> Self {
        Self {
            version: -1,
            ilmnId: String::new(),
            name: String::new(),
            index: -1,
            ilmnStrand: IlluminaStrand::NONE,
            snp: String::new(),
            chrom: String::new(),
            ploidy: String::new(),
            species: String::new(),
            mapInfo: -1,
            customerStrand: String::new(),
            addressA: -1,
            alleleAProbeSeq: None,
            addressB: -1,
            alleleBProbeSeq: None,
            genomeBuild: String::new(),
            source: String::new(),
            sourceVersion: String::new(),
            sourceStrand: IlluminaStrand::NONE,
            sourceSeq: None,
            topGenomicSeq: None,
            expClusters: -1,
            intensityOnly: false,
            assayType: -1,
            fracA: 0.0,
            fracC: 0.0,
            fracT: 0.0,
            fracG: 0.0,
            refStrand: Strand::NONE,
            normalizationId: -1,
        }
    }

    pub fn getVersion(&self) -> i32 {
        self.version
    }

    pub fn getIlmnId(&self) -> &str {
        &self.ilmnId
    }

    pub fn getName(&self) -> &str {
        &self.name
    }

    pub fn getIndex(&self) -> i32 {
        self.index
    }

    pub fn getIlmnStrand(&self) -> IlluminaStrand {
        self.ilmnStrand
    }

    pub fn getSnp(&self) -> &str {
        &self.snp
    }

    pub fn getChrom(&self) -> &str {
        &self.chrom
    }

    pub fn getPloidy(&self) -> &str {
        &self.ploidy
    }

    pub fn getSpecies(&self) -> &str {
        &self.species
    }

    pub fn getMapInfo(&self) -> i32 {
        self.mapInfo
    }

    pub fn getCustomerStrand(&self) -> &str {
        &self.customerStrand
    }

    pub fn getAddressA(&self) -> i32 {
        self.addressA
    }

    pub fn getAlleleAProbeSeq(&self) -> Option<&str> {
        self.alleleAProbeSeq.as_deref()
    }

    pub fn getAddressB(&self) -> i32 {
        self.addressB
    }

    pub fn getAlleleBProbeSeq(&self) -> Option<&str> {
        self.alleleBProbeSeq.as_deref()
    }

    pub fn getGenomeBuild(&self) -> &str {
        &self.genomeBuild
    }

    pub fn getSource(&self) -> &str {
        &self.source
    }

    pub fn getSourceVersion(&self) -> &str {
        &self.sourceVersion
    }

    pub fn getSourceStrand(&self) -> IlluminaStrand {
        self.sourceStrand
    }

    pub fn getSourceSeq(&self) -> Option<&str> {
        self.sourceSeq.as_deref()
    }

    pub fn getTopGenomicSeq(&self) -> Option<&str> {
        self.topGenomicSeq.as_deref()
    }

    pub fn getExpClusters(&self) -> i32 {
        self.expClusters
    }

    pub fn isIntensityOnly(&self) -> bool {
        self.intensityOnly
    }

    pub fn getAssayType(&self) -> i32 {
        self.assayType
    }

    pub fn getFracA(&self) -> f32 {
        self.fracA
    }

    pub fn getFracC(&self) -> f32 {
        self.fracC
    }

    pub fn getFracT(&self) -> f32 {
        self.fracT
    }

    pub fn getFracG(&self) -> f32 {
        self.fracG
    }

    pub fn getRefStrand(&self) -> Strand {
        self.refStrand
    }

    pub fn getNormalizationId(&self) -> i32 {
        self.normalizationId
    }
}
