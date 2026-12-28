//! Port of `picard/illumina/ClusterDataToSamConverter.java` (owner: T33C).

use ruhtsjdk::htsjdk::samtools::filter::{SamRecordFilter, SolexaNoiseFilter};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue, SAMUtils};

use super::illumina_basecalls_to_sam::SAMRecordsForCluster;
use super::parser::{
    cluster_data::{ClusterData, SharedRead},
    read_data::ReadData,
    read_structure::{ReadStructure, SharedInts},
};
use crate::picard::{
    fastq::{
        illumina_read_name_encoder::IlluminaReadNameEncoder, read_name_encoder::ReadNameEncoder,
    },
    util::{
        adapter_marker::{AdapterMarker, MarkerRead},
        clipping_utility::Adapters,
        illumina_util::IlluminaUtil,
    },
};
use ruhtsjdk::htsjdk::samtools::ReservedTagConstants;
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    cell::RefCell,
    collections::HashMap,
    rc::Rc,
    sync::{Arc, Mutex},
};

pub type LaneToReadGroup = Rc<RefCell<HashMap<i32, String>>>;
pub type MolecularTags = Rc<RefCell<Vec<Option<String>>>>;

/// Closed Java enum. Each constant retains its constructor's description.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PopulateBarcode {
    description: &'static str,
}
#[allow(non_snake_case)]
impl PopulateBarcode {
    pub const ORPHANS_ONLY: Self = Self::new(
        "Put barcodes only into the records that were not assigned to any declared barcode.",
    );
    pub const INEXACT_MATCH: Self = Self::new(
        "Put barcodes into records for which an exact match with a declared barcode was not found.",
    );
    pub const ALWAYS: Self = Self::new("Put barcodes into all the records.");

    const fn new(description: &'static str) -> Self {
        Self { description }
    }

    pub const fn getHelpDoc(self) -> &'static str {
        self.description
    }
}

fn failure(class: &'static str, message: impl Into<JStr>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}

fn null(message: &'static str) -> JavaException {
    failure("java.lang.NullPointerException", message)
}

fn illegal(message: &'static str) -> JavaException {
    failure("java.lang.IllegalArgumentException", message)
}

fn index_read(cluster: &ClusterData, index: i32) -> JResult<SharedRead> {
    cluster.get_read(index)?.ok_or_else(|| null(
        r#"Cannot invoke "picard.illumina.parser.ReadData.getBases()" because the return value of "picard.illumina.parser.ClusterData.getRead(int)" is null"#,
    ))
}

fn fastq(read: &ReadData) -> JResult<String> {
    let bytes = read.get_qualities();
    let scores = bytes.as_ref().map(|b| b.borrow());
    SAMUtils::phredToFastq(scores)
        .map(|value| value.unwrap_or_else(|| "null".into()))
        .map_err(|e| failure(e.className(), e.getMessage()))
}

fn set_tag(record: &mut SAMRecord, tag: &str, value: SAMTagValue) -> JResult<()> {
    record.setAttribute(tag, value).map_err(|e| JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(JStr::from),
    })
}

pub struct ClusterDataToSamConverter {
    lane_to_read_group: Option<LaneToReadGroup>,
    filters: SolexaNoiseFilter,
    is_paired_end: bool,
    has_sample_barcode: bool,
    has_molecular_barcode: bool,
    template_indices: SharedInts,
    sample_barcode_indices: SharedInts,
    molecular_barcode_indices: SharedInts,
    adapter_marker: Option<AdapterMarker>,
    output_records_per_cluster: i32,
    read_name_encoder: IlluminaReadNameEncoder,
    molecular_index_tag: String,
    molecular_index_quality_tag: String,
    tag_per_molecular_index: MolecularTags,
    barcode_population_strategy: Option<PopulateBarcode>,
    include_qualities_with_barcode: bool,
}

#[allow(non_snake_case)]
impl ClusterDataToSamConverter {
    pub fn new(
        run_barcode: Option<&str>,
        lane_to_read_group: Option<LaneToReadGroup>,
        read_structure: Option<&ReadStructure>,
        adapters: Adapters<'_>,
        strategy: Option<PopulateBarcode>,
        include_qualities: bool,
    ) -> JResult<Self> {
        let read_name_encoder = IlluminaReadNameEncoder::new(run_barcode);
        let structure = read_structure.ok_or_else(|| {
            null(r#"Cannot read field "templates" because "readStructure" is null"#)
        })?;
        let is_paired_end = structure.templates.length() == 2;
        let has_sample_barcode = structure.has_sample_barcode();
        let has_molecular_barcode = !structure.molecular_barcode.is_empty();
        let adapters = adapters.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.isEmpty()" because "adapters" is null"#)
        })?;
        let adapter_marker = if adapters.is_empty() {
            None
        } else {
            Some(AdapterMarker::new(Some(adapters))?)
        };
        Ok(Self {
            lane_to_read_group,
            filters: SolexaNoiseFilter::new(),
            is_paired_end,
            has_sample_barcode,
            has_molecular_barcode,
            template_indices: structure.templates.get_indices(),
            sample_barcode_indices: structure.sample_barcodes.get_indices(),
            molecular_barcode_indices: structure.molecular_barcode.get_indices(),
            adapter_marker,
            output_records_per_cluster: structure.templates.length(),
            read_name_encoder,
            molecular_index_tag: "RX".into(),
            molecular_index_quality_tag: "QX".into(),
            tag_per_molecular_index: Rc::default(),
            barcode_population_strategy: strategy,
            include_qualities_with_barcode: include_qualities,
        })
    }

    pub fn withMolecularIndexTag(&mut self, tag: Option<&str>) -> JResult<&mut Self> {
        self.molecular_index_tag = tag
            .ok_or_else(|| illegal("Molecular index tag was null"))?
            .to_owned();
        Ok(self)
    }

    pub fn withMolecularIndexQualityTag(&mut self, tag: Option<&str>) -> JResult<&mut Self> {
        self.molecular_index_quality_tag = tag
            .ok_or_else(|| illegal("Molecular index quality tag was null"))?
            .to_owned();
        Ok(self)
    }

    pub fn withTagPerMolecularIndex(&mut self, tags: Option<MolecularTags>) -> JResult<&mut Self> {
        self.tag_per_molecular_index =
            tags.ok_or_else(|| illegal("Null given for tagPerMolecularIndex"))?;
        Ok(self)
    }

    #[allow(clippy::too_many_arguments)]
    fn createSamRecord(
        &self,
        read_data: Option<&ReadData>,
        read_name: &str,
        is_pf: bool,
        first_of_pair: bool,
        unmatched_barcode: Option<&str>,
        barcode_quality: Option<&str>,
        molecular_indexes: &[String],
        molecular_index_qualities: &[String],
        lane: i32,
    ) -> JResult<MarkerRead> {
        let mut sam = SAMRecord::new(None);
        sam.setReadName(read_name);
        let data = read_data.ok_or_else(|| null(r#"Cannot invoke "picard.illumina.parser.ReadData.getBases()" because "readData" is null"#))?;
        // Share the original Java arrays, including the case where both
        // fields alias one buffer. Replacing a field detaches only that field.
        sam.setReadBasesBuffer(data.get_bases().map(|v| v.buffer()));
        sam.setBaseQualitiesBuffer(data.get_qualities().map(|v| v.buffer()));
        sam.setReadPairedFlag(self.is_paired_end);
        sam.setReadUnmappedFlag(true);
        sam.setReadFailsVendorQualityCheckFlag(!is_pf);
        if self.is_paired_end {
            sam.setMateUnmappedFlag(true);
            sam.setFirstOfPairFlag(first_of_pair);
            sam.setSecondOfPairFlag(!first_of_pair);
        }
        if self
            .filters
            .clone()
            .filterOut(&sam)
            .map_err(|e| failure(e.className(), e.getMessage()))?
        {
            set_tag(&mut sam, ReservedTagConstants::XN, SAMTagValue::Integer(1))?;
        }
        let groups = self.lane_to_read_group.as_ref().ok_or_else(|| null(
            r#"Cannot invoke "java.util.Map.get(Object)" because "this.laneToReadGroup" is null"#,
        ))?;
        if let Some(group) = groups.borrow().get(&lane) {
            set_tag(&mut sam, "RG", SAMTagValue::String(group.clone()))?;
        }
        if let Some(bc) = unmatched_barcode {
            set_tag(&mut sam, "BC", SAMTagValue::String(bc.to_owned()))?;
            if let Some(qt) = barcode_quality {
                set_tag(&mut sam, "QT", SAMTagValue::String(qt.to_owned()))?;
            }
        }
        if !molecular_indexes.is_empty() {
            if !self.molecular_index_tag.is_empty() {
                set_tag(
                    &mut sam,
                    &self.molecular_index_tag,
                    SAMTagValue::String(molecular_indexes.join("-")),
                )?;
            }
            if !self.molecular_index_quality_tag.is_empty() {
                // The original uses "-" for QX and "~" only for QT.
                set_tag(
                    &mut sam,
                    &self.molecular_index_quality_tag,
                    SAMTagValue::String(molecular_index_qualities.join("-")),
                )?;
            }
            let tags = self.tag_per_molecular_index.borrow();
            if !tags.is_empty() {
                if tags.len() != molecular_indexes.len() {
                    return Err(failure(
                        "picard.PicardException",
                        format!(
                            "Found {} molecular indexes but only {} SAM tags given.",
                            molecular_indexes.len(),
                            tags.len()
                        ),
                    ));
                }
                for (tag, value) in tags.iter().zip(molecular_indexes) {
                    let key = tag.as_deref().ok_or_else(|| {
                        null(r#"Cannot invoke "String.length()" because "tag" is null"#)
                    })?;
                    set_tag(&mut sam, key, SAMTagValue::String(value.clone()))?;
                }
            }
        }
        Ok(Arc::new(Mutex::new(RefCell::new(sam))))
    }

    pub fn convertClusterToOutputRecord(
        &self,
        cluster: Option<&ClusterData>,
    ) -> JResult<SAMRecordsForCluster> {
        let mut ret = SAMRecordsForCluster::new(self.output_records_per_cluster)?;
        let read_name = self.read_name_encoder.generate_read_name(cluster, None)?;
        let cluster = cluster.expect("generate_read_name checked the cluster");
        let emit = self.has_sample_barcode
            && match self.barcode_population_strategy {
                Some(PopulateBarcode::ALWAYS) => true,
                Some(PopulateBarcode::ORPHANS_ONLY) => cluster.get_matched_barcode().is_none(),
                Some(PopulateBarcode::INEXACT_MATCH) => {
                    let actual = IlluminaUtil::byteArrayToString(
                        Some(&self.getBarcodeSeqs(cluster)?),
                        Some(&JStr::from("")),
                    )?;
                    Some(actual.to_string_lossy().as_str()) != cluster.get_matched_barcode()
                }
                _ => false,
            };
        let unmatched = emit
            .then(|| self.getUnmatchedBarcode(cluster))
            .transpose()?;
        let quality = (unmatched.is_some() && self.include_qualities_with_barcode)
            .then(|| self.getBarcodeQuality(cluster))
            .transpose()?;

        let (mut indexes, mut qualities) = (Vec::new(), Vec::new());
        if self.has_molecular_barcode {
            for &index in self.molecular_barcode_indices.borrow().iter() {
                let read = index_read(cluster, index)?;
                let read = read.borrow();
                let bases = read.get_bases().ok_or_else(|| {
                    null(r#"Cannot read the array length because "bytes" is null"#)
                })?;
                indexes.push(Self::convertMissingToNoCall(&String::from_utf8_lossy(
                    bases.borrow(),
                )));
                qualities.push(fastq(&read)?);
            }
        }

        // Java always tries index 0. Exactly two templates cause a second record.
        let mut write_template = |n: usize| -> JResult<()> {
            let indices = self.template_indices.borrow();
            let index = indices.get(n).ok_or_else(|| {
                failure(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {n} out of bounds for length {}", indices.len()),
                )
            })?;
            let read = cluster.get_read(*index)?;
            let pf = cluster.is_pf().ok_or_else(|| null(
                r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#,
            ))?;
            let data = read.as_ref().map(|r| r.borrow());
            ret.records[n] = Some(self.createSamRecord(
                data.as_deref(),
                &read_name,
                pf,
                n == 0,
                unmatched.as_deref(),
                quality.as_deref(),
                &indexes,
                &qualities,
                cluster.get_lane(),
            )?);
            Ok(())
        };
        write_template(0)?;
        if self.is_paired_end {
            write_template(1)?;
        }
        if let Some(marker) = &self.adapter_marker {
            if self.is_paired_end {
                marker.adapterTrimIlluminaPairedReads(
                    ret.records[0].as_ref(),
                    ret.records[1].as_ref(),
                )?;
            } else {
                marker.adapterTrimIlluminaSingleRead(ret.records[0].as_ref())?;
            }
        }
        Ok(ret)
    }

    fn getBarcodeQuality(&self, cluster: &ClusterData) -> JResult<String> {
        let mut parts = Vec::new();
        for &index in self.sample_barcode_indices.borrow().iter() {
            parts.push(fastq(&index_read(cluster, index)?.borrow())?);
        }
        Ok(parts.join("~"))
    }

    fn getUnmatchedBarcode(&self, cluster: &ClusterData) -> JResult<String> {
        let joined = IlluminaUtil::barcodeSeqsToStringBytes(Some(&self.getBarcodeSeqs(cluster)?))?;
        Ok(Self::convertMissingToNoCall(&joined.to_string_lossy()))
    }

    fn getBarcodeSeqs(&self, cluster: &ClusterData) -> JResult<Vec<Option<Vec<u8>>>> {
        self.sample_barcode_indices
            .borrow()
            .iter()
            .map(|&index| {
                Ok(index_read(cluster, index)?
                    .borrow()
                    .get_bases()
                    .map(|b| b.borrow().to_vec()))
            })
            .collect()
    }

    fn convertMissingToNoCall(barcode: &str) -> String {
        barcode.replace('.', "N")
    }
}
