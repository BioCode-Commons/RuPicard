//! Port of `picard/illumina/ClusterDataToSamConverter.java` (owner: T33C).

use crate::helpers::exceptions::{error, illegal_argument, null};
use ruhtsjdk::htsjdk::samtools::filter::{SamRecordFilter, SolexaNoiseFilter};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue, SAMUtils};

use super::basecalls_converter::{ClusterDataConverter, Outcome, Turn};
use super::illumina_basecalls_to_sam::{SAMRecordsForCluster, marker};
use super::parser::{
    cluster_data::ClusterData,
    read_data::ReadData,
    read_structure::{ReadStructure, SharedInts},
};
use crate::picard::{
    fastq::{
        illumina_read_name_encoder::IlluminaReadNameEncoder, read_name_encoder::ReadNameEncoder,
    },
    util::{
        adapter_marker::AdapterMarker, clipping_utility::Adapters, illumina_util::IlluminaUtil,
    },
};
use ruhtsjdk::htsjdk::samtools::ReservedTagConstants;
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{collections::HashMap, sync::OnceLock};

pub type LaneToReadGroup = HashMap<i32, String>;

/// Closed Java enum. Each constant retains its constructor's description.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PopulateBarcode {
    name: &'static str,
    description: &'static str,
}
#[allow(non_snake_case)]
impl PopulateBarcode {
    pub const ORPHANS_ONLY: Self = Self::new(
        "ORPHANS_ONLY",
        "Put barcodes only into the records that were not assigned to any declared barcode.",
    );
    pub const INEXACT_MATCH: Self = Self::new(
        "INEXACT_MATCH",
        "Put barcodes into records for which an exact match with a declared barcode was not found.",
    );
    pub const ALWAYS: Self = Self::new("ALWAYS", "Put barcodes into all the records.");
    pub const VALUES: [Self; 3] = [Self::ORPHANS_ONLY, Self::INEXACT_MATCH, Self::ALWAYS];

    const fn new(name: &'static str, description: &'static str) -> Self {
        Self { name, description }
    }

    pub const fn name(self) -> &'static str {
        self.name
    }

    pub const fn getHelpDoc(self) -> &'static str {
        self.description
    }
}

fn fastq(read: &ReadData) -> JResult<String> {
    SAMUtils::phredToFastq(read.get_qualities())
        .map(|value| value.unwrap_or_else(|| "null".into()))
        .map_err(|e| error(e.className(), e.getMessage()))
}

fn set_tag(record: &mut SAMRecord, tag: &str, value: SAMTagValue) -> JResult<()> {
    record.setAttribute(tag, value).map_err(|e| JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(JStr::from),
    })
}

pub struct ClusterDataToSamConverter {
    lane_to_read_group: LaneToReadGroup,
    filters: SolexaNoiseFilter,
    is_paired_end: bool,
    has_sample_barcode: bool,
    has_molecular_barcode: bool,
    template_indices: SharedInts,
    sample_barcode_indices: SharedInts,
    molecular_barcode_indices: SharedInts,
    adapter_marker: Option<AdapterMarker>,
    /// The task in which the marker has chosen its adapters.
    settled: OnceLock<usize>,
    output_records_per_cluster: i32,
    read_name_encoder: IlluminaReadNameEncoder,
    molecular_index_tag: String,
    molecular_index_quality_tag: String,
    tag_per_molecular_index: Vec<String>,
    barcode_population_strategy: Option<PopulateBarcode>,
    include_qualities_with_barcode: bool,
}

#[allow(non_snake_case)]
impl ClusterDataToSamConverter {
    // Equivalence: EQP-ADAPTER-ORDER
    pub fn new(
        run_barcode: Option<&str>,
        lane_to_read_group: LaneToReadGroup,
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
            settled: OnceLock::new(),
            output_records_per_cluster: structure.templates.length(),
            read_name_encoder,
            molecular_index_tag: "RX".into(),
            molecular_index_quality_tag: "QX".into(),
            tag_per_molecular_index: Vec::new(),
            barcode_population_strategy: strategy,
            include_qualities_with_barcode: include_qualities,
        })
    }

    pub fn withMolecularIndexTag(&mut self, tag: Option<&str>) -> JResult<&mut Self> {
        self.molecular_index_tag = tag
            .ok_or_else(|| illegal_argument("Molecular index tag was null"))?
            .to_owned();
        Ok(self)
    }

    pub fn withMolecularIndexQualityTag(&mut self, tag: Option<&str>) -> JResult<&mut Self> {
        self.molecular_index_quality_tag = tag
            .ok_or_else(|| illegal_argument("Molecular index quality tag was null"))?
            .to_owned();
        Ok(self)
    }

    pub fn withTagPerMolecularIndex(&mut self, tags: Vec<String>) -> &mut Self {
        self.tag_per_molecular_index = tags;
        self
    }

    #[allow(clippy::too_many_arguments)]
    fn createSamRecord(
        &self,
        read_data: &mut ReadData,
        read_name: &str,
        is_pf: bool,
        first_of_pair: bool,
        unmatched_barcode: Option<&str>,
        barcode_quality: Option<&str>,
        molecular_indexes: &[String],
        molecular_index_qualities: &[String],
        lane: i32,
    ) -> JResult<SAMRecord> {
        let mut sam = SAMRecord::new(None);
        sam.setReadName(read_name);
        // A distinct empty array is not the SAM sentinel.
        sam.setReadBasesArray(read_data.take_bases());
        sam.setBaseQualitiesArray(read_data.take_qualities());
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
            .map_err(|e| error(e.className(), e.getMessage()))?
        {
            set_tag(&mut sam, ReservedTagConstants::XN, SAMTagValue::Integer(1))?;
        }
        if let Some(group) = self.lane_to_read_group.get(&lane) {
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
            let tags = &self.tag_per_molecular_index;
            if !tags.is_empty() {
                if tags.len() != molecular_indexes.len() {
                    return Err(error(
                        "picard.PicardException",
                        format!(
                            "Found {} molecular indexes but only {} SAM tags given.",
                            molecular_indexes.len(),
                            tags.len()
                        ),
                    ));
                }
                for (tag, value) in tags.iter().zip(molecular_indexes) {
                    set_tag(&mut sam, tag, SAMTagValue::String(value.clone()))?;
                }
            }
        }
        Ok(sam)
    }

    // Equivalence: EQP-ADAPTER-ORDER
    /// Mark the adapters like Picard with one thread. The marker first counts
    /// the adapters that it finds, and then keeps only the most frequent ones.
    /// So until then, a cluster with an adapter must wait for all earlier ones.
    /// Picard also does not count it if an earlier record could not be written.
    fn mark_adapters(
        &self,
        marker: &AdapterMarker,
        records: &SAMRecordsForCluster,
        turn: &Turn,
        settle: &mut dyn FnMut() -> Outcome,
    ) -> Outcome {
        let reads = &records.records[..if self.is_paired_end { 2 } else { 1 }];
        let settled = self.settled.get().is_some();
        if !settled && !turn.is_next() {
            if !marker.matches(reads)? {
                return Ok(());
            }
            turn.wait(|| marker.isThresholdReached());
        }
        let found = marker.mark(reads)?;
        if settled || found.is_none() || marker.isThresholdReached() {
            return Ok(());
        }
        settle()?;
        marker.tallyAndFixAdapters(found.as_ref(), Some(reads))?;
        if marker.isThresholdReached() {
            let _ = self.settled.set(turn.task);
            turn.announce();
        }
        Ok(())
    }

    fn getBarcodeQuality(&self, cluster: &ClusterData) -> JResult<String> {
        let mut parts = Vec::new();
        for &index in &*self.sample_barcode_indices {
            parts.push(fastq(cluster.get_read(index)?)?);
        }
        Ok(parts.join("~"))
    }

    fn getUnmatchedBarcode(&self, cluster: &ClusterData) -> JResult<String> {
        let joined = IlluminaUtil::barcodeSeqsToStringBytes(Some(&self.getBarcodeSeqs(cluster)?))?;
        Ok(Self::convertMissingToNoCall(&joined.to_string_lossy()))
    }

    fn getBarcodeSeqs(&self, cluster: &ClusterData) -> JResult<Vec<Option<Vec<u8>>>> {
        self.sample_barcode_indices
            .iter()
            .map(|&index| Ok(cluster.get_read(index)?.get_bases().map(<[u8]>::to_vec)))
            .collect()
    }

    fn convertMissingToNoCall(barcode: &str) -> String {
        barcode.replace('.', "N")
    }
}

#[allow(non_snake_case)]
impl ClusterDataConverter<SAMRecordsForCluster> for ClusterDataToSamConverter {
    fn convertClusterToOutputRecord(
        &self,
        mut cluster: ClusterData,
        turn: &Turn,
        settle: &mut dyn FnMut() -> Outcome,
    ) -> Outcome<SAMRecordsForCluster> {
        let mut ret = SAMRecordsForCluster::new(self.output_records_per_cluster)?;
        let read_name = self
            .read_name_encoder
            .generate_read_name(Some(&cluster), None)?;
        let emit = self.has_sample_barcode
            && match self.barcode_population_strategy {
                Some(PopulateBarcode::ALWAYS) => true,
                Some(PopulateBarcode::ORPHANS_ONLY) => cluster.get_matched_barcode().is_none(),
                Some(PopulateBarcode::INEXACT_MATCH) => {
                    let actual = IlluminaUtil::byteArrayToString(
                        Some(&self.getBarcodeSeqs(&cluster)?),
                        Some(&JStr::from("")),
                    )?;
                    Some(actual.to_string_lossy().as_str()) != cluster.get_matched_barcode()
                }
                _ => false,
            };
        let unmatched = emit
            .then(|| self.getUnmatchedBarcode(&cluster))
            .transpose()?;
        let quality = (unmatched.is_some() && self.include_qualities_with_barcode)
            .then(|| self.getBarcodeQuality(&cluster))
            .transpose()?;

        let (mut indexes, mut qualities) = (Vec::new(), Vec::new());
        if self.has_molecular_barcode {
            for &index in &*self.molecular_barcode_indices {
                let read = cluster.get_read(index)?;
                let bases = read.get_bases().ok_or_else(|| {
                    null(r#"Cannot read the array length because "bytes" is null"#)
                })?;
                indexes.push(Self::convertMissingToNoCall(&String::from_utf8_lossy(
                    bases,
                )));
                qualities.push(fastq(read)?);
            }
        }

        // Java always tries index 0. Exactly two templates cause a second record.
        let mut write_template = |n: usize| -> JResult<()> {
            let indices = &self.template_indices;
            let index = indices.get(n).ok_or_else(|| {
                error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {n} out of bounds for length {}", indices.len()),
                )
            })?;
            let lane = cluster.get_lane();
            let pf = cluster.is_pf().ok_or_else(|| null(
                r#"Cannot invoke "java.lang.Boolean.booleanValue()" because the return value of "picard.illumina.parser.ClusterData.isPf()" is null"#,
            ))?;
            let record = self.createSamRecord(
                cluster.get_read_mut(*index)?,
                &read_name,
                pf,
                n == 0,
                unmatched.as_deref(),
                quality.as_deref(),
                &indexes,
                &qualities,
                lane,
            )?;
            if n == 0 {
                ret.set_first(record)
            } else {
                ret.records[n] = Some(marker(record));
                Ok(())
            }
        };
        write_template(0)?;
        if self.is_paired_end {
            write_template(1)?;
        }
        if let Some(marker) = &self.adapter_marker {
            self.mark_adapters(marker, &ret, turn, settle)?;
        }
        Ok(ret)
    }
    // Equivalence: EQP-ADAPTER-ORDER
    fn settled_by(&self) -> Option<usize> {
        self.settled.get().copied()
    }
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::picard::{
        illumina::{
            basecalls_converter::ConversionOrder, extract_illumina_barcodes::for_each_tile,
            parser::read_type::ReadType,
        },
        util::{clipping_utility::AdapterRef, illumina_util::IlluminaAdapterId},
    };
    use std::sync::Arc;

    /// Single reads of 60 bases. Some of them end with one of two adapters.
    pub(crate) fn tile(number: i32, share: [usize; 2]) -> Vec<ClusterData> {
        let adapters = ["AGATCGGAAGAGCACACGTCT", "CTGTCTCTTATACACATCTCC"];
        let mut state = number as u32;
        let mut random = |n: usize| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12345);
            (state >> 16) as usize % n
        };
        let cluster = |i: i32| {
            let mut bases: Vec<u8> = (0..60).map(|_| b"ACGT"[random(4)]).collect();
            let kind = random(100);
            for (adapter, range) in adapters.iter().zip([0..share[0], share[0]..share[1]]) {
                if range.contains(&kind) {
                    bases.truncate(20 + random(20));
                    bases.extend_from_slice(adapter.as_bytes());
                }
            }
            let mut read = ReadData::with_type(Some(ReadType::T));
            read.set_qualities(Some(vec![30; bases.len()]));
            read.set_bases(Some(bases));
            let mut cluster = ClusterData::from_reads(vec![read]);
            cluster.set_lane(1);
            cluster.set_tile(number);
            cluster.set_x(i);
            cluster.set_pf(true);
            cluster
        };
        (0..300).map(cluster).collect()
    }

    pub(crate) fn converter() -> ClusterDataToSamConverter {
        let adapters = [IlluminaAdapterId::INDEXED, IlluminaAdapterId::NEXTERA_V2]
            .map(|id| Some(AdapterRef::Illumina(id)));
        let structure = ReadStructure::parse(Some("60T")).unwrap();
        ClusterDataToSamConverter::new(
            Some("RUN"),
            LaneToReadGroup::new(),
            Some(&structure),
            Some(&adapters),
            Some(PopulateBarcode::ORPHANS_ONLY),
            false,
        )
        .unwrap()
    }

    /// The XT tags of six tiles. A tile writes its records whenever it has `size` of
    /// them, like a sorting collection. What is written keeps its tag.
    fn tags(share: [usize; 2], size: usize, workers: usize) -> Vec<Option<i32>> {
        let converter = converter();
        let order = Arc::new(ConversionOrder::default());
        let tag = |records: &SAMRecordsForCluster| {
            let guard = records.records[0].as_ref().unwrap().lock().unwrap();
            let record = guard.borrow();
            record.getIntegerAttribute("XT").unwrap()
        };
        let mut jobs: Vec<_> = (0..6)
            .map(|i| (tile(1101 + i, share), Turn::new(&order, i as usize)))
            .map(|(clusters, turn)| (clusters, Some(turn), Vec::new(), Vec::new()))
            .collect();
        let outcomes = for_each_tile(&mut jobs, workers, |job| {
            let turn = job.1.take().unwrap();
            for cluster in job.0.drain(..) {
                let records =
                    converter.convertClusterToOutputRecord(cluster, &turn, &mut || Ok(()));
                job.2.push(records.map_err(|e| e.as_exception())?);
                if job.2.len() == size {
                    job.3.extend(job.2.drain(..).map(|records| tag(&records)));
                }
            }
            Ok(())
        });
        assert!(outcomes.iter().all(Result::is_ok));
        // The tags of the other records can be removed until the last tile is converted.
        let tags = jobs.iter().flat_map(|job| {
            let left = job.2.iter().map(tag);
            job.3.iter().copied().chain(left)
        });
        tags.collect()
    }

    /// Picard does not convert the cluster after a record that it could not write.
    #[test]
    fn no_adapter_counts_after_a_failed_write() {
        for failing in [0, 1, 40, 99, 100] {
            let converter = converter();
            let order = Arc::new(ConversionOrder::default());
            let turn = Turn::new(&order, 0);
            let mut settled = 0;
            let mut settle = || {
                if settled == failing {
                    return Err(illegal_argument("full").into());
                }
                settled += 1;
                Ok(())
            };
            let result = tile(1101, [30, 60]).into_iter().try_for_each(|cluster| {
                let record = converter.convertClusterToOutputRecord(cluster, &turn, &mut settle);
                record.map(drop)
            });
            // It asks before each adapter that counts, and never after the choice.
            assert_eq!(result.is_err(), failing < 100);
            assert_eq!(settled, failing);
            let progress = converter.adapter_marker.as_ref().unwrap().progress();
            assert_eq!(progress.1, failing);
            assert_eq!(converter.settled_by(), (failing == 100).then_some(0));
        }
    }

    #[test]
    fn the_adapters_do_not_depend_on_the_number_of_workers() {
        let mut sizes_matter = 0;
        for share in [[5, 10], [0, 8], [0, 0], [1, 2], [40, 41]] {
            let kept_in_memory = tags(share, usize::MAX, 1);
            for size in [usize::MAX, 100, 7, 1] {
                let expected = tags(share, size, 1);
                assert_eq!(expected.len(), 1800);
                assert_eq!(tags(share, size, 6), expected, "{share:?} {size}");
                sizes_matter += usize::from(expected != kept_in_memory);
            }
        }
        assert!(sizes_matter > 3, "records are written before the threshold");
    }
}
