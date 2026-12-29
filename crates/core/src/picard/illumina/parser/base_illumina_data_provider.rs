//! Port of `picard/illumina/parser/BaseIlluminaDataProvider.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    cbcl_data::CbclData,
    cluster_data::ClusterData,
    illumina_data::{BarcodeData, BaseData, PfData, PositionalData, QualityData},
    output_mapping::OutputMapping,
    read_type::ReadType,
};
use crate::helpers::exceptions::{Outcome, null};
use rupicard_jdk::java::lang::throwable::JResult;

/// The Java pattern uses ASCII digits and a non-DOTALL suffix.
#[derive(Clone, Copy, Debug)]
pub struct FileNamePattern;
pub const FILE_NAME_PATTERN: FileNamePattern = FileNamePattern;

impl FileNamePattern {
    pub const fn pattern(self) -> &'static str {
        r"^s_\d+_(\d{1,5}).+"
    }

    pub fn matches(self, name: Option<&str>) -> JResult<bool> {
        Ok(self.capture(name)?.is_some())
    }

    /// Return capture group one, retaining its leading zeros.
    pub fn capture(self, name: Option<&str>) -> JResult<Option<&str>> {
        let name = name.ok_or_else(|| {
            null(r#"Cannot invoke "java.lang.CharSequence.length()" because "this.text" is null"#)
        })?;
        let Some((lane, suffix)) = name.strip_prefix("s_").and_then(|s| s.split_once('_')) else {
            return Ok(None);
        };
        if lane.is_empty()
            || !lane.bytes().all(|c| c.is_ascii_digit())
            || suffix.contains(['\n', '\r', '\u{85}', '\u{2028}', '\u{2029}'])
        {
            return Ok(None);
        }
        // Greedy digits must leave at least one character for .+, even if
        // the character given back to that suffix is itself a digit.
        let n = suffix
            .bytes()
            .take(5)
            .take_while(u8::is_ascii_digit)
            .count()
            .min(suffix.len().saturating_sub(1));
        Ok((n != 0).then(|| &suffix[..n]))
    }
}

/// The abstract methods. The concrete provider owns iteration, close and seek state.
pub trait Provider {
    /// A provider is its own iterator.
    fn iterator(&mut self) -> &mut Self
    where
        Self: Sized,
    {
        self
    }
    fn hasNext(&mut self) -> Outcome<bool>;
    fn next(&mut self) -> Outcome<ClusterData>;
    fn close(&mut self) -> Outcome;
    fn seekToTile(&mut self, tile: Option<i32>) -> Outcome;
}

#[derive(Debug)]
pub struct BaseIlluminaDataProvider {
    pub lane: i32,
    pub outputReadTypes: Vec<Option<ReadType>>,
}

impl BaseIlluminaDataProvider {
    pub const FILE_NAME_PATTERN: FileNamePattern = FILE_NAME_PATTERN;

    pub fn new(lane: i32, output_mapping: Option<&OutputMapping>) -> JResult<Self> {
        let mapping=output_mapping.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.OutputMapping.numOutputReads()" because "outputMapping" is null"#))?;
        let mut outputReadTypes = Vec::new();
        let mut iter = mapping.get_output_descriptors().iterator();
        while iter.has_next() {
            let descriptor = iter
                .next_java()?
                .ok_or_else(|| null(r#"Cannot read field "type" because "rd" is null"#))?;
            outputReadTypes.push(descriptor.read_type);
        }
        Ok(Self {
            lane,
            outputReadTypes,
        })
    }

    pub fn addPositionalData(
        &self,
        cluster: &mut ClusterData,
        data: &impl PositionalData,
    ) -> JResult<()> {
        cluster.set_x(data.get_x_coordinate()?);
        cluster.set_y(data.get_y_coordinate()?);
        Ok(())
    }

    pub fn addPfData(&self, cluster: &mut ClusterData, data: &impl PfData) {
        cluster.set_pf(data.is_pf());
    }

    pub fn addBarcodeData(
        &self,
        cluster: &mut ClusterData,
        data: &mut impl BarcodeData,
    ) -> Outcome {
        cluster.set_matched_barcode(data.get_barcode()?);
        Ok(())
    }

    pub fn addReadDataBases(&self, cluster: &mut ClusterData, data: &mut impl BaseData) {
        for (i, read) in cluster.reads_mut().iter_mut().enumerate() {
            read.set_bases(data.get_bases(i));
        }
    }

    pub fn addReadDataQualities(&self, cluster: &mut ClusterData, data: &mut impl QualityData) {
        for (i, read) in cluster.reads_mut().iter_mut().enumerate() {
            read.set_qualities(data.get_qualities(i));
        }
    }

    pub fn addReadDataCbcl(&self, cluster: &mut ClusterData, data: &mut CbclData) -> JResult<()> {
        self.addReadDataBases(cluster, data);
        self.addReadDataQualities(cluster, data);
        self.addPfData(cluster, data);
        self.addPositionalData(cluster, data)
    }

    pub fn fileToTile(fileName: Option<&str>) -> JResult<Option<i32>> {
        Ok(FILE_NAME_PATTERN
            .capture(fileName)?
            .map(|digits| digits.bytes().fold(0, |n, b| n * 10 + i32::from(b - b'0'))))
    }
}

#[cfg(test)]
mod tests {
    use super::super::{bcl_data::BclData, read_structure::ReadStructure};
    use super::*;

    fn provider() -> BaseIlluminaDataProvider {
        let reads = ReadStructure::parse(Some("2T1S1B")).unwrap();
        let mapping = OutputMapping::new(Some(&reads)).unwrap();
        BaseIlluminaDataProvider::new(-2, Some(&mapping)).unwrap()
    }

    #[test]
    fn pattern_leaves_a_nonempty_suffix() {
        for (s, capture) in [
            ("s_9_1", None),
            ("s_9_12", Some("1")),
            ("s_9_123456", Some("12345")),
            ("s_9_001🌱", Some("001")),
            ("s_9_1z\n", None),
            ("s_9_1\u{85}", None),
            ("s_２_2q", None),
        ] {
            assert_eq!(FILE_NAME_PATTERN.capture(Some(s)).unwrap(), capture);
        }
    }
    #[test]
    fn decoded_arrays_retain_their_storage_when_moved_to_a_cluster() {
        let provider = provider();
        let mut cluster = ClusterData::from_types(&provider.outputReadTypes);
        let mut source = BclData::new(&[2, 1]);
        let read = &mut source.reads[0];
        let (bases, qualities): (Vec<_>, Vec<_>) = [40, 45]
            .into_iter()
            .map(super::super::readers::base_bcl_reader::BaseBclReader::decodeBasecall)
            .unzip();
        let saved = (bases.as_ptr(), qualities.as_ptr());
        read.set_bases(Some(bases));
        read.set_qualities(Some(qualities));
        provider.addReadDataBases(&mut cluster, &mut source);
        provider.addReadDataQualities(&mut cluster, &mut source);
        let read = cluster.get_read(0).unwrap();
        let bases = read.get_bases().unwrap();
        let qualities = read.get_qualities().unwrap();
        assert_eq!(bases, b"AC");
        assert_eq!(qualities, &[10, 11]);
        assert_eq!((bases.as_ptr(), qualities.as_ptr()), saved);
    }

    #[test]
    fn requested_arrays_move_into_the_reads_in_order() {
        let provider = provider();
        assert_eq!(
            provider.outputReadTypes,
            [Some(ReadType::T), Some(ReadType::B)]
        );
        let mut cluster = ClusterData::from_types(&provider.outputReadTypes);
        let mut source = BclData::new(&[2, 1]);
        provider.addReadDataBases(&mut cluster, &mut source);
        assert_eq!(cluster.get_read(0).unwrap().get_bases(), Some(&[0, 0][..]));
        assert_eq!(cluster.get_read(1).unwrap().get_bases(), Some(&[0][..]));
        assert!(cluster.get_read(1).unwrap().get_qualities().is_none());
        assert_eq!(
            cluster.get_read(2).unwrap_err().class,
            "java.lang.ArrayIndexOutOfBoundsException"
        );
    }
}
