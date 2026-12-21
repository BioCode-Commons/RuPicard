//! Port of `picard/illumina/parser/BaseIlluminaDataProvider.java` (owner: T33A).
#![allow(non_snake_case)]

use super::{
    cbcl_data::CbclData,
    cluster_data::ClusterData,
    illumina_data::{
        BarcodeData, BarcodeOutput, BaseData, PfData, PositionalData, QualityData, SharedRows,
    },
    output_mapping::OutputMapping,
    read_type::ReadType,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};

fn null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

fn missing_cluster(method: &str) -> JavaException {
    null(&format!(
        r#"Cannot invoke "picard.illumina.parser.ClusterData.{method}" because "clusterData" is null"#
    ))
}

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

/// The concrete subclass owns iteration, close and seek state.
pub trait Provider {
    fn hasNext(&mut self) -> JResult<bool>;
    fn next(&mut self) -> JResult<ClusterData>;
    fn close(&mut self);
    fn seekToTile(&mut self, tile: Option<i32>) -> JResult<()>;
}

/// Java returns the same iterator, including when called on the base interface.
pub trait ProviderIterator: Provider {
    fn iterator(&mut self) -> &mut Self {
        self
    }
}
impl<T: Provider + ?Sized> ProviderIterator for T {}

/// Stored and deferred barcode records have different getter return types.
pub trait BarcodeValue {
    fn into_barcode(self) -> JResult<Option<String>>;
}
impl BarcodeValue for Option<&str> {
    fn into_barcode(self) -> JResult<Option<String>> {
        Ok(self.map(str::to_owned))
    }
}
impl BarcodeValue for JResult<Option<String>> {
    fn into_barcode(self) -> JResult<Option<String>> {
        self
    }
}

/// A custom Java data source may return a null outer matrix. Existing BCL
/// readers always supply a matrix, whose individual rows may still be null.
pub trait BaseRows {
    fn base_rows(&self) -> Option<SharedRows>;
}
impl<T: BaseData + ?Sized> BaseRows for T {
    fn base_rows(&self) -> Option<SharedRows> {
        Some(self.get_bases())
    }
}
pub trait QualityRows {
    fn quality_rows(&self) -> Option<SharedRows>;
}
impl<T: QualityData + ?Sized> QualityRows for T {
    fn quality_rows(&self) -> Option<SharedRows> {
        Some(self.get_qualities())
    }
}

#[derive(Debug)]
pub struct BaseIlluminaDataProvider {
    pub lane: i32,
    pub outputReadTypes: Vec<Option<ReadType>>,
    pub numReads: i32,
}

#[derive(Clone, Copy)]
enum Field {
    Bases,
    Qualities,
}

fn transfer(
    cluster: Option<&ClusterData>,
    n: i32,
    rows: Option<SharedRows>,
    field: Field,
) -> JResult<()> {
    for i in 0..n {
        // Java evaluates the receiver expression first, then the array
        // access, then dereferences the receiver for the setter invocation.
        let read = cluster
            .ok_or_else(|| missing_cluster("getRead(int)"))?
            .get_read(i)?;
        let matrix = rows
            .as_ref()
            .ok_or_else(|| {
                null(match field {
                    Field::Bases => r#"Cannot load from object array because "bases" is null"#,
                    Field::Qualities => {
                        r#"Cannot load from object array because "qualities" is null"#
                    }
                })
            })?
            .borrow();
        let row = matrix
            .get(i as usize)
            .cloned()
            .ok_or_else(|| JavaException {
                class: "java.lang.ArrayIndexOutOfBoundsException",
                message: Some(
                    format!("Index {i} out of bounds for length {}", matrix.len()).into(),
                ),
            })?;
        let read=read.ok_or_else(|| {
            let setter=match field {Field::Bases=>"setBases",Field::Qualities=>"setQualities"};
            null(&format!(r#"Cannot invoke "picard.illumina.parser.ReadData.{setter}(byte[])" because the return value of "picard.illumina.parser.ClusterData.getRead(int)" is null"#))
        })?;
        match field {
            Field::Bases => read.borrow_mut().set_bases(row),
            Field::Qualities => read.borrow_mut().set_qualities(row),
        }
    }
    Ok(())
}

impl BaseIlluminaDataProvider {
    pub const FILE_NAME_PATTERN: FileNamePattern = FILE_NAME_PATTERN;

    pub fn new(lane: i32, output_mapping: Option<&OutputMapping>) -> JResult<Self> {
        let mapping=output_mapping.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.OutputMapping.numOutputReads()" because "outputMapping" is null"#))?;
        let numReads = mapping.num_output_reads();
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
            numReads,
        })
    }

    pub fn addPositionalData(
        &self,
        cluster: Option<&mut ClusterData>,
        data: Option<&dyn PositionalData>,
    ) -> JResult<()> {
        let data=data.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.PositionalData.getXCoordinate()" because "posData" is null"#))?;
        let x = data.get_x_coordinate()?;
        let cluster = cluster.ok_or_else(|| missing_cluster("setX(int)"))?;
        cluster.set_x(x);
        cluster.set_y(data.get_y_coordinate()?);
        Ok(())
    }

    pub fn addPfData(
        &self,
        cluster: Option<&mut ClusterData>,
        data: Option<&dyn PfData>,
    ) -> JResult<()> {
        let pf=data.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.PfData.isPf()" because "pfData" is null"#))?.is_pf();
        cluster
            .ok_or_else(|| missing_cluster("setPf(boolean)"))?
            .set_pf(pf);
        Ok(())
    }

    pub fn addBarcodeData<O: BarcodeOutput, D: BarcodeData<O> + ?Sized>(
        &self,
        cluster: Option<&mut ClusterData>,
        data: Option<&D>,
    ) -> JResult<()>
    where
        for<'a> O::Value<'a>: BarcodeValue,
    {
        let barcode=data.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.BarcodeData.getBarcode()" because "barcodeData" is null"#))?.get_barcode().into_barcode()?;
        cluster
            .ok_or_else(|| missing_cluster("setMatchedBarcode(String)"))?
            .set_matched_barcode(barcode);
        Ok(())
    }

    pub fn addReadDataBases<D: BaseRows + ?Sized>(
        &self,
        cluster: Option<&mut ClusterData>,
        numReads: i32,
        data: Option<&D>,
    ) -> JResult<()> {
        let rows=data.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.BaseData.getBases()" because "baseData" is null"#))?.base_rows();
        transfer(cluster.as_deref(), numReads, rows, Field::Bases)
    }

    pub fn addReadDataQualities<D: QualityRows + ?Sized>(
        &self,
        cluster: Option<&mut ClusterData>,
        numReads: i32,
        data: Option<&D>,
    ) -> JResult<()> {
        let rows=data.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.QualityData.getQualities()" because "qualityData" is null"#))?.quality_rows();
        transfer(cluster.as_deref(), numReads, rows, Field::Qualities)
    }

    pub fn addReadDataCbcl(
        &self,
        cluster: Option<&mut ClusterData>,
        numReads: i32,
        data: Option<&CbclData>,
    ) -> JResult<()> {
        let data=data.ok_or_else(||null(r#"Cannot invoke "picard.illumina.parser.CbclData.getBases()" because "cbclData" is null"#))?;
        transfer(
            cluster.as_deref(),
            numReads,
            Some(data.get_bases()),
            Field::Bases,
        )?;
        transfer(
            cluster.as_deref(),
            numReads,
            Some(data.get_qualities()),
            Field::Qualities,
        )?;
        let cluster = cluster.ok_or_else(|| missing_cluster("setPf(boolean)"))?;
        cluster.set_pf(data.is_pf());
        let position=data.get_position_info().ok_or_else(||null(r#"Cannot read field "xQseqCoord" because the return value of "picard.illumina.parser.CbclData.getPositionInfo()" is null"#))?;
        cluster.set_x(position.x_qseq_coord);
        cluster.set_y(position.y_qseq_coord);
        Ok(())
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
    use std::rc::Rc;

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
    fn failed_transfer_keeps_preceding_aliases() {
        let provider = provider();
        assert_eq!(
            provider.outputReadTypes,
            [Some(ReadType::T), Some(ReadType::B)]
        );
        let mut cluster = ClusterData::from_types(&provider.outputReadTypes);
        let source = BclData::new(Some(&[2])).unwrap();
        let error = provider
            .addReadDataBases(Some(&mut cluster), 2, Some(&source))
            .unwrap_err();
        assert_eq!(error.class, "java.lang.ArrayIndexOutOfBoundsException");
        let read = cluster.get_read(0).unwrap().unwrap();
        assert!(Rc::ptr_eq(
            &read.borrow().get_bases().unwrap(),
            source.bases.borrow()[0].as_ref().unwrap()
        ));
    }
    #[test]
    fn missing_position_follows_both_transfers_and_pf() {
        let provider = provider();
        let mut cluster = ClusterData::from_types(&provider.outputReadTypes);
        let source = CbclData::new(Some(&[3, 2]), 11).unwrap();
        let error = provider
            .addReadDataCbcl(Some(&mut cluster), 2, Some(&source))
            .unwrap_err();
        assert_eq!(error.class, "java.lang.NullPointerException");
        assert_eq!(cluster.is_pf(), Some(true));
        assert_eq!(
            cluster
                .get_read(1)
                .unwrap()
                .unwrap()
                .borrow()
                .get_qualities()
                .unwrap()
                .borrow()
                .len(),
            2
        );
    }
}
