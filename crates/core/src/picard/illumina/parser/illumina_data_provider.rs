//! Port of `picard/illumina/parser/IlluminaDataProvider.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    barcode_parser::{BarcodeRecord, DeferredBarcode},
    base_illumina_data_provider::{BaseIlluminaDataProvider, BaseRows, QualityRows},
    bcl_data::BclData,
    bcl_parser::BclParser,
    cbcl_data::CbclData,
    cluster_data::ClusterData,
    filter_parser::FilterRecord,
    illumina_data::{BarcodeData, PfData, PositionalData},
    illumina_data_type::IlluminaDataType,
    illumina_parser::IlluminaParser,
    multi_tile_bcl_parser::MultiTileBclParser,
    multi_tile_filter_parser::FilterRecord as MultiFilterRecord,
    multi_tile_locs_parser::LocsRecord,
    output_mapping::OutputMapping,
    per_tile_parser::{null, unsupported},
    pos_parser::PosRecord,
    readers::m_map_backed_iterator_factory::file_path,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    ops::{Deref, DerefMut},
    path::{Path, PathBuf},
    rc::Rc,
};

/// Capability checks are performed in the order requested by the caller.
/// Merely storing a record does not evaluate any of its getters.
pub trait ProviderData {
    fn class_name(&self) -> &str;
    fn position(&self) -> Option<&dyn PositionalData> {
        None
    }
    fn pf(&self) -> Option<&dyn PfData> {
        None
    }
    fn barcode(&self) -> Option<&dyn BarcodeData<DeferredBarcode>> {
        None
    }
    fn stored_barcode(&self) -> Option<&dyn BarcodeData> {
        None
    }
    fn bases(&self) -> Option<&dyn BaseRows> {
        None
    }
    fn qualities(&self) -> Option<&dyn QualityRows> {
        None
    }
}

impl ProviderData for BclData {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.BclData"
    }
    fn bases(&self) -> Option<&dyn BaseRows> {
        Some(self)
    }
    fn qualities(&self) -> Option<&dyn QualityRows> {
        Some(self)
    }
}

impl ProviderData for CbclData {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.CbclData"
    }
    fn bases(&self) -> Option<&dyn BaseRows> {
        Some(self)
    }
    fn qualities(&self) -> Option<&dyn QualityRows> {
        Some(self)
    }
    fn position(&self) -> Option<&dyn PositionalData> {
        Some(self)
    }
    fn pf(&self) -> Option<&dyn PfData> {
        Some(self)
    }
}

impl ProviderData for FilterRecord {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.FilterParser$1$1"
    }
    fn pf(&self) -> Option<&dyn PfData> {
        Some(self)
    }
}

impl ProviderData for MultiFilterRecord {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.MultiTileFilterParser$1"
    }
    fn pf(&self) -> Option<&dyn PfData> {
        Some(self)
    }
}

impl ProviderData for PosRecord {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.PosParser$1$1"
    }
    fn position(&self) -> Option<&dyn PositionalData> {
        Some(self)
    }
}

impl ProviderData for LocsRecord {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.MultiTileLocsParser$1"
    }
    fn position(&self) -> Option<&dyn PositionalData> {
        Some(self)
    }
}

impl ProviderData for BarcodeRecord {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.BarcodeParser$BarcodeDataIterator$1"
    }
    fn barcode(&self) -> Option<&dyn BarcodeData<DeferredBarcode>> {
        Some(self)
    }
}

/// The parser returns an object of a different concrete type for each format.
/// A null record is distinct from an exhausted parser.
pub trait ProviderParser {
    fn class_name(&self) -> &str;
    fn hasNext(&mut self) -> JResult<bool>;
    fn getTileOfNextCluster(&mut self) -> JResult<i32>;
    fn next(&mut self) -> JResult<Option<Box<dyn ProviderData>>>;
    fn seekToTile(&mut self, tile: i32) -> JResult<()>;
    fn close(&mut self) -> JResult<()>;
}

pub struct TypedParser<P> {
    java_class: &'static str,
    pub parser: P,
}
impl<P> TypedParser<P> {
    pub fn new(java_class: &'static str, parser: P) -> Self {
        Self { java_class, parser }
    }
}
impl<P: IlluminaParser> ProviderParser for TypedParser<P>
where
    P::Data: ProviderData + 'static,
{
    fn class_name(&self) -> &str {
        self.java_class
    }
    fn hasNext(&mut self) -> JResult<bool> {
        self.parser.hasNext()
    }
    fn getTileOfNextCluster(&mut self) -> JResult<i32> {
        self.parser.getTileOfNextCluster()
    }
    fn next(&mut self) -> JResult<Option<Box<dyn ProviderData>>> {
        Ok(Some(Box::new(self.parser.next()?)))
    }
    fn seekToTile(&mut self, tile: i32) -> JResult<()> {
        self.parser.seekToTile(tile)
    }
    fn close(&mut self) -> JResult<()> {
        self.parser.close();
        Ok(())
    }
}

// BCL parsers have a fallible close. Dispatch to the inherited methods
// explicitly so a missing cycle parser still raises its Java exception.
impl ProviderParser for BclParser {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.BclParser"
    }
    fn hasNext(&mut self) -> JResult<bool> {
        self.deref_mut().hasNext()
    }
    fn getTileOfNextCluster(&mut self) -> JResult<i32> {
        self.deref_mut().getTileOfNextCluster()
    }
    fn next(&mut self) -> JResult<Option<Box<dyn ProviderData>>> {
        Ok(Some(Box::new(BclParser::next(self)?)))
    }
    fn seekToTile(&mut self, tile: i32) -> JResult<()> {
        self.deref_mut().seekToTile(tile)
    }
    fn close(&mut self) -> JResult<()> {
        self.deref_mut().close()
    }
}
impl ProviderParser for MultiTileBclParser {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.MultiTileBclParser"
    }
    fn hasNext(&mut self) -> JResult<bool> {
        self.deref_mut().hasNext()
    }
    fn getTileOfNextCluster(&mut self) -> JResult<i32> {
        self.deref_mut().getTileOfNextCluster()
    }
    fn next(&mut self) -> JResult<Option<Box<dyn ProviderData>>> {
        Ok(Some(Box::new(self.deref_mut().next()?)))
    }
    fn seekToTile(&mut self, tile: i32) -> JResult<()> {
        self.deref_mut().seekToTile(tile)
    }
    fn close(&mut self) -> JResult<()> {
        self.deref_mut().close()
    }
}

pub type ParserRef<'a> = Rc<RefCell<dyn ProviderParser + 'a>>;

/// One entry of the Java parser map, with its set in iteration order.
pub struct ParserBinding<'a> {
    pub parser: Option<ParserRef<'a>>,
    pub data_types: Option<Vec<Option<IlluminaDataType>>>,
}

struct Entry<'a> {
    parser: Option<ParserRef<'a>>,
    data_types: Vec<Option<IlluminaDataType>>,
}

pub struct IlluminaDataProvider<'a> {
    pub base: BaseIlluminaDataProvider,
    basecallDirectory: Option<PathBuf>,
    entries: Vec<Entry<'a>>,
}

impl Deref for IlluminaDataProvider<'_> {
    type Target = BaseIlluminaDataProvider;
    fn deref(&self) -> &Self::Target {
        &self.base
    }
}
impl DerefMut for IlluminaDataProvider<'_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.base
    }
}

fn picard(message: impl Into<String>) -> JavaException {
    JavaException {
        class: "picard.PicardException",
        message: Some(message.into().into()),
    }
}

fn wrong_type(record: &dyn ProviderData, interface: &str) -> JavaException {
    let actual = record.class_name();
    let target = format!("picard.illumina.parser.{interface}");
    JavaException{class:"java.lang.ClassCastException",message:Some(format!(
        "class {actual} cannot be cast to class {target} ({actual} and {target} are in unnamed module of loader 'app')"
    ).into())}
}

fn missing_parser(method: &str, which: &str) -> JavaException {
    null(&format!(
        r#"Cannot invoke "picard.illumina.parser.IlluminaParser.{method}" because "{which}" is null"#
    ))
}

impl<'a> IlluminaDataProvider<'a> {
    pub fn new(
        outputMapping: Option<&OutputMapping>,
        parsersToDataTypes: Option<Vec<ParserBinding<'a>>>,
        basecallDirectory: Option<&Path>,
        lane: i32,
    ) -> JResult<Self> {
        let base = BaseIlluminaDataProvider::new(lane, outputMapping)?;
        let basecallDirectory = basecallDirectory.map(file_path);
        let bindings = parsersToDataTypes.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Map.size()" because "parsersToDataTypes" is null"#)
        })?;
        if bindings.is_empty() {
            return Err(picard(
                "There were 0 parsers passed to IlluminaDataProvider!",
            ));
        }
        let mut entries = Vec::with_capacity(bindings.len());
        for binding in bindings {
            let data_types = binding.data_types.ok_or_else(|| {
                null(r#"Cannot invoke "java.util.Set.size()" because "dts" is null"#)
            })?;
            entries.push(Entry {
                parser: binding.parser,
                data_types,
            });
        }
        Ok(Self {
            base,
            basecallDirectory,
            entries,
        })
    }

    pub fn iterator(&mut self) -> &mut Self {
        self
    }

    fn first(&self) -> JResult<&ParserRef<'a>> {
        self.entries[0]
            .parser
            .as_ref()
            .ok_or_else(|| missing_parser("hasNext()", "this.parsers[0]"))
    }

    pub fn hasNext(&mut self) -> JResult<bool> {
        if self.first()?.borrow_mut().hasNext()? {
            return Ok(true);
        }
        // Only an exhausted first parser triggers a length comparison.
        for entry in &self.entries[1..] {
            let parser = entry
                .parser
                .as_ref()
                .ok_or_else(|| missing_parser("hasNext()", "this.parsers[i]"))?;
            if parser.borrow_mut().hasNext()? {
                let path = self
                    .basecallDirectory
                    .as_ref()
                    .map(|dir| dir.to_string_lossy())
                    .unwrap_or_else(|| "null".into());
                return Err(picard(format!(
                    "Unequal length Illumina files in {path}, lane {}. Failing parser: {}",
                    self.base.lane,
                    parser.borrow().class_name()
                )));
            }
        }
        Ok(false)
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> JResult<ClusterData> {
        self.next_cluster(true)
    }

    // CollectIlluminaBasecallingMetrics requests position, PF and optional
    // barcode data. These parsers never populate a ReadData object. Keep
    // public iteration and any reader with base or quality data unchanged.
    pub(in crate::picard::illumina) fn next_for_metrics(&mut self) -> JResult<ClusterData> {
        use IlluminaDataType::{BaseCalls, QualityScores};
        let reads = self.entries.iter().any(|entry| {
            entry
                .data_types
                .iter()
                .any(|kind| matches!(kind, Some(BaseCalls | QualityScores)))
        });
        self.next_cluster(reads)
    }

    fn next_cluster(&mut self, reads: bool) -> JResult<ClusterData> {
        if !self.hasNext()? {
            return Err(JavaException {
                class: "java.util.NoSuchElementException",
                message: None,
            });
        }
        let mut cluster = if reads {
            ClusterData::from_types(&self.base.outputReadTypes)
        } else {
            ClusterData::from_reads(None)
        };
        cluster.set_lane(self.base.lane);
        // Capture the tile before next() moves any parser to another tile.
        cluster.set_tile(self.first()?.borrow_mut().getTileOfNextCluster()?);
        for entry in &self.entries {
            let parser = entry
                .parser
                .as_ref()
                .ok_or_else(|| missing_parser("next()", "this.parsers[i]"))?;
            let record = parser.borrow_mut().next()?;
            // Java consumes one record even for an empty requested type set.
            for &tag in &entry.data_types {
                let kind=tag.ok_or_else(||null(
                    r#"Cannot invoke "picard.illumina.parser.IlluminaDataType.ordinal()" because "ilDataType" is null"#))?;
                self.dispatch(&mut cluster, record.as_deref(), kind)?;
            }
        }
        Ok(cluster)
    }

    fn dispatch(
        &self,
        cluster: &mut ClusterData,
        record: Option<&dyn ProviderData>,
        kind: IlluminaDataType,
    ) -> JResult<()> {
        // A null reference survives a Java cast. Let the inherited transfer
        // method report the getter-specific NPE, in the original order.
        fn cast<'r, T: ?Sized + 'r>(
            record: Option<&'r dyn ProviderData>,
            interface: &str,
            get: impl FnOnce(&'r dyn ProviderData) -> Option<&'r T>,
        ) -> JResult<Option<&'r T>> {
            record
                .map(|r| get(r).ok_or_else(|| wrong_type(r, interface)))
                .transpose()
        }
        use IlluminaDataType::*;
        match kind {
            Position => self.base.addPositionalData(
                Some(cluster),
                cast(record, "PositionalData", |r| r.position())?,
            ),
            PF => self
                .base
                .addPfData(Some(cluster), cast(record, "PfData", |r| r.pf())?),
            Barcodes => {
                if let Some(deferred) = record.and_then(|r| r.barcode()) {
                    self.base.addBarcodeData(Some(cluster), Some(deferred))
                } else {
                    self.base.addBarcodeData(
                        Some(cluster),
                        cast(record, "BarcodeData", |r| r.stored_barcode())?,
                    )
                }
            }
            BaseCalls => self.base.addReadDataBases(
                Some(cluster),
                self.base.numReads,
                cast(record, "BaseData", |r| r.bases())?,
            ),
            QualityScores => self.base.addReadDataQualities(
                Some(cluster),
                self.base.numReads,
                cast(record, "QualityData", |r| r.qualities())?,
            ),
        }
    }

    pub fn remove(&self) -> JResult<()> {
        Err(unsupported())
    }

    pub fn seekToTile(&mut self, oneBasedTileNumber: Option<i32>) -> JResult<()> {
        // Unboxing takes place before the first null receiver check.
        let tile=oneBasedTileNumber.ok_or_else(||null(
            r#"Cannot invoke "java.lang.Integer.intValue()" because "oneBasedTileNumber" is null"#))?;
        for entry in &self.entries {
            let parser = entry
                .parser
                .as_ref()
                .ok_or_else(|| missing_parser("seekToTile(int)", "parser"))?;
            parser.borrow_mut().seekToTile(tile)?;
        }
        Ok(())
    }

    pub fn close(&mut self) -> JResult<()> {
        for entry in &self.entries {
            let parser = entry
                .parser
                .as_ref()
                .ok_or_else(|| missing_parser("close()", "parser"))?;
            parser.borrow_mut().close()?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::{illumina_data::IlluminaData, read_structure::ReadStructure};
    use super::*;

    struct Stored(&'static str);
    impl IlluminaData for Stored {}
    impl BarcodeData for Stored {
        fn get_barcode(&self) -> Option<&str> {
            Some(self.0)
        }
    }
    impl ProviderData for Stored {
        fn class_name(&self) -> &str {
            "example.Stored"
        }
        fn stored_barcode(&self) -> Option<&dyn BarcodeData> {
            Some(self)
        }
    }

    #[derive(Default)]
    struct Source {
        calls: Vec<&'static str>,
        tile: i32,
        data: Option<Box<dyn ProviderData>>,
        fail: bool,
    }
    impl ProviderParser for Source {
        fn class_name(&self) -> &str {
            "example.Source"
        }
        fn hasNext(&mut self) -> JResult<bool> {
            self.calls.push("has");
            Ok(self.data.is_some())
        }
        fn getTileOfNextCluster(&mut self) -> JResult<i32> {
            self.calls.push("tile");
            Ok(self.tile)
        }
        fn next(&mut self) -> JResult<Option<Box<dyn ProviderData>>> {
            self.calls.push("next");
            self.tile += 1;
            Ok(self.data.take())
        }
        fn seekToTile(&mut self, tile: i32) -> JResult<()> {
            self.calls.push("seek");
            self.tile = tile;
            if self.fail {
                Err(picard("seek failed"))
            } else {
                Ok(())
            }
        }
        fn close(&mut self) -> JResult<()> {
            self.calls.push("close");
            if self.fail {
                Err(picard("close failed"))
            } else {
                Ok(())
            }
        }
    }
    fn new_source() -> Rc<RefCell<Source>> {
        Rc::new(RefCell::new(Source {
            tile: 123,
            data: Some(Box::new(Stored("ATGA"))),
            ..Default::default()
        }))
    }
    fn binding(parser: &Rc<RefCell<Source>>, types: &[IlluminaDataType]) -> ParserBinding<'static> {
        ParserBinding {
            parser: Some(parser.clone()),
            data_types: Some(types.iter().copied().map(Some).collect()),
        }
    }
    fn provider(entries: Vec<ParserBinding<'static>>) -> IlluminaDataProvider<'static> {
        let mapping = OutputMapping::new(Some(&ReadStructure::parse(Some("1T")).unwrap())).unwrap();
        IlluminaDataProvider::new(
            Some(&mapping),
            Some(entries),
            Some(Path::new("data//run/")),
            7,
        )
        .unwrap()
    }

    #[test]
    fn tile_precedes_next_and_empty_type_set_still_consumes_data() {
        let a = new_source();
        let b = new_source();
        let mut p = provider(vec![
            binding(&a, &[]),
            binding(&b, &[IlluminaDataType::Barcodes]),
        ]);
        let row = p.iterator().next().unwrap();
        assert_eq!((row.get_tile(), row.get_lane()), (123, 7));
        assert_eq!(row.get_matched_barcode(), Some("ATGA"));
        assert_eq!(a.borrow().calls, ["has", "tile", "next"]);
        assert_eq!(b.borrow().calls, ["next"]);
        assert!(!p.hasNext().unwrap());
        assert_eq!(
            p.next().unwrap_err().class,
            "java.util.NoSuchElementException"
        );
    }

    #[test]
    fn extra_records_checked_only_after_first_source_ends() {
        let a = new_source();
        let b = new_source();
        let mut p = provider(vec![binding(&a, &[]), binding(&b, &[])]);
        assert!(p.hasNext().unwrap());
        assert!(b.borrow().calls.is_empty());
        a.borrow_mut().data = None;
        assert_eq!(
            p.hasNext().unwrap_err(),
            picard(
                "Unequal length Illumina files in data/run, lane 7. Failing parser: example.Source"
            )
        );
    }

    #[test]
    fn first_failed_cast_stops_later_dispatch_and_consumes_current_record() {
        let a = new_source();
        let b = new_source();
        let mut p = provider(vec![
            binding(&a, &[IlluminaDataType::Position, IlluminaDataType::PF]),
            binding(&b, &[]),
        ]);
        let err = p.next().unwrap_err();
        assert_eq!(err.class, "java.lang.ClassCastException");
        assert!(err.message.unwrap().to_string().contains("PositionalData"));
        assert!(a.borrow().data.is_none());
        assert!(b.borrow().calls.is_empty());
    }

    #[test]
    fn seek_and_close_stop_after_the_first_failure() {
        let a = new_source();
        let b = new_source();
        let c = new_source();
        b.borrow_mut().fail = true;
        let mut p = provider(vec![binding(&a, &[]), binding(&b, &[]), binding(&c, &[])]);
        assert_eq!(
            p.seekToTile(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(p.seekToTile(Some(-1)).unwrap_err(), picard("seek failed"));
        assert_eq!(p.close().unwrap_err(), picard("close failed"));
        for source in [a, b] {
            assert_eq!(source.borrow().calls, ["seek", "close"]);
            assert_eq!(source.borrow().tile, -1);
        }
        assert!(c.borrow().calls.is_empty());
    }

    #[test]
    fn base_rows_are_shared_and_unrequested_quality_stays_absent() {
        let a = new_source();
        let data = BclData::new(Some(&[1])).unwrap();
        let original = data.bases.borrow()[0].clone().unwrap();
        a.borrow_mut().data = Some(Box::new(data));
        let mut p = provider(vec![binding(&a, &[IlluminaDataType::BaseCalls])]);
        let cluster = p.next().unwrap();
        let read = cluster.get_read(0).unwrap().unwrap();
        let row = read.borrow().get_bases().unwrap();
        assert!(std::ptr::eq(original.borrow(), row.borrow()));
        assert!(read.borrow().get_qualities().is_none());
    }
}
