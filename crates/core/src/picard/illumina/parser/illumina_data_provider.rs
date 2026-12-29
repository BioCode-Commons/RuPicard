//! Port of `picard/illumina/parser/IlluminaDataProvider.java` (owner: T33A).
// Copyright (c) 2011 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    barcode_parser::BarcodeRecord,
    base_illumina_data_provider::{BaseIlluminaDataProvider, Provider},
    bcl_data::BclData,
    bcl_parser::BclParser,
    cluster_data::ClusterData,
    filter_parser::FilterRecord,
    illumina_data_type::IlluminaDataType,
    illumina_parser::IlluminaParser,
    multi_tile_bcl_parser::MultiTileBclParser,
    multi_tile_filter_parser::FilterRecord as MultiFilterRecord,
    multi_tile_locs_parser::LocsRecord,
    output_mapping::OutputMapping,
    per_tile_parser::unsupported,
    pos_parser::PosRecord,
};
use crate::helpers::exceptions::{self, Outcome, null};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::throwable::ThrowableRef;
use std::{
    ops::DerefMut,
    path::{Path, PathBuf},
};

/// The `switch` over the data type in `IlluminaDataProvider.next`. Picard
/// casts one record to the interface of each requested type. Here each record
/// knows its own transfer, and the factory binds it only to types it holds.
pub trait ProviderData {
    fn add_to(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        kind: IlluminaDataType,
    ) -> Outcome;
}

impl ProviderData for BclData {
    fn add_to(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        kind: IlluminaDataType,
    ) -> Outcome {
        if kind == IlluminaDataType::QualityScores {
            base.addReadDataQualities(cluster, self);
        } else {
            base.addReadDataBases(cluster, self);
        }
        Ok(())
    }
}

impl ProviderData for FilterRecord {
    fn add_to(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        _kind: IlluminaDataType,
    ) -> Outcome {
        base.addPfData(cluster, self);
        Ok(())
    }
}

impl ProviderData for MultiFilterRecord {
    fn add_to(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        _kind: IlluminaDataType,
    ) -> Outcome {
        base.addPfData(cluster, self);
        Ok(())
    }
}

impl ProviderData for PosRecord {
    fn add_to(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        _kind: IlluminaDataType,
    ) -> Outcome {
        Ok(base.addPositionalData(cluster, self)?)
    }
}

impl ProviderData for LocsRecord {
    fn add_to(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        _kind: IlluminaDataType,
    ) -> Outcome {
        Ok(base.addPositionalData(cluster, self)?)
    }
}

impl ProviderData for BarcodeRecord {
    fn add_to(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        _kind: IlluminaDataType,
    ) -> Outcome {
        base.addBarcodeData(cluster, self)
    }
}

/// The parser of one format, whatever record it produces.
pub trait ProviderParser {
    fn class_name(&self) -> &str;
    fn hasNext(&mut self) -> Outcome<bool>;
    fn getTileOfNextCluster(&mut self) -> Outcome<i32>;
    /// Take the next record, also if `types` is empty, and add its data to the cluster.
    fn next(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        types: &[IlluminaDataType],
    ) -> Outcome;
    fn seekToTile(&mut self, tile: i32) -> Outcome;
    fn close(&mut self) -> Outcome;
}

fn transfer(
    mut record: impl ProviderData,
    base: &BaseIlluminaDataProvider,
    cluster: &mut ClusterData,
    types: &[IlluminaDataType],
) -> Outcome {
    for &kind in types {
        record.add_to(base, cluster, kind)?;
    }
    Ok(())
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
    P::Data: ProviderData,
{
    fn class_name(&self) -> &str {
        self.java_class
    }
    fn hasNext(&mut self) -> Outcome<bool> {
        self.parser.hasNext()
    }
    fn getTileOfNextCluster(&mut self) -> Outcome<i32> {
        self.parser.getTileOfNextCluster()
    }
    fn next(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        types: &[IlluminaDataType],
    ) -> Outcome {
        transfer(self.parser.next()?, base, cluster, types)
    }
    fn seekToTile(&mut self, tile: i32) -> Outcome {
        self.parser.seekToTile(tile)
    }
    fn close(&mut self) -> Outcome {
        self.parser.close();
        Ok(())
    }
}

// The BCL parsers can fail to close. Dispatch to the inherited methods
// explicitly so a missing cycle parser still raises its Java exception.
impl ProviderParser for BclParser {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.BclParser"
    }
    fn hasNext(&mut self) -> Outcome<bool> {
        self.deref_mut().hasNext()
    }
    fn getTileOfNextCluster(&mut self) -> Outcome<i32> {
        self.deref_mut().getTileOfNextCluster()
    }
    fn next(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        types: &[IlluminaDataType],
    ) -> Outcome {
        transfer(BclParser::next(self)?, base, cluster, types)
    }
    fn seekToTile(&mut self, tile: i32) -> Outcome {
        self.deref_mut().seekToTile(tile)
    }
    fn close(&mut self) -> Outcome {
        self.deref_mut().close()
    }
}
impl ProviderParser for MultiTileBclParser {
    fn class_name(&self) -> &str {
        "picard.illumina.parser.MultiTileBclParser"
    }
    fn hasNext(&mut self) -> Outcome<bool> {
        self.deref_mut().hasNext()
    }
    fn getTileOfNextCluster(&mut self) -> Outcome<i32> {
        self.deref_mut().getTileOfNextCluster()
    }
    fn next(
        &mut self,
        base: &BaseIlluminaDataProvider,
        cluster: &mut ClusterData,
        types: &[IlluminaDataType],
    ) -> Outcome {
        transfer(self.deref_mut().next()?, base, cluster, types)
    }
    fn seekToTile(&mut self, tile: i32) -> Outcome {
        self.deref_mut().seekToTile(tile)
    }
    fn close(&mut self) -> Outcome {
        self.deref_mut().close()
    }
}

/// One entry of the Java parser map, with its set in iteration order.
pub struct ParserBinding {
    pub parser: Box<dyn ProviderParser>,
    pub data_types: Vec<IlluminaDataType>,
}

pub struct IlluminaDataProvider {
    pub base: BaseIlluminaDataProvider,
    basecallDirectory: PathBuf,
    entries: Vec<ParserBinding>,
}

fn picard(message: impl Into<String>) -> ThrowableRef {
    exceptions::picard_error(message.into()).into()
}

impl IlluminaDataProvider {
    pub fn new(
        outputMapping: &OutputMapping,
        parsersToDataTypes: Vec<ParserBinding>,
        basecallDirectory: &Path,
        lane: i32,
    ) -> Outcome<Self> {
        let base = BaseIlluminaDataProvider::new(lane, Some(outputMapping))?;
        if parsersToDataTypes.is_empty() {
            return Err(picard(
                "There were 0 parsers passed to IlluminaDataProvider!",
            ));
        }
        Ok(Self {
            base,
            basecallDirectory: IOUtil::filePath(basecallDirectory),
            entries: parsersToDataTypes,
        })
    }

    pub fn remove(&self) -> Outcome {
        Err(unsupported().into())
    }
}

impl Provider for IlluminaDataProvider {
    fn hasNext(&mut self) -> Outcome<bool> {
        if self.entries[0].parser.hasNext()? {
            return Ok(true);
        }
        // Only an exhausted first parser triggers a length comparison.
        for entry in &mut self.entries[1..] {
            if entry.parser.hasNext()? {
                return Err(picard(format!(
                    "Unequal length Illumina files in {}, lane {}. Failing parser: {}",
                    self.basecallDirectory.to_string_lossy(),
                    self.base.lane,
                    entry.parser.class_name()
                )));
            }
        }
        Ok(false)
    }

    fn next(&mut self) -> Outcome<ClusterData> {
        if !self.hasNext()? {
            return Err(exceptions::without_message("java.util.NoSuchElementException").into());
        }
        let mut cluster = ClusterData::from_types(&self.base.outputReadTypes);
        cluster.set_lane(self.base.lane);
        // Capture the tile before next() moves any parser to another tile.
        cluster.set_tile(self.entries[0].parser.getTileOfNextCluster()?);
        for entry in &mut self.entries {
            entry
                .parser
                .next(&self.base, &mut cluster, &entry.data_types)?;
        }
        Ok(cluster)
    }

    fn seekToTile(&mut self, oneBasedTileNumber: Option<i32>) -> Outcome {
        let tile=oneBasedTileNumber.ok_or_else(||null(
            r#"Cannot invoke "java.lang.Integer.intValue()" because "oneBasedTileNumber" is null"#))?;
        for entry in &mut self.entries {
            entry.parser.seekToTile(tile)?;
        }
        Ok(())
    }

    fn close(&mut self) -> Outcome {
        for entry in &mut self.entries {
            entry.parser.close()?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::read_structure::ReadStructure;
    use super::*;
    use std::{cell::RefCell, rc::Rc};

    #[derive(Default)]
    struct State {
        calls: Vec<&'static str>,
        tile: i32,
        records: i32,
        fail: bool,
    }
    /// The test keeps a second handle to look at the calls.
    #[derive(Clone)]
    struct Source(Rc<RefCell<State>>);
    impl Source {
        fn new() -> Self {
            Self(Rc::new(RefCell::new(State {
                tile: 123,
                records: 1,
                ..Default::default()
            })))
        }
        fn log(&self, call: &'static str) -> std::cell::RefMut<'_, State> {
            let mut state = self.0.borrow_mut();
            state.calls.push(call);
            state
        }
    }
    impl ProviderParser for Source {
        fn class_name(&self) -> &str {
            "example.Source"
        }
        fn hasNext(&mut self) -> Outcome<bool> {
            Ok(self.log("has").records > 0)
        }
        fn getTileOfNextCluster(&mut self) -> Outcome<i32> {
            Ok(self.log("tile").tile)
        }
        fn next(
            &mut self,
            _base: &BaseIlluminaDataProvider,
            cluster: &mut ClusterData,
            types: &[IlluminaDataType],
        ) -> Outcome {
            let mut state = self.log("next");
            state.tile += 1;
            state.records -= 1;
            if types.contains(&IlluminaDataType::Barcodes) {
                cluster.set_matched_barcode(Some("ATGA".into()));
            }
            Ok(())
        }
        fn seekToTile(&mut self, tile: i32) -> Outcome {
            let mut state = self.log("seek");
            state.tile = tile;
            if state.fail {
                Err(picard("seek failed"))
            } else {
                Ok(())
            }
        }
        fn close(&mut self) -> Outcome {
            if self.log("close").fail {
                Err(picard("close failed"))
            } else {
                Ok(())
            }
        }
    }
    fn provider(sources: &[(&Source, &[IlluminaDataType])]) -> IlluminaDataProvider {
        let mapping = OutputMapping::new(Some(&ReadStructure::parse(Some("1T")).unwrap())).unwrap();
        let entries = sources
            .iter()
            .map(|(source, types)| ParserBinding {
                parser: Box::new((*source).clone()),
                data_types: types.to_vec(),
            })
            .collect();
        IlluminaDataProvider::new(&mapping, entries, Path::new("data//run/"), 7).unwrap()
    }

    #[test]
    fn tile_precedes_next_and_empty_type_set_still_consumes_data() {
        let (a, b) = (Source::new(), Source::new());
        let mut p = provider(&[(&a, &[]), (&b, &[IlluminaDataType::Barcodes])]);
        let row = p.iterator().next().unwrap();
        assert_eq!((row.get_tile(), row.get_lane()), (123, 7));
        assert_eq!(row.get_matched_barcode(), Some("ATGA"));
        assert_eq!(a.0.borrow().calls, ["has", "tile", "next"]);
        assert_eq!(b.0.borrow().calls, ["next"]);
        assert!(!p.hasNext().unwrap());
        assert_eq!(
            p.next().unwrap_err().class(),
            "java.util.NoSuchElementException"
        );
    }

    #[test]
    fn extra_records_checked_only_after_first_source_ends() {
        let (a, b) = (Source::new(), Source::new());
        let mut p = provider(&[(&a, &[]), (&b, &[])]);
        assert!(p.hasNext().unwrap());
        assert!(b.0.borrow().calls.is_empty());
        a.0.borrow_mut().records = 0;
        assert_eq!(
            p.hasNext().unwrap_err().toString(),
            picard(
                "Unequal length Illumina files in data/run, lane 7. Failing parser: example.Source"
            )
            .toString()
        );
    }

    #[test]
    fn seek_and_close_stop_after_the_first_failure() {
        let (a, b, c) = (Source::new(), Source::new(), Source::new());
        b.0.borrow_mut().fail = true;
        let mut p = provider(&[(&a, &[]), (&b, &[]), (&c, &[])]);
        assert_eq!(
            p.seekToTile(None).unwrap_err().class(),
            "java.lang.NullPointerException"
        );
        assert_eq!(
            p.seekToTile(Some(-1)).unwrap_err().toString(),
            picard("seek failed").toString()
        );
        assert_eq!(
            p.close().unwrap_err().toString(),
            picard("close failed").toString()
        );
        for source in [a, b] {
            assert_eq!(source.0.borrow().calls, ["seek", "close"]);
            assert_eq!(source.0.borrow().tile, -1);
        }
        assert!(c.0.borrow().calls.is_empty());
    }
}
