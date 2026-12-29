//! Port of `picard/metrics/MultiLevelCollector.java` (owner: U-COLLECT).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    per_unit_metric_collector::PerUnitMetricCollector,
    sam_record_and_reference::{RecordRef, ReferenceRef},
};
use crate::helpers::exceptions::{self, Outcome, null, record_error};
use crate::picard::analysis::metric_accumulation_level::MetricAccumulationLevel;
use ruhtsjdk::htsjdk::samtools::{SAMReadGroupRecord, SAMRecord};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{cell::Ref, ops::Deref};
use std::{cell::RefCell, collections::HashMap, rc::Rc};

pub const UNKNOWN: &str = "unknown";
pub type ChildRef<C> = Rc<RefCell<C>>;
pub type Groups<'a> = Option<&'a [Option<SAMReadGroupRecord>]>;
type Child<C> = Option<ChildRef<C>>;
type Report<F> =
    <<F as CollectorFactory>::Child as PerUnitMetricCollector<<F as CollectorFactory>::Arg>>::File;

fn missing_group(getter: &str) -> JavaException {
    null(format!(
        r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.{getter}()" because "rg" is null"#
    ))
}
fn missing_child(method: &str, all: bool) -> JavaException {
    let variable = if all {
        "this.this$0.allReadCollector"
    } else {
        "collector"
    };
    null(format!(
        r#"Cannot invoke "picard.metrics.PerUnitMetricCollector.{method}" because "{variable}" is null"#
    ))
}
fn not_setup() -> JavaException {
    null(
        r#"Cannot invoke "java.util.List.iterator()" because "this.outputOrderedDistributors" is null"#,
    )
}

/// The overridable construction methods of MultiLevelCollector. A concrete tool
/// can supply the child type and the record transformation independently of
/// the choice of the unit. Returning None is distinct from throwing an exception.
pub trait CollectorFactory {
    type Arg;
    type Child: PerUnitMetricCollector<Self::Arg>;
    fn makeArg(
        &mut self,
        record: Option<RecordRef>,
        reference: Option<ReferenceRef>,
    ) -> Outcome<Self::Arg>;
    fn makeChildCollector(
        &mut self,
        sample: Option<&str>,
        library: Option<&str>,
        read_group: Option<&str>,
    ) -> Outcome<Child<Self::Child>>;
    fn makeAllReadCollector(&mut self) -> Outcome<Child<Self::Child>> {
        self.makeChildCollector(None, None, None)
    }
    fn makeSampleCollector(
        &mut self,
        rg: Option<&SAMReadGroupRecord>,
    ) -> Outcome<Child<Self::Child>> {
        let rg = rg.ok_or_else(|| missing_group("getSample"))?;
        self.makeChildCollector(rg.getSample(), None, None)
    }
    fn makeLibraryCollector(
        &mut self,
        rg: Option<&SAMReadGroupRecord>,
    ) -> Outcome<Child<Self::Child>> {
        let rg = rg.ok_or_else(|| missing_group("getSample"))?;
        self.makeChildCollector(rg.getSample(), rg.getLibrary(), None)
    }
    fn makeReadGroupCollector(
        &mut self,
        rg: Option<&SAMReadGroupRecord>,
    ) -> Outcome<Child<Self::Child>> {
        let rg = rg.ok_or_else(|| missing_group("getSample"))?;
        self.makeChildCollector(rg.getSample(), rg.getLibrary(), rg.getPlatformUnit())
    }
}

/// Equivalent to a LinkedHashMap with a nullable key and nullable values.
/// The hash table is lookup-only. Output follows first insertion order, even
/// when the previously stored value for "unknown" was null and is replaced.
struct Entries<C> {
    positions: HashMap<String, usize>,
    null_key: Option<usize>,
    ordered: Vec<Child<C>>,
}
impl<C> Entries<C> {
    fn empty() -> Self {
        Self {
            positions: HashMap::new(),
            null_key: None,
            ordered: Vec::new(),
        }
    }
    fn index(&self, key: Option<&str>) -> Option<usize> {
        match key {
            Some(k) => self.positions.get(k).copied(),
            None => self.null_key,
        }
    }
    fn put(&mut self, key: Option<&str>, child: Child<C>) {
        if let Some(i) = self.index(key) {
            self.ordered[i] = child;
            return;
        }
        let i = self.ordered.len();
        match key {
            Some(k) => {
                self.positions.insert(k.to_owned(), i);
            }
            None => self.null_key = Some(i),
        }
        self.ordered.push(child);
    }
}

trait Distributor<F: CollectorFactory> {
    fn entries(&mut self) -> &mut Entries<F::Child>;
    fn getKey(rg: Option<&SAMReadGroupRecord>) -> Outcome<Option<&str>>
    where
        Self: Sized;
    fn makeCollector(factory: &mut F, rg: Option<&SAMReadGroupRecord>) -> Outcome<Child<F::Child>>
    where
        Self: Sized;
    fn makeUnknownCollector(factory: &mut F) -> Outcome<Child<F::Child>>
    where
        Self: Sized;

    fn new(
        build: fn(Entries<F::Child>) -> Self,
        factory: &mut F,
        groups: Groups<'_>,
    ) -> Outcome<Self>
    where
        Self: Sized,
    {
        let mut result = build(Entries::empty());
        let groups = groups.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.iterator()" because "rgRecs" is null"#)
        })?;
        for rg in groups {
            let key = Self::getKey(rg.as_ref())?;
            if result.entries().index(key).is_none() {
                let value = Self::makeCollector(factory, rg.as_ref())?;
                result.entries().put(key, value);
            }
        }
        Ok(result)
    }
    fn finish(&mut self) -> Outcome<()> {
        for child in &self.entries().ordered {
            child
                .as_ref()
                .ok_or_else(|| missing_child("finish()", false))?
                .borrow_mut()
                .finish()?;
        }
        Ok(())
    }
    /// `feed` passes the record to the collector of its group. A borrow of the group ends before.
    fn acceptRecord<G: Deref<Target = SAMReadGroupRecord>>(
        &mut self,
        factory: &mut F,
        rg: Option<G>,
        feed: impl FnOnce(&mut F::Child) -> Outcome<()>,
    ) -> Outcome<()>
    where
        Self: Sized,
    {
        let key = if rg.is_some() {
            Self::getKey(rg.as_deref())?.unwrap_or(UNKNOWN)
        } else {
            UNKNOWN
        };
        let entry = self.entries();
        let known = entry
            .index(Some(key))
            .and_then(|i| entry.ordered[i].as_ref());
        let child = if let Some(child) = known {
            drop(rg);
            child
        } else {
            if key != UNKNOWN {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("Could not find collector for {key}"),
                )
                .into());
            }
            drop(rg);
            let created = Self::makeUnknownCollector(factory)?;
            entry.put(Some(UNKNOWN), created);
            let i = entry.positions[UNKNOWN];
            entry.ordered[i]
                .as_ref()
                .ok_or_else(|| missing_child("acceptRecord(Object)", false))?
        };
        feed(&mut child.borrow_mut())
    }
    fn addToFile(&mut self, mut file: Option<&mut Report<F>>) -> Outcome<()> {
        for child in &self.entries().ordered {
            child
                .as_ref()
                .ok_or_else(|| {
                    missing_child(
                        "addMetricsToFile(htsjdk.samtools.metrics.MetricsFile)",
                        false,
                    )
                })?
                .borrow_mut()
                .addMetricsToFile(file.as_deref_mut())?;
        }
        Ok(())
    }
}

struct AllReadsDistributor<C>(Entries<C>);
impl<C> AllReadsDistributor<C> {
    fn new<F: CollectorFactory<Child = C>>(factory: &mut F, _groups: Groups<'_>) -> Outcome<Self> {
        let mut result = <Self as Distributor<F>>::new(Self, factory, Some(&[]))?;
        let child = <Self as Distributor<F>>::makeCollector(factory, None)?;
        result.0.ordered.push(child);
        Ok(result)
    }
}
impl<F: CollectorFactory> Distributor<F> for AllReadsDistributor<F::Child> {
    fn entries(&mut self) -> &mut Entries<F::Child> {
        &mut self.0
    }
    fn getKey(_rg: Option<&SAMReadGroupRecord>) -> Outcome<Option<&str>> {
        Ok(None)
    }
    fn acceptRecord<G: Deref<Target = SAMReadGroupRecord>>(
        &mut self,
        _factory: &mut F,
        rg: Option<G>,
        feed: impl FnOnce(&mut F::Child) -> Outcome<()>,
    ) -> Outcome<()> {
        drop(rg);
        let child = self.0.ordered[0]
            .as_ref()
            .ok_or_else(|| missing_child("acceptRecord(Object)", true))?;
        feed(&mut child.borrow_mut())
    }
    fn makeCollector(
        factory: &mut F,
        _rg: Option<&SAMReadGroupRecord>,
    ) -> Outcome<Child<F::Child>> {
        factory.makeAllReadCollector()
    }
    fn makeUnknownCollector(_factory: &mut F) -> Outcome<Child<F::Child>> {
        Err(exceptions::error(
            "java.lang.UnsupportedOperationException",
            "Should not happen",
        )
        .into())
    }
    fn finish(&mut self) -> Outcome<()> {
        self.0.ordered[0]
            .as_ref()
            .ok_or_else(|| missing_child("finish()", true))?
            .borrow_mut()
            .finish()
    }
    fn addToFile(&mut self, file: Option<&mut Report<F>>) -> Outcome<()> {
        self.0.ordered[0]
            .as_ref()
            .ok_or_else(|| {
                missing_child(
                    "addMetricsToFile(htsjdk.samtools.metrics.MetricsFile)",
                    true,
                )
            })?
            .borrow_mut()
            .addMetricsToFile(file)
    }
}

struct SampleDistributor<C>(Entries<C>);
impl<C> SampleDistributor<C> {
    fn new<F: CollectorFactory<Child = C>>(factory: &mut F, groups: Groups<'_>) -> Outcome<Self> {
        <Self as Distributor<F>>::new(Self, factory, groups)
    }
}
impl<F: CollectorFactory> Distributor<F> for SampleDistributor<F::Child> {
    fn entries(&mut self) -> &mut Entries<F::Child> {
        &mut self.0
    }
    fn getKey(rg: Option<&SAMReadGroupRecord>) -> Outcome<Option<&str>> {
        Ok(rg.ok_or_else(|| missing_group("getSample"))?.getSample())
    }
    fn makeCollector(factory: &mut F, rg: Option<&SAMReadGroupRecord>) -> Outcome<Child<F::Child>> {
        factory.makeSampleCollector(rg)
    }
    fn makeUnknownCollector(factory: &mut F) -> Outcome<Child<F::Child>> {
        factory.makeChildCollector(Some(UNKNOWN), None, None)
    }
}

struct LibraryDistributor<C>(Entries<C>);
impl<C> LibraryDistributor<C> {
    fn new<F: CollectorFactory<Child = C>>(factory: &mut F, groups: Groups<'_>) -> Outcome<Self> {
        <Self as Distributor<F>>::new(Self, factory, groups)
    }
}
impl<F: CollectorFactory> Distributor<F> for LibraryDistributor<F::Child> {
    fn entries(&mut self) -> &mut Entries<F::Child> {
        &mut self.0
    }
    fn getKey(rg: Option<&SAMReadGroupRecord>) -> Outcome<Option<&str>> {
        Ok(rg.ok_or_else(|| missing_group("getLibrary"))?.getLibrary())
    }
    fn makeCollector(factory: &mut F, rg: Option<&SAMReadGroupRecord>) -> Outcome<Child<F::Child>> {
        factory.makeLibraryCollector(rg)
    }
    fn makeUnknownCollector(factory: &mut F) -> Outcome<Child<F::Child>> {
        factory.makeChildCollector(Some(UNKNOWN), Some(UNKNOWN), None)
    }
}

struct ReadGroupCollector<C>(Entries<C>);
impl<C> ReadGroupCollector<C> {
    fn new<F: CollectorFactory<Child = C>>(factory: &mut F, groups: Groups<'_>) -> Outcome<Self> {
        <Self as Distributor<F>>::new(Self, factory, groups)
    }
}
impl<F: CollectorFactory> Distributor<F> for ReadGroupCollector<F::Child> {
    fn entries(&mut self) -> &mut Entries<F::Child> {
        &mut self.0
    }
    fn getKey(rg: Option<&SAMReadGroupRecord>) -> Outcome<Option<&str>> {
        Ok(rg
            .ok_or_else(|| missing_group("getPlatformUnit"))?
            .getPlatformUnit())
    }
    fn makeCollector(factory: &mut F, rg: Option<&SAMReadGroupRecord>) -> Outcome<Child<F::Child>> {
        factory.makeReadGroupCollector(rg)
    }
    fn makeUnknownCollector(factory: &mut F) -> Outcome<Child<F::Child>> {
        factory.makeChildCollector(Some(UNKNOWN), Some(UNKNOWN), Some(UNKNOWN))
    }
}

enum Route<C> {
    All(AllReadsDistributor<C>),
    Sample(SampleDistributor<C>),
    Library(LibraryDistributor<C>),
    ReadGroup(ReadGroupCollector<C>),
}

impl<C> Route<C> {
    fn distributor<F: CollectorFactory<Child = C>>(&mut self) -> &mut dyn Distributor<F> {
        match self {
            Self::All(x) => x,
            Self::Sample(x) => x,
            Self::Library(x) => x,
            Self::ReadGroup(x) => x,
        }
    }
    fn accept<F: CollectorFactory<Child = C>>(
        &mut self,
        factory: &mut F,
        rg: Option<impl Deref<Target = SAMReadGroupRecord>>,
        feed: impl FnOnce(&mut C) -> Outcome<()>,
    ) -> Outcome<()> {
        match self {
            Self::All(x) => x.acceptRecord(factory, rg, feed),
            Self::Sample(x) => x.acceptRecord(factory, rg, feed),
            Self::Library(x) => x.acceptRecord(factory, rg, feed),
            Self::ReadGroup(x) => x.acceptRecord(factory, rg, feed),
        }
    }
}

pub struct MultiLevelCollector<F: CollectorFactory> {
    pub factory: F,
    all: Child<F::Child>,
    ordered: Option<Vec<Route<F::Child>>>,
}
impl<F: CollectorFactory> MultiLevelCollector<F> {
    pub const UNKNOWN: &'static str = UNKNOWN;
    pub fn new(factory: F) -> Self {
        Self {
            factory,
            all: None,
            ordered: None,
        }
    }

    /// Install each level only once its constructor succeeds. A failed setup
    /// leaves the completed prefix active. Java does not clear allReadCollector
    /// when a later level set omits ALL_READS.
    pub fn setup(
        &mut self,
        levels: Option<&[MetricAccumulationLevel]>,
        groups: Groups<'_>,
    ) -> Outcome<()> {
        let routes = self.ordered.insert(Vec::with_capacity(4));
        let levels=levels.ok_or_else(||null(r#"Cannot invoke "java.util.Set.contains(Object)" because "accumulationLevels" is null"#))?;
        use MetricAccumulationLevel::*;
        if levels.contains(&ALL_READS) {
            let d = AllReadsDistributor::new(&mut self.factory, groups)?;
            self.all = d.0.ordered[0].clone();
            routes.push(Route::All(d));
        }
        if levels.contains(&SAMPLE) {
            routes.push(Route::Sample(SampleDistributor::new(
                &mut self.factory,
                groups,
            )?));
        }
        if levels.contains(&LIBRARY) {
            routes.push(Route::Library(LibraryDistributor::new(
                &mut self.factory,
                groups,
            )?));
        }
        if levels.contains(&READ_GROUP) {
            routes.push(Route::ReadGroup(ReadGroupCollector::new(
                &mut self.factory,
                groups,
            )?));
        }
        Ok(())
    }

    pub fn acceptRecord(
        &mut self,
        record: Option<RecordRef>,
        reference: Option<ReferenceRef>,
    ) -> Outcome<()> {
        let args = self.factory.makeArg(record.clone(), reference)?;
        for route in self.ordered.as_mut().ok_or_else(not_setup)? {
            // Re-read the group for every active level, even for ALL_READS.
            // Drop the SAM borrow before a callback can mutate this record.
            let rec=record.as_ref().ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.SAMRecord.getReadGroup()" because "record" is null"#))?;
            let mut failed = None;
            let group = Ref::filter_map(rec.borrow(), |read| match read.getReadGroup() {
                Ok(group) => group,
                Err(e) => {
                    failed = Some(e);
                    None
                }
            })
            .ok();
            if let Some(e) = failed {
                return Err(JavaException {
                    class: e.className(),
                    message: e.getMessageOrNull().map(Into::into),
                }
                .into());
            }
            route.accept(&mut self.factory, group, |child| child.acceptRecord(&args))?;
        }
        Ok(())
    }

    // Equivalence: EQP-BORROWED-LEVELS
    /// `acceptRecord` for a record that the callee neither keeps nor changes. It needs no copy and
    /// no `makeArg`: `feed` passes the record to the collector of each active level. The group is
    /// the same for all of them. Java asks for it each time, but only the first time can fail.
    pub(crate) fn accept_borrowed(
        &mut self,
        record: &SAMRecord,
        feed: impl FnMut(&mut F::Child) -> Outcome<()>,
    ) -> Outcome<()> {
        let routes = self.ordered.as_mut().ok_or_else(not_setup)?;
        if routes.is_empty() {
            return Ok(());
        }
        let group = record.getReadGroup().map_err(record_error)?;
        self.accept_group(group, feed)
    }

    // Equivalence: EQP-BORROWED-LEVELS, EQP-METRIC-BATCHES
    pub(crate) fn accept_group(
        &mut self,
        group: Option<&SAMReadGroupRecord>,
        mut feed: impl FnMut(&mut F::Child) -> Outcome<()>,
    ) -> Outcome<()> {
        let routes = self.ordered.as_mut().ok_or_else(not_setup)?;
        for route in routes {
            route.accept(&mut self.factory, group, &mut feed)?;
        }
        Ok(())
    }

    pub fn finish(&mut self) -> Outcome<()> {
        for route in self.ordered.as_mut().ok_or_else(not_setup)? {
            route.distributor::<F>().finish()?;
        }
        Ok(())
    }

    pub fn getAllReadsCollector(&self) -> Child<F::Child> {
        self.all.clone()
    }

    pub fn addAllLevelsToFile(&mut self, mut file: Option<&mut Report<F>>) -> Outcome<()> {
        for route in self.ordered.as_mut().ok_or_else(not_setup)? {
            route.distributor::<F>().addToFile(file.as_deref_mut())?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::super::sam_record_and_reference_multi_level_collector::SAMRecordAndReferenceMultiLevelCollector;
    use super::super::sam_record_multi_level_collector::SAMRecordMultiLevelCollector;
    use super::MetricAccumulationLevel::*;
    use super::*;
    use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMTagValue};
    use std::sync::Arc;
    #[derive(Default)]
    struct Factory {
        args: usize,
        creations: Vec<String>,
        return_null: bool,
    }
    #[derive(Default)]
    struct Unit {
        label: String,
        count: usize,
        finishes: usize,
        switch_to: Option<String>,
    }
    impl PerUnitMetricCollector<Option<RecordRef>> for Unit {
        type File = Vec<(String, usize)>;
        fn acceptRecord(&mut self, rec: &Option<RecordRef>) -> Outcome<()> {
            self.count += 1;
            if let Some(rec) = rec {
                let mut rec = rec.borrow_mut();
                if let Some(id) = self.switch_to.take() {
                    rec.setAttribute("RG", Some(SAMTagValue::String(id)))
                        .unwrap();
                }
            }
            Ok(())
        }
        fn finish(&mut self) -> Outcome<()> {
            self.finishes += 1;
            Ok(())
        }
        fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> Outcome<()> {
            if let Some(file) = file {
                file.push((self.label.clone(), self.count));
            }
            Ok(())
        }
    }
    impl CollectorFactory for Factory {
        type Arg = Option<RecordRef>;
        type Child = Unit;
        fn makeArg(
            &mut self,
            record: Option<RecordRef>,
            reference: Option<ReferenceRef>,
        ) -> Outcome<Self::Arg> {
            self.args += 1;
            Ok(SAMRecordMultiLevelCollector::makeArg(record, reference))
        }
        fn makeChildCollector(
            &mut self,
            s: Option<&str>,
            l: Option<&str>,
            r: Option<&str>,
        ) -> Outcome<Child<Unit>> {
            let key = [s, l, r]
                .into_iter()
                .flatten()
                .collect::<Vec<_>>()
                .join("/");
            self.creations.push(key.clone());
            Ok((!self.return_null).then(|| {
                Rc::new(RefCell::new(Unit {
                    label: key,
                    ..Unit::default()
                }))
            }))
        }
    }
    fn group(id: &str, s: &str, l: &str, u: &str) -> SAMReadGroupRecord {
        let mut group = SAMReadGroupRecord::new(id);
        group.setSample(Some(s));
        group.setLibrary(Some(l));
        group.setPlatformUnit(Some(u));
        group
    }
    fn read(groups: &[Option<SAMReadGroupRecord>], id: &str) -> RecordRef {
        let mut header = SAMFileHeader::new();
        for g in groups.iter().flatten() {
            header.addReadGroup(g.clone()).unwrap();
        }
        let mut r = SAMRecord::new(Arc::new(header));
        r.setAttribute("RG", Some(SAMTagValue::String(id.into())))
            .unwrap();
        Rc::new(RefCell::new(r))
    }
    #[test]
    fn metric_batch_routes_interleaved_libraries_separately() {
        use crate::helpers::metric_batches::{Groups, tests::with_batch};
        use crate::picard::cmdline::command_line_program::NativeResult;
        with_batch("two-libraries", None, |reads, groups| {
            let mut levels = MultiLevelCollector::new(Factory::default());
            levels.setup(Some(&[LIBRARY]), Some(groups)).unwrap();
            let mut counts = Groups::new();
            let batch = reads.take_batch(0, 6).unwrap();
            assert_eq!(batch.count(), 6);
            batch
                .visit(|r| -> NativeResult<()> {
                    *counts.for_read(r, || 0usize)? += 1;
                    Ok(())
                })
                .0
                .unwrap();
            for (group, count) in counts.rows {
                levels
                    .accept_group(group.as_ref(), |unit| {
                        unit.count += count;
                        Ok(())
                    })
                    .unwrap();
            }
            let mut rows = Vec::new();
            levels.addAllLevelsToFile(Some(&mut rows)).unwrap();
            assert_eq!(
                rows,
                [("sample/x".to_owned(), 4), ("sample/y".to_owned(), 2)]
            );
        });
    }
    #[test]
    fn setup_order_key_choice_and_callback_mutation() {
        let groups = [
            Some(group("a", "A", "same", "lane1")),
            Some(group("b", "B", "same", "lane2")),
        ];
        let mut m = MultiLevelCollector::new(Factory::default());
        m.setup(
            Some(&[READ_GROUP, SAMPLE, LIBRARY, ALL_READS, SAMPLE]),
            Some(&groups),
        )
        .unwrap();
        assert_eq!(
            m.factory.creations,
            ["", "A", "B", "A/same", "A/same/lane1", "B/same/lane2"]
        );
        let all = m.getAllReadsCollector().unwrap();
        all.borrow_mut().switch_to = Some("b".into());
        let r = read(&groups, "a");
        let pair = SAMRecordAndReferenceMultiLevelCollector::makeArg(Some(r.clone()), None);
        assert!(Rc::ptr_eq(&r, &pair.getSamRecord().unwrap()));
        m.acceptRecord(Some(r), None).unwrap();
        let mut out = vec![];
        m.addAllLevelsToFile(Some(&mut out)).unwrap();
        assert_eq!(
            out.iter().map(|x| x.1).collect::<Vec<_>>(),
            [1, 0, 1, 1, 0, 1]
        );
        assert_eq!(m.factory.args, 1);
        m.finish().unwrap();
        m.finish().unwrap();
        assert_eq!(all.borrow().finishes, 2);
        m.setup(Some(&[LIBRARY]), Some(&[])).unwrap();
        assert!(Rc::ptr_eq(&all, &m.getAllReadsCollector().unwrap()));
        m.finish().unwrap();
        assert_eq!(all.borrow().finishes, 2);
    }
    #[test]
    fn null_group_key_and_unknown_are_distinct() {
        let groups = [
            Some(SAMReadGroupRecord::new("n")),
            Some(SAMReadGroupRecord::new("m")),
        ];
        let mut m = MultiLevelCollector::new(Factory::default());
        m.setup(Some(&[SAMPLE, LIBRARY, READ_GROUP]), Some(&groups))
            .unwrap();
        for id in ["n", "missing"] {
            m.acceptRecord(Some(read(&groups, id)), None).unwrap();
        }
        assert_eq!(
            m.factory.creations,
            [
                "",
                "",
                "",
                "unknown",
                "unknown/unknown",
                "unknown/unknown/unknown"
            ]
        );
        let mut out = vec![];
        m.addAllLevelsToFile(Some(&mut out)).unwrap();
        assert_eq!(
            out.iter().map(|x| x.1).collect::<Vec<_>>(),
            [0, 2, 0, 2, 0, 2]
        );
    }
    #[test]
    fn missing_configuration_and_partial_setup() {
        let mut m = MultiLevelCollector::new(Factory::default());
        let first = m.acceptRecord(None, None).unwrap_err();
        assert_eq!(first.class(), "java.lang.NullPointerException");
        assert_eq!(m.factory.args, 1);
        assert!(m.setup(None, None).is_err());
        m.acceptRecord(None, None).unwrap();
        assert!(m.setup(Some(&[SAMPLE, ALL_READS]), Some(&[None])).is_err());
        let all = m.getAllReadsCollector().unwrap();
        m.acceptRecord(Some(read(&[], "none")), None).unwrap();
        assert_eq!(all.borrow().count, 1);
        assert!(m.acceptRecord(None, None).is_err());
    }
    #[test]
    fn null_child_and_unknown_replacement_preserve_positions() {
        let groups = [
            Some(group("a", "unknown", "l", "u")),
            Some(group("b", "other", "l", "u")),
        ];
        let mut m = MultiLevelCollector::new(Factory {
            return_null: true,
            ..Factory::default()
        });
        m.setup(Some(&[SAMPLE]), Some(&groups)).unwrap();
        let e = m.acceptRecord(Some(read(&groups, "b")), None).unwrap_err();
        assert_eq!(e.class(), "picard.PicardException");
        assert!(m.acceptRecord(Some(read(&groups, "a")), None).is_err());
        m.factory.return_null = false;
        m.acceptRecord(Some(read(&groups, "a")), None).unwrap();
        let mut out = vec![];
        assert!(m.addAllLevelsToFile(Some(&mut out)).is_err());
        assert_eq!(out, [("unknown".to_owned(), 1)]);
    }

    /// Notes the records that it hears of, and sometimes fails.
    struct Listener {
        label: String,
        heard: Vec<String>,
        fails_at: usize,
    }
    impl Listener {
        fn hear(&mut self, record: &SAMRecord) -> Outcome<()> {
            let name = record
                .tryGetReadName()
                .unwrap()
                .unwrap_or("null")
                .to_owned();
            self.heard.push(name);
            if self.heard.len() == self.fails_at {
                return Err(null(&self.label).into());
            }
            Ok(())
        }
    }
    impl PerUnitMetricCollector<Option<RecordRef>> for Listener {
        type File = Vec<(String, Vec<String>)>;
        fn acceptRecord(&mut self, record: &Option<RecordRef>) -> Outcome<()> {
            self.hear(&record.as_ref().unwrap().borrow())
        }
        fn finish(&mut self) -> Outcome<()> {
            Ok(())
        }
        fn addMetricsToFile(&mut self, file: Option<&mut Self::File>) -> Outcome<()> {
            file.unwrap().push((self.label.clone(), self.heard.clone()));
            Ok(())
        }
    }
    struct Listeners {
        random: Random,
        made: Vec<String>,
    }
    impl CollectorFactory for Listeners {
        type Arg = Option<RecordRef>;
        type Child = Listener;
        fn makeArg(
            &mut self,
            record: Option<RecordRef>,
            reference: Option<ReferenceRef>,
        ) -> Outcome<Self::Arg> {
            Ok(SAMRecordMultiLevelCollector::makeArg(record, reference))
        }
        fn makeChildCollector(
            &mut self,
            sample: Option<&str>,
            library: Option<&str>,
            read_group: Option<&str>,
        ) -> Outcome<Child<Listener>> {
            let label = format!("{sample:?}/{library:?}/{read_group:?}");
            self.made.push(label.clone());
            Ok(match self.random.below(16) {
                0 => return Err(null("no collector").into()),
                1 => None,
                n => Some(Rc::new(RefCell::new(Listener {
                    label,
                    heard: Vec::new(),
                    fails_at: if n < 4 { 3 } else { 0 },
                }))),
            })
        }
    }

    /// SplitMix64
    #[derive(Clone)]
    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }
        fn pick<T: Copy>(&mut self, values: &[T]) -> T {
            values[self.below(values.len())]
        }
    }

    #[test]
    fn a_borrowed_record_reaches_the_same_collectors() {
        let mut random = Random(1);
        // A collector is missing, the group is no text, there is no collector, a unit fails.
        let mut failures = [0; 4];
        let (mut accepted, mut unknown) = (0, 0);
        for round in 0..2000 {
            let groups: Vec<_> = (0..random.below(5))
                .map(|i| {
                    let mut group = SAMReadGroupRecord::new(format!("g{i}"));
                    let names = [None, Some("A"), Some("B"), Some("C"), Some(UNKNOWN)];
                    group.setSample(random.pick(&names));
                    group.setLibrary(random.pick(&names));
                    group.setPlatformUnit(random.pick(&names));
                    group
                })
                .collect();
            let mut header = SAMFileHeader::new();
            for group in &groups {
                header.addReadGroup(group.clone()).unwrap();
            }
            let header = Arc::new(header);
            // Sometimes the collector does not know all groups of the records.
            let known = groups.len() - usize::from(random.below(8) == 0 && !groups.is_empty());
            let mut given: Vec<_> = groups[..known].iter().cloned().map(Some).collect();
            if random.below(30) == 0 {
                given.push(None);
            }
            let levels = [ALL_READS, SAMPLE, LIBRARY, READ_GROUP];
            let levels: Vec<_> = levels.into_iter().filter(|_| random.below(3) > 0).collect();
            let seed = random.below(1 << 30) as u64;
            let mut pair = [(); 2].map(|()| {
                let mut collector = MultiLevelCollector::new(Listeners {
                    random: Random(seed),
                    made: Vec::new(),
                });
                if !seed.is_multiple_of(50) {
                    // A level that cannot be set up is missing, and those after it.
                    let _ = collector.setup(Some(&levels), Some(&given));
                }
                collector
            });
            for i in 0..12 {
                let mut record = SAMRecord::new(header.clone());
                record.setReadName(format!("r{i}").as_str());
                let group = match random.below(8) {
                    0 => None,
                    1 => Some(SAMTagValue::String("missing".into())),
                    2 if random.below(4) == 0 => Some(SAMTagValue::Integer(1)),
                    _ => Some(SAMTagValue::String(format!("g{}", random.below(5)))),
                };
                record.setAttribute("RG", group).unwrap();
                let [plain, borrowed] = &mut pair;
                let expected =
                    plain.acceptRecord(Some(Rc::new(RefCell::new(record.clone()))), None);
                let found = borrowed.accept_borrowed(&record, |unit| unit.hear(&record));
                let what = format!("round {round}, record {i}, {levels:?}");
                let [found, expected] =
                    [found, expected].map(|r| r.map_err(|e| (e.class(), e.getMessage())));
                assert_eq!(found, expected, "{what}");
                let [heard, all] = [borrowed, plain].map(|collector| {
                    let mut file = Vec::new();
                    let result = collector.addAllLevelsToFile(Some(&mut file));
                    let made = collector.factory.made.clone();
                    (result.map_err(|e| (e.class(), e.getMessage())), file, made)
                });
                assert_eq!(heard, all, "{what}");
                match found {
                    Ok(()) => accepted += 1,
                    Err((class, message)) => {
                        let message = message.map(|text| text.to_string()).unwrap_or_default();
                        let kinds = [
                            class == "picard.PicardException",
                            class == "java.lang.ClassCastException",
                            message.starts_with("Cannot invoke"),
                            message.contains('/'),
                        ];
                        for (count, is_kind) in failures.iter_mut().zip(kinds) {
                            *count += usize::from(is_kind);
                        }
                    }
                }
                unknown += usize::from(all.2.last().is_some_and(|made| made.contains(UNKNOWN)));
            }
        }
        assert!(accepted > 1000 && unknown > 1000, "{accepted} {unknown}");
        assert!(failures.iter().all(|&n| n > 50), "{failures:?}");
    }
}
