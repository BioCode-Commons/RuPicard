//! Library names are ordered by Java UTF-16 code units. Numeric IDs are assigned on first use.
use crate::picard::sam::duplication_metrics_factory::{
    DuplicationMetricsFactory as Factory, Metrics,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMReadGroupRecord, SAMRecord, SAMRecordError, util::Histogram,
};
use std::collections::{BTreeMap, HashMap};
use std::{
    cell::{RefCell, RefMut},
    rc::Rc,
};

const UNKNOWN: &str = "Unknown Library";
#[derive(Debug, Clone, Eq, PartialEq)]
pub struct LibraryName(pub String);
impl Ord for LibraryName {
    fn cmp(&self, rhs: &Self) -> std::cmp::Ordering {
        self.0.encode_utf16().cmp(rhs.0.encode_utf16())
    }
}
impl PartialOrd for LibraryName {
    fn partial_cmp(&self, rhs: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(rhs))
    }
}

pub struct LibraryIdGenerator {
    pub(crate) header: SAMFileHeader,
    pub(crate) ids: HashMap<String, i16>,
    next_id: i16,
    pub(crate) metrics: BTreeMap<LibraryName, Rc<RefCell<Metrics>>>,
    pub(crate) optical: Histogram<i16>,
    pub(crate) sets: Rc<RefCell<Histogram<f64>>>,
    pub(crate) non_optical_sets: Rc<RefCell<Histogram<f64>>>,
    pub(crate) optical_sets: Rc<RefCell<Histogram<f64>>>,
}
#[allow(non_snake_case)]
impl LibraryIdGenerator {
    pub fn new(header: &SAMFileHeader) -> Self {
        Self::withFlowMetrics(header, false)
    }
    pub fn withFlowMetrics(header: &SAMFileHeader, flow: bool) -> Self {
        let mut result = Self {
            header: SAMFileHeader::new(),
            ids: HashMap::new(),
            next_id: 1,
            metrics: BTreeMap::new(),
            optical: Histogram::new(),
            sets: Rc::new(RefCell::new(Histogram::withLabels("set_size", "all_sets"))),
            non_optical_sets: Rc::new(RefCell::new(Histogram::withLabels(
                "set_size",
                "non_optical_sets",
            ))),
            optical_sets: Rc::new(RefCell::new(Histogram::withLabels(
                "set_size",
                "optical_sets",
            ))),
        };
        // Keep the read groups from the supplied header, including libraries with zero reads.
        result
            .header
            .setReadGroups(header.getReadGroups().iter().cloned());
        for group in header.getReadGroups() {
            result.row(Self::getReadGroupLibraryName(group), flow);
        }
        result
    }
    pub fn getLibraryIdsMap(&mut self) -> &mut HashMap<String, i16> {
        &mut self.ids
    }
    pub fn getMetricsByLibraryMap(&mut self) -> &mut BTreeMap<LibraryName, Rc<RefCell<Metrics>>> {
        &mut self.metrics
    }
    pub fn getOpticalDuplicatesByLibraryIdMap(&mut self) -> &mut Histogram<i16> {
        &mut self.optical
    }
    pub fn getDuplicateCountHist(&mut self) -> RefMut<'_, Histogram<f64>> {
        self.sets.borrow_mut()
    }
    pub fn getNonOpticalDuplicateCountHist(&mut self) -> RefMut<'_, Histogram<f64>> {
        self.non_optical_sets.borrow_mut()
    }
    pub fn getOpticalDuplicateCountHist(&mut self) -> RefMut<'_, Histogram<f64>> {
        self.optical_sets.borrow_mut()
    }
    pub fn getReadGroupLibraryName(group: &SAMReadGroupRecord) -> &str {
        group.getLibrary().unwrap_or(UNKNOWN)
    }
    pub fn getLibraryName<'a>(
        header: &'a SAMFileHeader,
        rec: &SAMRecord,
    ) -> Result<&'a str, SAMRecordError> {
        Ok(rec
            .getStringAttribute("RG")?
            .and_then(|id| header.getReadGroup(id))
            .map_or(UNKNOWN, Self::getReadGroupLibraryName))
    }
    pub fn getLibraryId(&mut self, rec: &SAMRecord) -> Result<i16, SAMRecordError> {
        let name = Self::getLibraryName(&self.header, rec)?;
        if let Some(&id) = self.ids.get(name) {
            return Ok(id);
        }
        let id = self.next_id;
        self.next_id = id.wrapping_add(1);
        self.ids.insert(name.to_owned(), id);
        Ok(id)
    }
    pub fn getMetricsByLibrary(&mut self, name: &str) -> Option<RefMut<'_, Metrics>> {
        self.metrics
            .get(&LibraryName(name.to_owned()))
            .map(|v| v.borrow_mut())
    }
    pub fn addMetricsByLibrary(&mut self, name: &str, m: Metrics) {
        self.metrics
            .insert(LibraryName(name.to_owned()), Rc::new(RefCell::new(m)));
    }
    pub fn getNumberOfOpticalDuplicateClusters(&self) -> i64 {
        self.optical.getSumOfValues() as i64
    }
    pub(crate) fn row(&mut self, name: &str, flow: bool) -> RefMut<'_, Metrics> {
        self.metrics
            .entry(LibraryName(name.to_owned()))
            .or_insert_with(|| {
                let mut m = Factory::createMetricsWithFlow(flow);
                m.base_mut().library = Some(name.to_owned());
                Rc::new(RefCell::new(m))
            })
            .borrow_mut()
    }
}

// The remaining marking commands still call these internal names during migration.
pub(crate) type Libraries = LibraryIdGenerator;
impl LibraryIdGenerator {
    pub(crate) fn id(&mut self, r: &SAMRecord) -> Result<i16, SAMRecordError> {
        self.getLibraryId(r)
    }
    pub(crate) fn optical_count(&self) -> i64 {
        self.getNumberOfOpticalDuplicateClusters()
    }
    pub(crate) fn count_set(&mut self, library: i16, size: i32, optical: i32) {
        super::abstract_mark_duplicates_command_line_program::AbstractMarkDuplicatesCommandLineProgram::trackDuplicateCounts(size,optical,self);
        if optical > 0 {
            self.optical.incrementBy(library, f64::from(optical));
        }
    }
    pub(crate) fn record(&mut self, r: &SAMRecord, duplicate: bool) -> Result<(), SAMRecordError> {
        let name = Self::getLibraryName(&self.header, r)?.to_owned();
        let mut row = self.row(&name, false);
        let m = row.base_mut();
        if r.getReadUnmappedFlag() {
            m.unmapped_reads = m.unmapped_reads.wrapping_add(1)
        } else if r.isSecondaryOrSupplementary() {
            m.secondary_or_supplementary_rds = m.secondary_or_supplementary_rds.wrapping_add(1)
        } else if !r.getReadPairedFlag() || r.getMateUnmappedFlag()? {
            m.unpaired_reads_examined = m.unpaired_reads_examined.wrapping_add(1);
            m.unpaired_read_duplicates = m
                .unpaired_read_duplicates
                .wrapping_add(i64::from(duplicate))
        } else {
            m.read_pairs_examined = m.read_pairs_examined.wrapping_add(1);
            m.read_pair_duplicates = m.read_pair_duplicates.wrapping_add(i64::from(duplicate))
        }
        Ok(())
    }
}
