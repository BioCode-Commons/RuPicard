//! Port of picard.arrays.ArraysCallingMetricAccumulator.
#![allow(non_snake_case)]

use super::{
    collect_arrays_variant_calling_metrics::{
        ArraysVariantCallingDetailMetrics as Detail, ArraysVariantCallingSummaryMetrics as Summary,
    },
    illumina::infinium_vcf_fields::InfiniumVcfFields as Fields,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    pedigree::sex::Sex,
    util::db_snp_bit_set_util::DbSnpBitSets,
    vcf::{
        calling_metric_accumulator::CallingMetricAccumulator,
        processor::variant_processor::Accumulator,
    },
};
use ruhtsjdk::htsjdk::{
    samtools::util::{Log, ProgressLogger},
    variant::{
        variantcontext::{Genotype, VariantAttribute, VariantContext},
        vcf::{VCFConstants, VCFHeader},
    },
};
use rupicard_jdk::java::lang::object::JavaHash;
use std::{
    collections::HashMap,
    sync::{Arc, LazyLock, Mutex, PoisonError},
};

static PROGRESS: LazyLock<Mutex<ProgressLogger>> = LazyLock::new(|| {
    let log = Log::getInstance("picard.arrays.ArraysCallingMetricAccumulator");
    Mutex::new(ProgressLogger::withFrequency(log, 10_000).expect("positive logging frequency"))
});

pub struct ArraysCallingMetricAccumulator {
    dbsnp: Arc<DbSnpBitSets>,
    summary_metric: Summary,
    sample_metrics: SampleMap<Detail>,
    template: Detail,
    sample_order: SampleOrder,
}

impl ArraysCallingMetricAccumulator {
    pub fn new(dbsnp: Arc<DbSnpBitSets>) -> Self {
        Self {
            dbsnp,
            summary_metric: Summary::default(),
            sample_metrics: SampleMap::new(),
            template: Detail::default(),
            sample_order: SampleOrder::default(),
        }
    }

    pub fn setup(&mut self, header: &VCFHeader) -> NativeResult<()> {
        let text = |key| Fields::getValueFromVcfOtherHeaderLine(header, key);
        let optional = |key| Fields::getOptionalValueFromVcfOtherHeaderLine(header, key);
        let integer = |key| Fields::getIntegerFromVcfOtherHeaderLine(header, key);
        // The DefaultingMap factory reads the header fields at insertion time.
        let template = &mut self.template;
        template.SAMPLE_ALIAS = Some(text(Fields::SAMPLE_ALIAS)?);
        template.PIPELINE_VERSION = optional(Fields::PIPELINE_VERSION);
        template.ANALYSIS_VERSION = Fields::getOptionalIntegerFromVcfOtherHeaderLine(
            header,
            Fields::ANALYSIS_VERSION_NUMBER,
        )?;
        template.CHIP_TYPE = Some(text(Fields::ARRAY_TYPE)?);
        template.REPORTED_GENDER = Some(Self::getOptionalGenderStringFromVcfOtherHeaderLine(
            header,
            Fields::EXPECTED_GENDER,
        )?);
        template.FP_GENDER = Some(Self::getOptionalGenderStringFromVcfOtherHeaderLine(
            header,
            Fields::FINGERPRINT_GENDER,
        )?);
        template.GTC_CALL_RATE =
            Fields::getOptionalDoubleFromVcfOtherHeaderLine(header, Fields::GTC_CALL_RATE)?;
        let sex = text(Fields::AUTOCALL_GENDER)?;
        template.AUTOCALL_GENDER = Some(Sex::fromString(sex.as_str())?.toSymbol().to_owned());
        template.AUTOCALL_VERSION = Some(text(Fields::AUTOCALL_VERSION)?);
        template.AUTOCALL_DATE = Some(Fields::getDateFromVcfOtherHeaderLine(
            header,
            Fields::AUTOCALL_DATE,
            "MM/dd/yyyy HH:mm",
        )?);
        template.IMAGING_DATE = Some(Fields::getDateFromVcfOtherHeaderLine(
            header,
            Fields::IMAGING_DATE,
            "MM/dd/yyyy hh:mm:ss a",
        )?);
        template.EXTENDED_MANIFEST_VERSION =
            Some(text(Fields::EXTENDED_ILLUMINA_MANIFEST_VERSION)?);
        template.ZCALL_VERSION = optional(Fields::ZCALL_VERSION);
        template.zcallThresholdsFile = optional(Fields::ZCALL_THRESHOLDS);
        template.CLUSTER_FILE_NAME = Some(text(Fields::CLUSTER_FILE)?);
        template.P95_GREEN = Some(integer(Fields::P_95_GREEN)?);
        template.P95_RED = Some(integer(Fields::P_95_RED)?);
        template.SCANNER_NAME = Some(text(Fields::SCANNER_NAME)?);
        for name in header.getGenotypeSamples() {
            self.sample_metrics.get_or_insert_str(name, || Detail {
                CHIP_WELL_BARCODE: Some(name.to_owned()),
                ..template.clone()
            });
        }
        Ok(())
    }

    fn getOptionalGenderStringFromVcfOtherHeaderLine(
        header: &VCFHeader,
        key: &str,
    ) -> NativeResult<String> {
        let sex = match Fields::getOptionalValueFromVcfOtherHeaderLine(header, key) {
            Some(value) => Sex::fromString(value.as_str())?,
            None => Sex::NotReported,
        };
        Ok(sex.toSymbol().to_owned())
    }

    fn updateDetailMetric(
        dbsnp: &DbSnpBitSets,
        metric: &mut Detail,
        genotype: &Genotype,
        vc: &VariantContext,
        has_singleton_sample: bool,
    ) -> NativeResult<()> {
        metric.NUM_ASSAYS = metric.NUM_ASSAYS.wrapping_add(1);
        let filters = vc.getCommonInfo().getFilters();
        if !vc.isFiltered() || filters.contains(Fields::DUPE) {
            metric.NUM_NON_FILTERED_ASSAYS = metric.NUM_NON_FILTERED_ASSAYS.wrapping_add(1);
            if genotype.isCalled() {
                metric.NUM_CALLS = metric.NUM_CALLS.wrapping_add(1);
                let autocall = match genotype.getExtendedAttribute(Fields::GTA) {
                    None => genotype.getGenotypeString(),
                    Some(VariantAttribute::String(value)) => value,
                    Some(VariantAttribute::Missing) => ".".to_owned(),
                    Some(VariantAttribute::Null) => {
                        return Err("java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because \"gtA\" is null".into());
                    }
                    Some(value) => return Err(invalid_genotype_type(&value).into()),
                };
                if autocall != VCFConstants::EMPTY_GENOTYPE {
                    metric.NUM_AUTOCALL_CALLS = metric.NUM_AUTOCALL_CALLS.wrapping_add(1);
                }
            } else {
                metric.NUM_NO_CALLS = metric.NUM_NO_CALLS.wrapping_add(1);
            }
            // The original counts every SNP, including multiallelic SNPs
            // and those with no genotype call for this sample.
            if vc.isSNP() {
                let known = dbsnp
                    .snps
                    .isDbSnpSite(Some(vc.getContig()), vc.getStart())?;
                metric.NUM_SNPS = metric.NUM_SNPS.wrapping_add(1);
                if known {
                    metric.NUM_IN_DB_SNP = metric.NUM_IN_DB_SNP.wrapping_add(1);
                }
            } else if vc.isIndel() {
                metric.NUM_INDELS = metric.NUM_INDELS.wrapping_add(1);
            }
            if has_singleton_sample {
                metric.NUM_SINGLETONS = metric.NUM_SINGLETONS.wrapping_add(1);
            }
            if genotype.isHet() {
                metric.numHets = metric.numHets.wrapping_add(1);
            } else if genotype.isHomVar() {
                metric.numHomVar = metric.numHomVar.wrapping_add(1);
            }
        } else {
            metric.NUM_FILTERED_ASSAYS = metric.NUM_FILTERED_ASSAYS.wrapping_add(1);
            if filters.contains(Fields::ZEROED_OUT_ASSAY) {
                metric.NUM_ZEROED_OUT_ASSAYS = metric.NUM_ZEROED_OUT_ASSAYS.wrapping_add(1);
            }
        }
        Ok(())
    }
}

fn invalid_genotype_type(value: &VariantAttribute) -> String {
    use VariantAttribute::*;
    let name = match value {
        Integer(_) => "java.lang.Integer",
        Long(_) => "java.lang.Long",
        Float(_) => "java.lang.Float",
        Double(_) => "java.lang.Double",
        Boolean(_) => "java.lang.Boolean",
        Character(_) => "java.lang.Character",
        Allele(_) => "htsjdk.variant.variantcontext.SimpleAllele",
        Likelihoods(_) => "htsjdk.variant.variantcontext.GenotypeLikelihoods",
        List(_) | Alleles(_) => "java.util.ArrayList",
        Integers(_) => "[I",
        Doubles(_) => "[D",
        Null | Missing | String(_) => unreachable!("string-compatible value"),
    };
    format!("java.lang.ClassCastException: class {name} cannot be cast to class java.lang.String")
}

impl Accumulator<ArraysCallingResult> for ArraysCallingMetricAccumulator {
    fn accumulate(&mut self, vc: VariantContext) -> NativeResult<()> {
        PROGRESS
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .recordPosition(Some(vc.getContig()), vc.getStart());
        let singleton = CallingMetricAccumulator::getSingletonSample(&vc)?;
        let genotypes = vc
            .getGenotypes()
            .iterator()
            .map_err(|e| format!("{}: {e}", e.className()))?
            .as_slice();
        for &i in self.sample_order.indices(genotypes) {
            let genotype = &genotypes[i];
            let Some(name) = genotype.getSampleName() else {
                self.sample_metrics
                    .get_or_insert(None, || self.template.clone());
                return Err("java.lang.NullPointerException: Cannot invoke \"String.equals(Object)\" because \"sampleName\" is null".into());
            };
            let metric = self.sample_metrics.get_or_insert_str(name, || Detail {
                CHIP_WELL_BARCODE: Some(name.to_owned()),
                ..self.template.clone()
            });
            Self::updateDetailMetric(&self.dbsnp, metric, genotype, &vc, Some(name) == singleton)?;
        }
        Ok(())
    }

    fn result(&mut self) -> NativeResult<ArraysCallingResult> {
        // Values remain raw until Result.merge has folded every worker's rows.
        Ok(ArraysCallingResult::new(
            self.summary_metric.clone(),
            self.sample_metrics.values().cloned().collect(),
        ))
    }
}

#[derive(Clone, Debug)]
pub struct ArraysCallingResult {
    pub summary: Summary,
    pub details: Vec<Detail>,
}

impl ArraysCallingResult {
    pub fn new(summary: Summary, details: Vec<Detail>) -> Self {
        Self { summary, details }
    }

    pub fn merge(results: Vec<Self>, threshold: f64) -> NativeResult<Self> {
        let mut grouped = SampleMap::<Vec<Detail>>::new();
        for detail in results.into_iter().flat_map(|result| result.details) {
            let barcode = detail
                .CHIP_WELL_BARCODE
                .clone()
                .ok_or("java.lang.NullPointerException: element cannot be mapped to a null key")?;
            grouped
                .compute_if_absent(Some(barcode), Vec::new)
                .push(detail);
        }
        let mut details = Vec::new();
        let mut summary = Summary::default();
        for group in grouped.into_values() {
            let mut collapsed = Detail::default();
            Summary::foldInto(&mut collapsed, &group)?;
            Summary::foldInto(&mut summary, &group)?;
            collapsed.calculateDerivedFields(threshold)?;
            details.push(collapsed);
        }
        summary.calculateDerivedFields();
        Ok(Self::new(summary, details))
    }
}

// The corresponding VCF helpers are private to the vcf module. Keep their
// UTF-16 string comparison and traversal rules for both array sample maps.
/// GenotypesContext builds a HashMap with the sample count as its initial
/// capacity. Cache the resulting traversal order while the input order stays
/// unchanged. A repeated sample name refers to its last genotype.
#[derive(Default)]
struct SampleOrder {
    names: Vec<Option<String>>,
    offsets: Vec<usize>,
}
impl SampleOrder {
    fn indices(&mut self, genotypes: &[Arc<Genotype>]) -> &[usize] {
        if self.names.len() != genotypes.len()
            || !self
                .names
                .iter()
                .zip(genotypes)
                .all(|(name, gt)| name.as_deref() == gt.getSampleName())
        {
            let mut index = SampleMap::<usize>::with_capacity(genotypes.len());
            self.names.clear();
            for (i, gt) in genotypes.iter().enumerate() {
                let name = gt.getSampleName().map(str::to_owned);
                *index.get_or_insert(name.clone(), || i) = i;
                self.names.push(name);
            }
            self.offsets = index.into_values().collect();
        }
        &self.offsets
    }
}

// Java's get/put and computeIfAbsent disagree both on the placement of
// a new node in a list bin and on the point at which they resize. These
// details determine sample order in the metrics files. The native lookup
// index is never enumerated, so its random seed cannot affect output.
#[derive(Debug)]
struct SampleMap<T> {
    bins: Vec<Bin>,
    nodes: Vec<Node>,
    data: Vec<Option<T>>,
    index: HashMap<String, usize>,
    null: Option<usize>,
}

impl<T> SampleMap<T> {
    fn new() -> Self {
        Self::with_capacity(16)
    }

    fn with_capacity(n: usize) -> Self {
        let capacity = n.min(1 << 30).next_power_of_two();
        Self {
            bins: (0..capacity).map(|_| Bin::default()).collect(),
            nodes: Vec::new(),
            data: Vec::new(),
            index: HashMap::new(),
            null: None,
        }
    }

    fn compute_if_absent(&mut self, key: Option<String>, new: impl FnOnce() -> T) -> &mut T {
        self.lookup(key, new, true)
    }

    fn get_or_insert(&mut self, key: Option<String>, new: impl FnOnce() -> T) -> &mut T {
        self.lookup(key, new, false)
    }

    fn get_or_insert_str(&mut self, key: &str, new: impl FnOnce() -> T) -> &mut T {
        if let Some(&id) = self.index.get(key) {
            return self.data[id].as_mut().expect("occupied sample");
        }
        self.get_or_insert(Some(key.to_owned()), new)
    }

    fn lookup(&mut self, key: Option<String>, new: impl FnOnce() -> T, compute: bool) -> &mut T {
        if compute && self.nodes.len() > self.bins.len() * 3 / 4 {
            self.resize();
        }
        let found = match &key {
            Some(s) => self.index.get(s).copied(),
            None => self.null,
        };
        if let Some(id) = found {
            return self.data[id].as_mut().expect("occupied sample");
        }
        let id = self.nodes.len();
        let value = new();
        let hash = key.java_hash() as u32;
        let hash = (hash ^ (hash >> 16)) as i32;
        if let Some(s) = &key {
            self.index.insert(s.clone(), id);
        } else {
            self.null = Some(id);
        }
        self.data.push(Some(value));
        self.nodes.push(Node {
            key,
            hash,
            parent: NIL,
            child: [NIL; 2],
            red: false,
        });
        let n = self.bins.len();
        let bin = &mut self.bins[hash as usize & (n - 1)];
        if compute && !bin.tree {
            bin.ids.insert(0, id);
        } else {
            bin.add(&mut self.nodes, id);
        }
        let collision = !bin.tree && bin.ids.len() >= if compute { 8 } else { 9 };
        if collision {
            if n >= 64 {
                bin.treeify(&mut self.nodes);
            } else {
                self.resize();
            }
        }
        if !compute && self.nodes.len() > self.bins.len() * 3 / 4 {
            self.resize();
        }
        self.data[id].as_mut().expect("new sample")
    }

    fn resize(&mut self) {
        let n = self.bins.len();
        if n >= 1 << 30 {
            return;
        }
        self.bins.resize_with(2 * n, Bin::default);
        for i in 0..n {
            let old = std::mem::take(&mut self.bins[i]);
            for id in old.ids {
                let b = self.nodes[id].hash as usize & (2 * n - 1);
                self.bins[b].ids.push(id);
            }
            if old.tree {
                let split = !self.bins[i].ids.is_empty() && !self.bins[i + n].ids.is_empty();
                for b in [i, i + n] {
                    if self.bins[b].ids.len() > 6 {
                        if split {
                            self.bins[b].treeify(&mut self.nodes);
                        } else {
                            self.bins[b].tree = true;
                        }
                    }
                }
            }
        }
    }

    fn values(&self) -> impl Iterator<Item = &T> {
        self.bins
            .iter()
            .flat_map(|b| &b.ids)
            .map(|&id| self.data[id].as_ref().expect("occupied sample"))
    }

    fn into_values(self) -> impl Iterator<Item = T> {
        let mut data = self.data;
        self.bins
            .into_iter()
            .flat_map(|b| b.ids)
            .map(move |id| data[id].take().expect("occupied sample"))
    }
}

// Java HashMap traverses a tree bin in linked order. New nodes follow
// their insertion parent, then the balanced root moves to the front.
// String keys use signed spread hashes and UTF-16 comparison for ties.
const NIL: usize = usize::MAX;
#[derive(Debug)]
struct Node {
    key: Option<String>,
    hash: i32,
    parent: usize,
    child: [usize; 2],
    red: bool,
}

#[derive(Default, Debug)]
struct Bin {
    ids: Vec<usize>,
    tree: bool,
}

impl Bin {
    fn promote(&mut self, root: usize) {
        let pos = self
            .ids
            .iter()
            .position(|&id| id == root)
            .expect("bin root");
        self.ids[..=pos].rotate_right(1);
    }

    fn treeify(&mut self, nodes: &mut [Node]) {
        let mut root = NIL;
        for &id in &self.ids {
            attach(nodes, &mut root, id);
        }
        self.promote(root);
        self.tree = true;
    }

    fn add(&mut self, nodes: &mut [Node], id: usize) {
        if self.tree {
            let mut root = self.ids[0];
            let parent = attach(nodes, &mut root, id);
            let pos = self
                .ids
                .iter()
                .position(|&n| n == parent)
                .expect("bin parent");
            self.ids.insert(pos + 1, id);
            self.promote(root);
        } else {
            self.ids.push(id);
        }
    }
}

fn rotate(nodes: &mut [Node], root: &mut usize, old: usize, side: usize) {
    let top = nodes[old].child[side];
    let parent = nodes[old].parent;
    let middle = nodes[top].child[1 - side];
    nodes[old].child[side] = middle;
    if middle != NIL {
        nodes[middle].parent = old;
    }
    nodes[top].parent = parent;
    if parent == NIL {
        *root = top;
    } else {
        let branch = usize::from(nodes[parent].child[1] == old);
        nodes[parent].child[branch] = top;
    }
    nodes[top].child[1 - side] = old;
    nodes[old].parent = top;
}

fn attach(nodes: &mut [Node], root: &mut usize, id: usize) -> usize {
    let mut cursor = *root;
    let mut parent = NIL;
    let mut side = 0;
    while cursor != NIL {
        parent = cursor;
        let key = &nodes[id];
        let other = &nodes[parent];
        side = usize::from(
            key.hash
                .cmp(&other.hash)
                .then_with(|| {
                    key.key
                        .as_deref()
                        .map(str::encode_utf16)
                        .into_iter()
                        .flatten()
                        .cmp(
                            other
                                .key
                                .as_deref()
                                .map(str::encode_utf16)
                                .into_iter()
                                .flatten(),
                        )
                })
                .is_gt(),
        );
        cursor = other.child[side];
    }
    nodes[id].child = [NIL; 2];
    nodes[id].parent = parent;
    nodes[id].red = true;
    if parent == NIL {
        *root = id;
    } else {
        nodes[parent].child[side] = id;
    }
    let mut x = id;
    while x != *root && nodes[nodes[x].parent].red {
        let p = nodes[x].parent;
        let g = nodes[p].parent;
        let d = usize::from(nodes[g].child[1] == p);
        let uncle = nodes[g].child[1 - d];
        if uncle != NIL && nodes[uncle].red {
            nodes[p].red = false;
            nodes[uncle].red = false;
            nodes[g].red = true;
            x = g;
        } else {
            let pivot = if nodes[p].child[d] == x {
                p
            } else {
                rotate(nodes, root, p, 1 - d);
                x
            };
            nodes[pivot].red = false;
            nodes[g].red = true;
            rotate(nodes, root, g, d);
            break;
        }
    }
    nodes[*root].red = false;
    parent
}
