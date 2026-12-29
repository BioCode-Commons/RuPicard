//! Port of `picard/fingerprint/FingerprintChecker.java` (owner: U-FP).
#![allow(non_snake_case)]
use super::fingerprint_id_details::Text;
use super::haplotype_map::{HaplotypeMap as NativeMap, sort_snps};
use crate::helpers::{exceptions, lifecycle, uncaught};
use crate::picard::util::graph_utils::warn_undetermined_order;
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, SamReader, SortOrder,
        util::{
            IntervalList, Log, LogLevel, SamLocusIterator, SequenceUtil,
            held_messages::{self, HeldMessage},
            parallelism,
        },
    },
    variant::{
        variantcontext::{GenotypeLikelihoods, VariantContext},
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_jdk::java::lang::throwable::ThrowableRef;

/// `Future.get()` wraps the exception of a task, and Picard wraps that one again.
fn failed_execution(cause: ThrowableRef) -> ThrowableRef {
    let class = "java.util.concurrent.ExecutionException";
    let execution = exceptions::caused(exceptions::error(class, cause.to_string()), cause);
    exceptions::caused(exceptions::picard_error("Failed to fingerprint"), execution)
}

use super::{
    haplotype_block::{BlockImage, HaplotypeBlock},
    snp::NativeSnp,
};
use std::sync::{
    MutexGuard, PoisonError,
    atomic::{AtomicBool, Ordering as AtomicOrdering},
    mpsc::sync_channel,
};
#[derive(Clone, Copy)]
pub enum TimeUnit {
    Nanoseconds,
    Microseconds,
    Milliseconds,
    Seconds,
    Minutes,
    Hours,
    Days,
}
// Equivalence: EQP-FINGERPRINT-FILES
/// All that a checker keeps, for the same one in another thread
struct WorkerMap {
    header: SAMFileHeader,
    blocks: Vec<BlockImage>,
    minimum_base: i32,
    minimum_map: i32,
    rate: f64,
    reference: Option<PathBuf>,
    stringency: ValidationStringency,
    duplicates: bool,
    loss: f64,
    limit: i32,
    default_sample: Option<Text>,
    missing: Files,
}
impl WorkerMap {
    // Equivalence: EQP-FINGERPRINT-FILES
    fn snapshot(checker: &FingerprintChecker) -> NativeResult<Self> {
        // Every field has its name here, so that a new one cannot be forgotten.
        let FingerprintChecker {
            haplotypes,
            minimumBaseQuality,
            minimumMappingQuality,
            genotypingErrorRate,
            referenceFasta,
            validationStringency,
            allowDuplicateReads,
            pLossofHet,
            locusMaxReads,
            defaultSampleID,
            missingRGFiles,
        } = checker;
        let map = haplotypes.borrow();
        let header = map
            .getHeader()
            .ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing map header")
            })?
            .borrow()
            .tryClone()?;
        let mut blocks = Vec::new();
        for b in map.getHaplotypes().values() {
            let b = b.ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing block")
            })?;
            blocks.push(BlockImage::of(&b.borrow()));
        }
        Ok(Self {
            header,
            blocks,
            minimum_base: *minimumBaseQuality,
            minimum_map: *minimumMappingQuality,
            rate: *genotypingErrorRate,
            reference: referenceFasta.clone(),
            stringency: *validationStringency,
            duplicates: *allowDuplicateReads,
            loss: *pLossofHet,
            limit: *locusMaxReads,
            default_sample: defaultSampleID.clone(),
            missing: missingRGFiles.clone(),
        })
    }
    // Equivalence: EQP-FINGERPRINT-FILES
    fn checker(&self) -> NativeResult<FingerprintChecker> {
        let mut map = NativeMap::new(Rc::new(RefCell::new(self.header.tryClone()?)))?;
        // The rest of a map comes from its blocks when they are added.
        for block in &self.blocks {
            map.addHaplotype(Some(Rc::new(RefCell::new(block.block()))))?;
        }
        let mut checker = FingerprintChecker::new(Rc::new(RefCell::new(map)));
        checker.setMinimumBaseQuality(self.minimum_base);
        checker.setMinimumMappingQuality(self.minimum_map);
        checker.setGenotypingErrorRate(self.rate);
        checker.setReferenceFasta(self.reference.as_deref());
        checker.setValidationStringency(self.stringency);
        checker.setAllowDuplicateReads(self.duplicates);
        checker.setpLossofHet(self.loss);
        checker.setLocusMaxReads(self.limit);
        checker.setDefaultSampleID(self.default_sample.clone());
        checker.missingRGFiles = self.missing.clone();
        Ok(checker)
    }
}
// Equivalence: EQP-FINGERPRINT-FILES
/// The blocks of a map by number. A copy of the map has them in the same order. The place of a
/// block does not tell which one it is: its first SNP can be one that another block contains.
struct Blocks {
    map: Rc<RefCell<NativeMap>>,
    blocks: Vec<Option<SharedBlock>>,
    numbers: HashMap<*const RefCell<HaplotypeBlock>, usize>,
}
impl Blocks {
    fn of(checker: &FingerprintChecker) -> Self {
        let map = checker.haplotypes.clone();
        let blocks = map.borrow().getHaplotypes().values();
        let numbers = blocks.iter().enumerate();
        let numbers = numbers.filter_map(|(i, block)| Some((Rc::as_ptr(block.as_ref()?), i)));
        Self {
            numbers: numbers.collect(),
            blocks,
            map,
        }
    }
    fn number(&self, block: &SharedBlock) -> NativeResult<usize> {
        let number = self.numbers.get(&Rc::as_ptr(block)).copied();
        number.ok_or_else(|| "a block of another map".into())
    }
    fn block(&self, number: usize) -> NativeResult<SharedBlock> {
        let block = self.blocks.get(number).cloned().flatten();
        block.ok_or_else(|| "missing original block".into())
    }
    fn place(&self, snp: &Rc<NativeSnp>) -> NativeResult<Place> {
        let place = (snp.getChrom().as_deref().cloned(), snp.getPos());
        if !Rc::ptr_eq(&self.snp(&place)?, snp) {
            return Err("a SNP of another map".into());
        }
        Ok(place)
    }
    fn snp(&self, (chrom, pos): &Place) -> NativeResult<Rc<NativeSnp>> {
        let snp = self.map.borrow().getSnp(chrom.as_ref(), *pos);
        snp.ok_or_else(|| "missing original SNP".into())
    }
}
type Place = (Option<JStr>, i32);
enum Evidence {
    Genotype(Option<Place>, [f64; 3]),
    Logs([f64; 3]),
    Reads([f64; 3], [i32; 3]),
}
// Equivalence: EQP-FINGERPRINT-FILES
struct Packet {
    id: Id,
    sample: Option<Text>,
    info: Option<Text>,
    /// The number of the entry, its block, the block of its model, and the model
    calls: Vec<(usize, usize, usize, Evidence)>,
}
impl Packet {
    // Equivalence: EQP-FINGERPRINT-FILES
    fn pack(entry: FingerprintEntry, blocks: &Blocks) -> NativeResult<Self> {
        let (id, fp) = entry;
        let mut calls = Vec::new();
        for (number, block, model) in fp.numbered() {
            let own = model.getHaplotype().ok_or("missing block")?;
            let any = &*model as &dyn std::any::Any;
            let data = if let Some(p) = any.downcast_ref::<Seq>() {
                Evidence::Reads(
                    *p.getLogLikelihoods()?.borrow(),
                    [
                        p.obs_allele1.get(),
                        p.obs_allele2.get(),
                        p.obs_allele_other.get(),
                    ],
                )
            } else if let Some(p) = any.downcast_ref::<GL>() {
                Evidence::Logs(*p.getLogLikelihoods()?.borrow())
            } else if let Some(p) = any.downcast_ref::<GT>() {
                let snp = p.getRepresentativeSnp();
                let place = snp.map(|snp| blocks.place(&snp)).transpose()?;
                Evidence::Genotype(place, *p.getLikelihoods().borrow())
            } else {
                return Err("Unexpected model in fingerprint worker".into());
            };
            calls.push((number, blocks.number(&block)?, blocks.number(&own)?, data));
        }
        Ok(Self {
            id: id.borrow().clone(),
            sample: fp.getSample(),
            info: fp.getInfo(),
            calls,
        })
    }
    // Equivalence: EQP-FINGERPRINT-FILES
    fn restore(self, blocks: &Blocks, source: FpSource) -> NativeResult<(Id, Rc<FP>)> {
        let fp = Rc::new(FP::new(self.sample, source, self.info));
        let mut entries = Vec::with_capacity(self.calls.len());
        for (number, block, own, data) in self.calls {
            let b = blocks.block(own)?;
            let hp: SharedProbabilities = match data {
                Evidence::Genotype(place, [aa, ab, bb]) => {
                    let snp = place.map(|place| blocks.snp(&place)).transpose()?;
                    Rc::new(GT::new(snp, Some(b), aa, ab, bb))
                }
                Evidence::Logs(logs) => {
                    let p = GL::new(Some(b));
                    // The fresh lazy cache is invalid. Copy the already shifted logs
                    // verbatim, avoiding a second normalization on the receiving thread.
                    *p.getLogLikelihoods()?.borrow_mut() = logs;
                    Rc::new(p)
                }
                Evidence::Reads(logs, counts) => {
                    let p = Seq::new(Some(b));
                    *p.getLogLikelihoods()?.borrow_mut() = logs;
                    p.obs_allele1.set(counts[0]);
                    p.obs_allele2.set(counts[1]);
                    p.obs_allele_other.set(counts[2]);
                    Rc::new(p)
                }
            };
            entries.push((number, blocks.block(block)?, hp));
        }
        fp.set_numbered(entries);
        Ok((self.id, fp))
    }
}
use super::{
    crosscheck_metric::DataType,
    fingerprint::{FingerprintEntry, NativeFingerprint as FP, SharedProbabilities},
    fingerprint_id_details::FingerprintIdDetails as Id,
    fingerprint_results::FingerprintResults,
    haplotype_probabilities::{HaplotypeProbabilities, SharedBlock},
    haplotype_probabilities_from_contaminator_sequence::HaplotypeProbabilitiesFromContaminatorSequence as Contam,
    haplotype_probabilities_from_genotype::HaplotypeProbabilitiesFromGenotype as GT,
    haplotype_probabilities_from_genotype_likelihoods::{
        HaplotypeProbabilitiesFromGenotypeLikelihoods as GL, LogInput,
    },
    haplotype_probabilities_from_sequence::HaplotypeProbabilitiesFromSequence as Seq,
    haplotype_probability_of_normal_given_tumor::HaplotypeProbabilityOfNormalGivenTumor as Tumor,
    locus_result::LocusResult,
    match_results::{LocusCollection, MatchResults},
};
use crate::helpers::hts_fingerprint::path_uri;
use crate::picard::util::sequence_dictionary_utils::SequenceDictionaryUtils;
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    nio::picard_hts_path::ResolvedPath,
    util::{allele_subsetting_utils::AlleleSubsettingUtils, math_util},
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SAMFileHeader, SAMReadGroupRecord, SAMRecord, SamFiles, SamInputResource,
    SamReaderFactory, ValidationStringency, filter::SecondaryAlignmentFilter, util::Interval,
};
use rupicard_jdk::java::{
    io::file::file_name,
    lang::j_str::JStr,
    util::{
        concurrent_hash_map::ConcurrentHashMap,
        hash_map::{JavaHashMap, JavaKey, StringValueMap},
        random::Random,
    },
};
use std::{
    cell::RefCell,
    cmp::Ordering,
    collections::{HashMap, HashSet},
    ffi::OsString,
    path::{Path, PathBuf},
    rc::Rc,
    sync::{Arc, LazyLock, Mutex},
};
pub type SampleMap = StringValueMap<Rc<FP>>;
pub type ReadGroupMap = Vec<FingerprintEntry>;
pub type ProbabilityMapper<'a> = dyn Fn(SharedBlock) -> NativeResult<SharedProbabilities> + 'a;
type Header = Rc<RefCell<SAMFileHeader>>;
type FpSource = Option<Rc<ResolvedPath>>;
type Files = Arc<Mutex<HashSet<OsString>>>;

fn log() -> Log {
    lifecycle::log("FingerprintChecker")
}
/// `path.toString()`, for a message
fn path_text(path: &Path) -> String {
    file_name(&path.to_string_lossy())
}
/// `path.toUri().toString()`, for a message
fn uri_text(path: &Path) -> String {
    path_uri(path).unwrap_or_else(|_| path_text(path))
}

fn source(p: &Path) -> FpSource {
    Some(Rc::new(ResolvedPath::Local(p.to_path_buf())))
}
fn text(s: &str) -> Text {
    Arc::new(s.into())
}
fn name(s: Option<Text>) -> Option<Rc<JStr>> {
    s.map(|s| Rc::new((*s).clone()))
}
fn seq(block: SharedBlock) -> NativeResult<SharedProbabilities> {
    Ok(Rc::new(Seq::new(Some(block))))
}
static RANDOM: LazyLock<Mutex<Random>> = LazyLock::new(|| Mutex::new(Random::new(42)));

/// In a crowded bucket a new ID needs a placement, but an existing
/// ID has no natural order and must be sought on both sides of a tie.
pub(super) struct IdKey<T> {
    pub id: T,
    hash: i32,
    searching: bool,
}
impl<T> IdKey<T> {
    pub fn distinct(id: T, hash: i32) -> Self {
        Self {
            id,
            hash,
            searching: false,
        }
    }
    pub fn search(id: T, hash: i32) -> Self {
        Self {
            id,
            hash,
            searching: true,
        }
    }
}
impl<T: Eq> JavaKey for IdKey<T> {
    fn hash_code(&self) -> i32 {
        self.hash
    }
    fn equals(&self, other: &Self) -> bool {
        self.id == other.id
    }
    fn compare_to(&self, other: &Self) -> Option<Ordering> {
        if self.searching {
            return None;
        }
        if self.equals(other) {
            return Some(Ordering::Equal);
        }
        // With -XX:hashCode=2 the incoming ID goes before a tie even
        // when growth rebuilds a bucket in a different order.
        warn_undetermined_order();
        Some(Ordering::Less)
    }
}

pub(super) fn id_order(hashes: &[i32]) -> Vec<usize> {
    let mut map = JavaHashMap::new();
    for (i, &hash) in hashes.iter().enumerate() {
        map.put(IdKey::distinct(i, hash), ());
    }
    map.iter().map(|(key, _)| key.id).collect()
}

/// `HashMap<FingerprintIdDetails, Fingerprint>`.
#[derive(Default)]
struct IdMap {
    entries: ReadGroupMap,
    order: JavaHashMap<Id, usize>,
}
impl IdMap {
    fn put(&mut self, id: Id, fp: Rc<FP>) -> usize {
        if let Some(&i) = self.order.get(&id) {
            self.entries[i].1 = fp;
            return i;
        }
        let i = self.entries.len();
        self.order.put(id.clone(), i);
        self.entries.push((Rc::new(RefCell::new(id)), fp));
        i
    }
    fn values(self) -> ReadGroupMap {
        if !self.order.order_is_determined() {
            let hashes: Vec<_> = self
                .entries
                .iter()
                .map(|(id, _)| id.borrow().hashCode())
                .collect();
            return id_order(&hashes)
                .into_iter()
                .map(|i| self.entries[i].clone())
                .collect();
        }
        let entries = &self.entries;
        self.order
            .iter()
            .map(|(_, &i)| entries[i].clone())
            .collect()
    }
}
fn paths(list: &[PathBuf]) -> String {
    format!(
        "[{}]",
        list.iter()
            .map(|p| p.display().to_string())
            .collect::<Vec<_>>()
            .join(", ")
    )
}
pub struct FingerprintChecker {
    haplotypes: Rc<RefCell<NativeMap>>,
    minimumBaseQuality: i32,
    minimumMappingQuality: i32,
    genotypingErrorRate: f64,
    referenceFasta: Option<PathBuf>,
    validationStringency: ValidationStringency,
    allowDuplicateReads: bool,
    pLossofHet: f64,
    locusMaxReads: i32,
    defaultSampleID: Option<Text>,
    /// Copies of the checker share it.
    missingRGFiles: Files,
}
impl FingerprintChecker {
    pub const DEFAULT_GENOTYPING_ERROR_RATE: f64 = 0.01;
    pub const DEFAULT_MINIMUM_MAPPING_QUALITY: i32 = 10;
    pub const DEFAULT_MINIMUM_BASE_QUALITY: i32 = 20;
    pub fn getValidationStringency(&self) -> ValidationStringency {
        self.validationStringency
    }
    pub fn setValidationStringency(&mut self, v: ValidationStringency) {
        self.validationStringency = v
    }
    pub fn getReferenceFasta(&self) -> Option<&Path> {
        self.referenceFasta.as_deref()
    }
    pub fn from_file(file: Option<&Path>) -> NativeResult<Self> {
        Ok(Self::new(Rc::new(RefCell::new(NativeMap::from_file(
            file,
        )?))))
    }
    pub fn new(haplotypes: Rc<RefCell<NativeMap>>) -> Self {
        Self {
            haplotypes,
            minimumBaseQuality: Self::DEFAULT_MINIMUM_BASE_QUALITY,
            minimumMappingQuality: Self::DEFAULT_MINIMUM_MAPPING_QUALITY,
            genotypingErrorRate: Self::DEFAULT_GENOTYPING_ERROR_RATE,
            referenceFasta: None,
            validationStringency: ValidationStringency::DEFAULT_STRINGENCY,
            allowDuplicateReads: false,
            pLossofHet: 0.0,
            locusMaxReads: 0,
            defaultSampleID: Some(text("<UNKNOWN>")),
            missingRGFiles: Arc::default(),
        }
    }
    pub fn setMinimumBaseQuality(&mut self, v: i32) {
        self.minimumBaseQuality = v;
    }
    pub fn setMinimumMappingQuality(&mut self, v: i32) {
        self.minimumMappingQuality = v;
    }
    pub fn setGenotypingErrorRate(&mut self, v: f64) {
        self.genotypingErrorRate = v;
    }
    pub fn getHeader(&self) -> Option<Header> {
        self.haplotypes.borrow().getHeader()
    }
    pub fn setAllowDuplicateReads(&mut self, v: bool) {
        self.allowDuplicateReads = v;
    }
    pub fn setpLossofHet(&mut self, v: f64) {
        self.pLossofHet = v;
    }
    pub fn setReferenceFasta(&mut self, v: Option<&Path>) {
        self.referenceFasta = v.map(Path::to_owned);
    }
    pub fn getLocusMaxReads(&self) -> i32 {
        self.locusMaxReads
    }
    pub fn setLocusMaxReads(&mut self, v: i32) {
        self.locusMaxReads = v;
    }
    pub fn getDefaultSampleID(&self) -> Option<Text> {
        self.defaultSampleID.clone()
    }
    pub fn setDefaultSampleID(&mut self, v: Option<Text>) {
        self.defaultSampleID = v;
    }
    pub fn getVCFReader(
        file: &Path,
        index: Option<&Path>,
        force: bool,
    ) -> NativeResult<VCFFileReader> {
        let mut reader = match index {
            Some(i) => VCFFileReader::withIndex(file, i)?,
            None => VCFFileReader::withRequirement(file, force)?,
        };
        if force && !reader.isQueryable()? {
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "Input VCF file {} has no index while user required index to proceed.",
                    file.display()
                ),
            )
            .into());
        }
        Ok(reader)
    }
    pub fn loadFingerprints(
        &self,
        file: &Path,
        index: Option<&Path>,
        force: bool,
        sample: Option<&str>,
    ) -> NativeResult<SampleMap> {
        let mut reader = Self::getVCFReader(file, index, force)?;
        self.checkDictionaryGoodForFingerprinting(
            reader.getFileHeader().getSequenceDictionary()?.as_ref(),
        )?;
        let mut fps = if reader.isQueryable()? {
            self.loadFingerprintsFromQueriableReader(&mut reader, sample, file)?
        } else {
            log().warnLazy(|| {
                format!(
                    "Couldn't find index for file {} going to read through it all.",
                    path_text(file)
                )
            });
            self.loadFingerprintsFromVariantContexts(
                reader.iterator()?.map(|row| Ok(Some(row?))),
                sample,
                Some(file),
            )?
        };
        for id in reader.getFileHeader().getGenotypeSamples() {
            fps.compute_if_absent(Some(id.as_str().into()), |_| {
                Rc::new(FP::new(Some(text(id)), source(file), None))
            });
        }
        Ok(fps)
    }
    fn checkDictionaryGoodForFingerprinting(
        &self,
        check: Option<&SAMSequenceDictionary>,
    ) -> NativeResult<()> {
        let active = Self::getActiveDictionary(&self.haplotypes.borrow())?;
        let check=check.ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"sequenceDictionaryToCheck\" is null"))?;
        if check.size() < active.size() {
            return Err(exceptions::error(
                "htsjdk.samtools.util.SequenceUtil$SequenceListsDifferException",
                "Dictionary on fingerprinted file smaller than that on Haplotype Database!",
            )
            .into());
        }
        SequenceUtil::assertSequenceDictionariesEqualWithPrefix(Some(&active), Some(check), true)
            .map_err(|e| {
            let message =
                "Dictionary on fingerprinted file does not match dictionary in Haplotype Database.";
            SequenceDictionaryUtils::differ(message.to_owned(), e)
        })?;
        Ok(())
    }
    fn getActiveDictionary(map: &NativeMap) -> NativeResult<SAMSequenceDictionary> {
        let header = map.getHeader().ok_or_else(|| {
            exceptions::error("java.lang.NullPointerException", "missing map header")
        })?;
        let header = header.borrow();
        let dict = header.getSequenceDictionary();
        let count = map
            .getAllSnps()
            .values()?
            .iter()
            .map(|s| {
                dict.getSequenceIndex(
                    s.getChrom()
                        .as_ref()
                        .map(|x| x.to_string_lossy())
                        .as_deref(),
                ) + 1
            })
            .max()
            .unwrap_or(dict.size());
        Ok(SAMSequenceDictionary::fromSequences(
            dict.getSequences()[..count as usize].to_vec(),
        )?)
    }
    pub fn loadFingerprintsFromNonIndexedVcf(
        &self,
        file: &Path,
        sample: Option<&str>,
    ) -> NativeResult<SampleMap> {
        let mut reader = VCFFileReader::withRequirement(file, false)?;
        self.checkDictionaryGoodForFingerprinting(
            reader.getFileHeader().getSequenceDictionary()?.as_ref(),
        )?;
        self.loadFingerprintsFromVariantContexts(
            reader.iterator()?.map(|row| Ok(Some(row?))),
            sample,
            Some(file),
        )
    }
    pub fn loadFingerprintsFromVariantContexts(
        &self,
        iterable: impl IntoIterator<Item = NativeResult<Option<VariantContext>>>,
        specific: Option<&str>,
        file: Option<&Path>,
    ) -> NativeResult<SampleMap> {
        let mut fps = SampleMap::default();
        let mut started = false;
        for row in iterable {
            let Some(vc) = row? else { continue };
            if !started {
                started = true;
                let mut initial = StringValueMap::default();
                if let Some(s) = specific {
                    initial.put(Some(s.into()), Some(text(s)));
                } else {
                    for g in vc.getGenotypes().iterator()? {
                        let s = g.getSampleName();
                        initial.put(s.map(JStr::from), s.map(text));
                    }
                }
                for s in initial.values() {
                    fps.put(
                        s.as_deref().cloned(),
                        Rc::new(FP::new(s.clone(), file.and_then(source), None)),
                    );
                }
            }
            if let Err(e) = self.getFingerprintFromVc(&fps, &vc) {
                if !exceptions::is_instance(&*e, "java.lang.IllegalArgumentException") {
                    return Err(e);
                }
                log().warnLazy(|| {
                    let uri = file.map(uri_text).unwrap_or_default();
                    let message = exceptions::throwable(&*e)
                        .and_then(|t| t.getMessage())
                        .map_or_else(|| e.to_string(), |s| s.to_string_lossy());
                    format!(
                        "There was a genotyping error in File: {uri}\n{message}\n{}",
                        uncaught::describe(&*e)
                    )
                });
            }
        }
        Ok(fps)
    }
    pub fn loadFingerprintsFromIndexedVcf(
        &self,
        file: &Path,
        sample: Option<&str>,
    ) -> NativeResult<SampleMap> {
        let mut reader = VCFFileReader::new(file)?;
        self.loadFingerprintsFromQueriableReader(&mut reader, sample, file)
    }
    pub fn loadFingerprintsFromQueriableReader(
        &self,
        reader: &mut VCFFileReader,
        sample: Option<&str>,
        file: &Path,
    ) -> NativeResult<SampleMap> {
        self.checkDictionaryGoodForFingerprinting(
            reader.getFileHeader().getSequenceDictionary()?.as_ref(),
        )?;
        let mut snps = self.haplotypes.borrow().getAllSnps().values()?;
        sort_snps(&mut snps)?;
        let rows = snps
            .into_iter()
            .map(|s| -> NativeResult<Option<VariantContext>> {
                let chrom = s.getChrom().unwrap().to_string_lossy();
                let variants = reader
                    .query(&chrom, s.getPos(), s.getPos())?
                    .collect::<std::result::Result<Vec<_>, _>>()?;
                for vc in variants {
                    if AlleleSubsettingUtils::subsetVCToMatchSnp(&vc, &s)?.is_some() {
                        return Ok(Some(vc));
                    }
                }
                Ok(None)
            });
        self.loadFingerprintsFromVariantContexts(rows, sample, Some(file))
    }
    fn getFingerprintFromVc(&self, fps: &SampleMap, vc: &VariantContext) -> NativeResult<()> {
        let map = self.haplotypes.borrow();
        let chrom = JStr::from(vc.getContig());
        let Some(b) = map.getHaplotypeByLocus(Some(&chrom), vc.getStart()) else {
            return Ok(());
        };
        let snp = map
            .getSnp(Some(&chrom), vc.getStart())
            .ok_or_else(|| exceptions::error("java.lang.NullPointerException", "missing SNP"))?;
        let Some(site) = AlleleSubsettingUtils::subsetVCToMatchSnp(vc, &snp)? else {
            return Ok(());
        };
        for a in site.getAlleles() {
            let bases = a.getBases();
            if bases.is_empty() {
                return Err(exceptions::error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    "Index 0 out of bounds for length 0",
                )
                .into());
            }
            if bases.len() > 1 || ![snp.getAllele1(), snp.getAllele2()].contains(&bases[0]) {
                log().warnLazy(|| {
                    let alleles = site.getAlleles().iter().map(|a| a.toString()).collect::<Vec<_>>().join(", ");
                    format!(
                        "Problem with genotype file: Alleles [{alleles}] do not match to alleles for SNP {} with alleles {}",
                        snp.toString().to_string_lossy(),
                        snp.getAlleleString()
                    )
                });
                return Err(exceptions::error(
                    "java.lang.IllegalArgumentException",
                    "Alleles do not match between database and file",
                )
                .into());
            }
        }
        for fp in fps.values() {
            let sample = fp.getSample().map(|x| x.to_string_lossy());
            let g = site.getGenotype(sample.as_deref())?.ok_or_else(|| {
                exceptions::error(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "Cannot find sample {} in provided file. ",
                        sample.as_deref().unwrap_or("null")
                    ),
                )
            })?;
            if let Some(pl) = g.getPL() {
                let model = Rc::new(GL::new(Some(b.clone())));
                let alleles = site.getAlleles().iter().map(Some).collect::<Vec<_>>();
                let logs = GenotypeLikelihoods::fromPLs(pl);
                model.addToLogLikelihoods(
                    Some(&snp),
                    Some(&alleles),
                    logs.getAsVector()?.map(LogInput::Values),
                )?;
                fp.add(Some(model))?;
            } else {
                if g.isNoCall() || fp.lookup(&b).is_some() {
                    continue;
                }
                let hom = g.isHom();
                let allele = g.getAllele(0)?.getBases()[0].to_ascii_uppercase();
                let half = self.genotypingErrorRate / 2.;
                let acc = 1. - self.genotypingErrorRate;
                let aa = if hom && allele == snp.getAllele1() {
                    acc
                } else {
                    half
                };
                let ab = if !hom { acc } else { half };
                let bb = if hom && allele == snp.getAllele2() {
                    acc
                } else {
                    half
                };
                fp.add(Some(Rc::new(GT::new(
                    Some(snp.clone()),
                    Some(b.clone()),
                    aa,
                    ab,
                    bb,
                ))))?;
            }
        }
        Ok(())
    }
    pub fn getLociToGenotype(&self, fps: &[Rc<FP>]) -> NativeResult<IntervalList> {
        let mut list = IntervalList::new(
            self.getHeader()
                .ok_or_else(|| {
                    exceptions::error(
                        "java.lang.IllegalArgumentException",
                        "SAMFileHeader cannot be null.",
                    )
                })?
                .borrow()
                .tryClone()?,
        );
        for fp in fps {
            for (_, model) in fp.entries() {
                let block = model.getHaplotype().ok_or_else(|| {
                    exceptions::error("java.lang.NullPointerException", "missing block")
                })?;
                for s in block.borrow().getSnps().values() {
                    let chrom = s.getChrom().unwrap().to_string_lossy();
                    let name = s.getName().map(|n| n.to_string_lossy());
                    list.add(Interval::withStrandAndName(
                        chrom.as_str(),
                        s.getPos(),
                        s.getPos(),
                        false,
                        name.as_deref(),
                    ))?;
                }
            }
        }
        Ok(list.uniqued()?)
    }
    pub fn fingerprintVcf(&self, file: &Path) -> NativeResult<ReadGroupMap> {
        self.fingerprintVcfWithIndex(file, None, false)
    }
    pub fn fingerprintVcfWithIndex(
        &self,
        file: &Path,
        index: Option<&Path>,
        force: bool,
    ) -> NativeResult<ReadGroupMap> {
        let fps = self.loadFingerprints(file, index, force, None)?;
        let mut output = IdMap::default();
        for fp in fps.values() {
            let mut id = Id::new();
            id.sample = fp.getSample();
            id.file = Some(text(&path_uri(file)?));
            output.put(id, fp.clone());
        }
        Ok(output.values())
    }
    pub fn getSamReader(
        &self,
        file: &Path,
        index: Option<&Path>,
        force: bool,
    ) -> NativeResult<FactorySamReader<'static>> {
        let mut input = SamInputResource::ofPath(file);
        if let Some(p) = index
            .map(Path::to_owned)
            .or_else(|| SamFiles::findIndex(file))
        {
            input.indexPath(p);
        }
        let reader = SamReaderFactory::open_for_loci(
            input,
            crate::helpers::hts_records::absolute_reference(self.referenceFasta.as_deref())?
                .as_deref(),
        )?;
        if force && !reader.isQueryable() {
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "Input SAM file {} has no index while user required index to proceed.",
                    file.display()
                ),
            )
            .into());
        }
        Ok(reader)
    }
    pub fn fingerprintSamFileIgnoringLoci(
        &self,
        file: &Path,
        _loci: Option<&IntervalList>,
    ) -> NativeResult<ReadGroupMap> {
        self.fingerprintSamFile(file, None, false, &seq)
    }
    pub fn fingerprintSamFileWithMapper(
        &self,
        file: &Path,
        mapper: &ProbabilityMapper<'_>,
    ) -> NativeResult<ReadGroupMap> {
        self.fingerprintSamFile(file, None, false, mapper)
    }
    pub fn fingerprintSamFile(
        &self,
        file: &Path,
        index: Option<&Path>,
        force: bool,
        mapper: &ProbabilityMapper<'_>,
    ) -> NativeResult<ReadGroupMap> {
        let mut reader = self.getSamReader(file, index, force)?;
        if reader.hasIndex() {
            log().infoLazy(|| format!("Reading an indexed file ({})", uri_text(file)));
        } else {
            log().warnLazy(|| {
                format!(
                    "Operating without an index! We could be here for a while. ({})",
                    uri_text(file)
                )
            });
        }
        let header = reader.getFileHeader().ok_or_else(|| {
            exceptions::error("java.lang.NullPointerException", "missing SAM header")
        })?;
        self.checkDictionaryGoodForFingerprinting(Some(header.getSequenceDictionary()))?;
        let sorted = self.haplotypes.borrow_mut().getIntervalList()?;
        // In Java the list has the very header of the reader, so that its sequences
        // equal themselves. Without M5 those of a copy do, even if M5 is no number.
        let mut copy = header.tryClone()?;
        let sequences = copy.getSequenceDictionary().getSequences().iter().cloned();
        let without_md5 = sequences.map(|mut sequence| {
            sequence.setMd5(None);
            sequence
        });
        copy.setSequenceDictionary(
            SAMSequenceDictionary::fromSequences(without_md5.collect::<Vec<_>>())
                .map_err(exceptions::illegal_argument)?,
        );
        let mut intervals = IntervalList::new(copy);
        intervals.addall(sorted.borrow().getIntervals().iter().cloned())?;
        let order = header.getSortOrder();
        let mut iter = SamLocusIterator::withIntervals(&mut reader, &intervals)?;
        iter.setEmitUncoveredLoci(true)?;
        iter.setMappingQualityScoreCutoff(self.minimumMappingQuality);
        iter.setQualityScoreCutoff(self.minimumBaseQuality)?;
        if self.allowDuplicateReads {
            iter.setSamFilters(Some(vec![Box::new(SecondaryAlignmentFilter::new())]));
        }
        let mut group_map = HashMap::new();
        let mut groups = IdMap::default();
        let create = |id: &Id| -> NativeResult<Rc<FP>> {
            let fp = Rc::new(FP::new(
                id.sample.clone(),
                source(file),
                id.platformUnit.clone(),
            ));
            for b in self.haplotypes.borrow().getHaplotypes().values() {
                fp.add(Some(mapper(b.ok_or_else(|| {
                    exceptions::error("java.lang.NullPointerException", "missing block")
                })?)?))?;
            }
            Ok(fp)
        };
        let uri = text(&path_uri(file)?);
        for rg in intervals.getHeader().getReadGroups() {
            let id = Id::from_group(Some(rg), Some(uri.clone()))?;
            let fp = create(&id)?;
            let i = groups.put(id, fp);
            group_map.insert(Some(rg.getId().to_owned()), i);
        }
        let mut used = HashSet::with_capacity(10000);
        let mut found = false;
        for item in iter {
            let info = item?;
            log().debugLazy(|| format!("At locus {info}"));
            let contig = info.getSequenceName().map(JStr::from);
            let pos = info.getPosition();
            let b = self
                .haplotypes
                .borrow()
                .getHaplotypeByLocus(contig.as_ref(), pos);
            let s = self.haplotypes.borrow().getSnp(contig.as_ref(), pos);
            let all = info.getRecordAndOffsets();
            let rows = if self.locusMaxReads == 0 {
                std::borrow::Cow::Borrowed(all)
            } else {
                math_util::random_sublist(
                    all,
                    self.locusMaxReads,
                    Some(&mut RANDOM.lock().unwrap()),
                )?
            };
            for row in rows.iter() {
                let record = row.getRecord();
                let rg = record.getReadGroup()?;
                let key = rg.map(|r| r.getId().to_owned());
                if rg.is_none() && !group_map.contains_key(&None) {
                    let id = self.createUnknownFP(file, record)?;
                    let fp = create(&id)?;
                    group_map.insert(None, groups.put(id, fp));
                }
                let ix = group_map.get(&key).ok_or_else(|| {
                    exceptions::error(
                        "picard.PicardException",
                        format!(
                            "Unknown read group: {} in file: {}",
                            key.flatten().unwrap_or("null"),
                            file.display()
                        ),
                    )
                })?;
                found = true;
                let read = record.tryGetReadName()?;
                if used.contains(&read.map(str::to_owned)) {
                    continue;
                }
                let model = groups.entries[*ix]
                    .1
                    .lookup(b.as_ref().ok_or_else(|| {
                        exceptions::error("java.lang.NullPointerException", "missing block")
                    })?)
                    .ok_or_else(|| {
                        exceptions::error(
                            "java.lang.NullPointerException",
                            "missing sequence probabilities",
                        )
                    })?;
                let any = &*model as &dyn std::any::Any;
                let base = row.getReadBase().map_err(exceptions::record_error)?;
                let base = (base as u8).to_ascii_uppercase();
                let qual = row.getBaseQuality().map_err(exceptions::record_error)?;
                if let Some(p) = any.downcast_ref::<Seq>() {
                    p.addToProbs(s.as_deref(), base, qual)?;
                } else if let Some(p) = any.downcast_ref::<Contam>() {
                    p.addToProbs(s.as_deref(), base, qual)?;
                } else {
                    return Err(exceptions::error("java.lang.ClassCastException", format!("class {} cannot be cast to class picard.fingerprint.HaplotypeProbabilitiesFromSequence", model.model_class())).into());
                }
                used.insert(read.map(str::to_owned));
            }
        }
        if !found && order != SortOrder::coordinate {
            return Err(exceptions::error("picard.PicardException", format!("Couldn't even find one locus with reads to fingerprint in file {}, which in addition isn't coordinate-sorted. Please sort the file and try again.", file.display())).into());
        }
        Ok(groups.values())
    }
    fn createUnknownFP(&self, file: &Path, record: &SAMRecord) -> NativeResult<Id> {
        let name = record.tryGetReadName()?.unwrap_or("null");
        let message = || {
            format!(
                "Found read with no readgroup: {name} in file: {}",
                file.display()
            )
        };
        if self.validationStringency == ValidationStringency::STRICT {
            let msg = message();
            log().errorLazy(|| msg.clone());
            return Err(exceptions::error("picard.PicardException", msg).into());
        }
        let uri = path_uri(file)?;
        let mut rg = SAMReadGroupRecord::new(format!("<UNKNOWN>:::{uri}"));
        rg.setLibrary(Some("<UNKNOWN>"));
        let sample = self.defaultSampleID.as_ref().map(|s| s.to_string_lossy());
        rg.setSample(sample.as_deref());
        rg.setPlatformUnit(Some("<UNKNOWN>.0.ZZZ"));
        if self.validationStringency != ValidationStringency::SILENT
            && locked(&self.missingRGFiles).insert(file.into())
        {
            log().warnLazy(message);
            log().warnLazy(|| "further messages from this file will be suppressed");
        }
        Ok(Id::from_group(Some(&rg), Some(text(&uri)))?)
    }
    pub fn identifyContaminant(&self, file: &Path, contamination: f64) -> NativeResult<SampleMap> {
        let groups = self.fingerprintSamFileWithMapper(file, &|b| {
            Ok(Rc::new(Contam::new(Some(b), contamination)?))
        })?;
        let by = FP::getFingerprintIdDetailsStringFunction(Some(DataType::SAMPLE))?;
        let by_sample = FP::mergeFingerprintsBy(Some(&groups), Some(&by))?;
        let mut result = SampleMap::default();
        for (id, fp) in by_sample {
            let key = id.borrow().sample.as_deref().cloned();
            if result.contains(&key) {
                return Err(
                    exceptions::error("java.lang.IllegalStateException", "Duplicate key").into(),
                );
            }
            result.put(key, fp);
        }
        Ok(result)
    }
    pub fn checkFingerprints(
        &self,
        sam_files: &[PathBuf],
        genotype_files: &[PathBuf],
        sample: Option<&str>,
        ignore_groups: bool,
    ) -> NativeResult<Vec<FingerprintResults>> {
        let expected = self.expected(genotype_files, sample)?;
        let mut out = Vec::new();
        for path in sam_files {
            let groups = self.fingerprintSamFile(path, None, false, &seq)?;
            if ignore_groups {
                let fp = FP::new(sample.map(text), source(path), None);
                for (_, group) in groups {
                    fp.merge(Some(&group))?;
                }
                out.push(self.compare(path, None, sample.map(text), &fp, &expected)?);
            } else {
                for (id, fp) in groups {
                    let id = id.borrow();
                    out.push(self.compare(
                        path,
                        id.platformUnit.clone(),
                        id.sample.clone(),
                        &fp,
                        &expected,
                    )?);
                }
            }
        }
        Ok(out)
    }
    fn expected(&self, files: &[PathBuf], sample: Option<&str>) -> NativeResult<Vec<Rc<FP>>> {
        let mut out = Vec::new();
        for p in files {
            out.extend(
                self.loadFingerprints(p, None, false, sample)?
                    .values()
                    .cloned(),
            );
        }
        if out.is_empty() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                format!("Could not find any fingerprints in: {}", paths(files)),
            )
            .into());
        }
        Ok(out)
    }
    fn compare(
        &self,
        path: &Path,
        rg: Option<Text>,
        sample: Option<Text>,
        fp: &FP,
        expected: &[Rc<FP>],
    ) -> NativeResult<FingerprintResults> {
        let results = FingerprintResults::new(source(path), name(rg), name(sample));
        for group in expected {
            results.addResults(Some(Rc::new(Self::calculateMatchResults(
                fp,
                group,
                self.pLossofHet,
            )?)))?;
        }
        Ok(results)
    }
    pub fn checkFingerprintsFromPaths(
        &self,
        files: &[PathBuf],
        expected_files: &[PathBuf],
        sample: Option<&str>,
        expected_sample: Option<&str>,
    ) -> NativeResult<Vec<FingerprintResults>> {
        let expected = self.expected(expected_files, expected_sample)?;
        let mut out = Vec::new();
        for path in files {
            let fps = self.loadFingerprints(path, None, false, sample)?;
            if fps.is_empty() {
                return Err(exceptions::error(
                    "java.lang.IllegalStateException",
                    format!(
                        "Found no fingerprints in observed genotypes file: {}",
                        paths(files)
                    ),
                )
                .into());
            }
            for fp in fps.values() {
                out.push(self.compare(path, None, fp.getSample(), fp, &expected)?);
            }
        }
        Ok(out)
    }
    pub fn calculateMatchResults(
        observed: &FP,
        expected: &FP,
        loh: f64,
    ) -> NativeResult<MatchResults> {
        Self::calculateMatchResultsWithOptions(observed, expected, loh, true, true)
    }
    pub fn calculateMatchResultsDefault(
        observed: &FP,
        expected: &FP,
    ) -> NativeResult<MatchResults> {
        Self::calculateMatchResults(observed, expected, 0.)
    }
    pub fn calculateMatchResultsWithOptions(
        observed: &FP,
        expected: &FP,
        loh: f64,
        calculate_loci: bool,
        tumor: bool,
    ) -> NativeResult<MatchResults> {
        let mut rows = calculate_loci.then(Vec::new);
        let (mut same, mut swap, mut tn, mut nt) = (0., 0., 0., 0.);
        for (_, second) in expected.entries() {
            let b = second.getHaplotype().ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing haplotype")
            })?;
            let Some(first) = observed.lookup(&b) else {
                continue;
            };
            let t1 = tumor
                .then(|| Tumor::new(Some(first.clone()), loh))
                .transpose()?;
            let t2 = tumor
                .then(|| Tumor::new(Some(second.clone()), loh))
                .transpose()?;
            let snp = second.getRepresentativeSnp()?;
            if let Some(loci) = &mut rows {
                let external = second.getMostLikelyGenotype(snp.as_deref())?;
                let entry = LocusResult::new(
                    snp.clone(),
                    Some(external),
                    Some(first.getMostLikelyGenotype(snp.as_deref())?),
                    first.getObsAllele1(),
                    first.getObsAllele2(),
                    first.getLodMostProbableGenotype()?,
                    first.shiftedLogEvidenceProbabilityGivenOtherEvidence(Some(&*second))?,
                    first.shiftedLogEvidenceProbability()?,
                    if let Some(t) = &t1 {
                        t.shiftedLogEvidenceProbabilityGivenOtherEvidence(Some(&*second))?
                            - t.shiftedLogEvidenceProbability()?
                    } else {
                        0.
                    },
                    if let Some(t) = &t2 {
                        first.shiftedLogEvidenceProbabilityGivenOtherEvidence(Some(t))?
                            - first.shiftedLogEvidenceProbability()?
                    } else {
                        0.
                    },
                );
                loci.push(Some(Rc::new(entry)));
            }
            if first.hasEvidence()? && second.hasEvidence()? {
                same += first.shiftedLogEvidenceProbabilityGivenOtherEvidence(Some(&*second))?;
                swap += first.shiftedLogEvidenceProbability()?
                    + second.shiftedLogEvidenceProbability()?;
                if let (Some(t1), Some(t2)) = (&t1, &t2) {
                    tn += t1.shiftedLogEvidenceProbabilityGivenOtherEvidence(Some(&*second))?
                        - t1.shiftedLogEvidenceProbability()?
                        - second.shiftedLogEvidenceProbability()?;
                    nt += t2.shiftedLogEvidenceProbabilityGivenOtherEvidence(Some(&*first))?
                        - t2.shiftedLogEvidenceProbability()?
                        - first.shiftedLogEvidenceProbability()?;
                }
            }
        }
        Ok(MatchResults::new(
            expected.getSource(),
            name(expected.getSample()),
            same,
            swap,
            tn,
            nt,
            rows.as_deref().map(LocusCollection::Values),
        )?)
    }
    pub fn fingerprintFilesLegacy(
        &self,
        files: &[PathBuf],
        threads: i32,
        wait: i32,
        unit: TimeUnit,
    ) -> NativeResult<ReadGroupMap> {
        self.fingerprintFiles(files, None, Some(false), threads, wait, Some(unit))
    }
    // Equivalence: EQP-FINGERPRINT-FILES
    /// The job that Java submits for a file, up to `retval.putAll`. `read` is the number of files that
    /// have been read before.
    fn fingerprintFile(
        &self,
        p: &Path,
        indices: Option<&HashMap<OsString, PathBuf>>,
        force: Option<bool>,
        read: usize,
    ) -> NativeResult<ReadGroupMap> {
        log().debugLazy(|| format!("Processed file: {} ({read})", uri_text(p)));
        let index = indices.and_then(|x| x.get(p.as_os_str()));
        if index.is_some() {
            log().infoLazy(|| format!("Using explicit index provided for {}", path_text(p)));
        } else if indices.is_some() {
            log().warnLazy(|| {
                let p = path_text(p);
                format!("Index map file provided, but no explicit index provided for {p}")
            });
        }
        let index = index.map(PathBuf::as_path);
        let force = force.ok_or_else(|| {
            exceptions::error("java.lang.NullPointerException", "forceIndex is null")
        })?;
        let fingerprints = if super::check_fingerprint::CheckFingerprint::fileContainsReads(p) {
            self.fingerprintSamFile(p, index, force, &seq)
        } else {
            self.fingerprintVcfWithIndex(p, index, force)
        };
        let fingerprints = fingerprints.inspect_err(|e| {
            let class = "htsjdk.samtools.util.SequenceUtil$SequenceListsDifferException";
            if exceptions::is_instance(&**e, class) {
                log().errorLazy(|| format!("file {} caused an exception", path_text(p)));
            }
        })?;
        if fingerprints.is_empty() {
            log().warnLazy(|| format!("No fingerprint data was found in file:{}", path_text(p)));
        }
        Ok(fingerprints)
    }
    // Equivalence: EQP-FINGERPRINT-FILES
    pub fn fingerprintFiles(
        &self,
        files: &[PathBuf],
        indices: Option<&HashMap<OsString, PathBuf>>,
        force: Option<bool>,
        threads: i32,
        _wait: i32,
        unit: Option<TimeUnit>,
    ) -> NativeResult<ReadGroupMap> {
        if threads <= 0 {
            return Err(exceptions::without_message("java.lang.IllegalArgumentException").into());
        }
        if unit.is_none() {
            return Err(
                exceptions::error("java.lang.NullPointerException", "time unit is null").into(),
            );
        }
        if files.is_empty() {
            log().infoLazy(|| "Processed files. 0 fingerprints found in map.");
            return Ok(Vec::new());
        }
        // Every job runs, also after one that failed, and prints its messages. Take the results in
        // the order of the files, with at most one that waits for each worker.
        let logical = files.len().min(threads as usize);
        // The draws of a limit, the warning about the first occurrence of a file and the number of
        // files in a DEBUG line must not depend on the job that ran first.
        let debug = Log::isEnabled(LogLevel::DEBUG);
        let workers = if self.locusMaxReads > 0
            || debug
            || self.validationStringency == ValidationStringency::LENIENT
        {
            1
        } else {
            logical.min(parallelism::threads())
        };
        // A DEBUG line has the number of files that were done when its job began: the jobs of so
        // many threads begin together.
        let together = if debug { logical.min(8) } else { 1 };
        let _reserved = parallelism::reserve(workers - 1);
        let image = WorkerMap::snapshot(self)?;
        let blocks = Blocks::of(self);
        let mut map = ConcurrentHashMap::with_initial_capacity(files.len());
        let mut failure = None;
        std::thread::scope(|scope| -> NativeResult<()> {
            let mut channels = Vec::with_capacity(workers);
            for worker in 0..workers {
                let (send, receive) = sync_channel(0);
                channels.push(receive);
                let image = &image;
                scope.spawn(move || {
                    let Ok(checker) = image.checker() else { return };
                    let blocks = Blocks::of(&checker);
                    // Only a single worker knows how many files are done.
                    let (mut read, mut begun) = (0, 0);
                    for ix in (worker..files.len()).step_by(workers) {
                        if ix.is_multiple_of(together) {
                            begun = read;
                        }
                        let held = (workers > 1).then(held_messages::hold);
                        let task = checker
                            .fingerprintFile(&files[ix], indices, force, begun)
                            .and_then(|rows| {
                                rows.into_iter()
                                    .map(|row| Packet::pack(row, &blocks))
                                    .collect::<NativeResult<Vec<_>>>()
                            })
                            .map_err(|e: Box<dyn std::error::Error>| exceptions::of(&*e));
                        read += usize::from(task.is_ok());
                        let lines = held.map(|held| held.take()).unwrap_or_default();
                        if send.send((task, lines)).is_err() {
                            return;
                        }
                    }
                });
            }
            let mut read = 0usize;
            for (ix, path) in files.iter().enumerate() {
                let (task, lines) = channels[ix % workers]
                    .recv()
                    .map_err(|_| exceptions::picard_error("Failed to fingerprint"))?;
                lines.into_iter().for_each(HeldMessage::print);
                let rows = match task {
                    Ok(rows) => rows,
                    Err(e) => {
                        failure.get_or_insert_with(|| failed_execution(e));
                        continue;
                    }
                };
                read += 1;
                if read.is_multiple_of(100) {
                    log().infoLazy(|| format!("Processed {read} out of {}", files.len()));
                }
                let rows = rows
                    .into_iter()
                    .map(|packet| packet.restore(&blocks, source(path)))
                    .collect::<NativeResult<Vec<_>>>()?;
                map.put_all(rows.into_iter());
            }
            Ok(())
        })?;
        if let Some(error) = failure {
            return Err(error.into());
        }
        log().infoLazy(|| {
            format!(
                "Processed files. {} fingerprints found in map.",
                map.iter().count()
            )
        });
        Ok(map
            .iter()
            .map(|(id, fp)| (Rc::new(RefCell::new(id.clone())), fp.clone()))
            .collect())
    }
    // Equivalence: EQP-FINGERPRINT-COPIES
    /// Runs a computation for each fingerprint of this checker on at most `threads` threads of
    /// their own. They work on copies, since a fingerprint cannot leave its thread. A result is
    /// missing if the computation failed, and then maybe also for later fingerprints. The caller
    /// does the first of these itself and gets its error.
    pub(super) fn onCopies<T: Send>(
        &self,
        fingerprints: &[FingerprintEntry],
        threads: usize,
        run: impl Fn(&FP) -> NativeResult<T> + Sync,
    ) -> NativeResult<Vec<Option<T>>> {
        let image = WorkerMap::snapshot(self)?;
        let results = Mutex::new(fingerprints.iter().map(|_| None).collect::<Vec<_>>());
        let failed = AtomicBool::new(false);
        let (sender, receiver) = sync_channel::<(usize, Packet, Option<ResolvedPath>)>(threads);
        // Only the workers hold the receiver, so that sending fails if none is left.
        let receiver = Arc::new(Mutex::new(receiver));
        std::thread::scope(|scope| {
            for _ in 0..threads.min(fingerprints.len()) {
                let receiver = receiver.clone();
                let (image, results, failed, run) = (&image, &results, &failed, &run);
                let work = move || {
                    let Ok(checker) = image.checker() else { return };
                    let blocks = Blocks::of(&checker);
                    let next = || locked(&receiver).recv();
                    while let Ok((index, packet, source)) = next() {
                        let copy = packet.restore(&blocks, source.map(Rc::new));
                        match copy.and_then(|(_, fp)| run(&fp)) {
                            Ok(result) => locked(results)[index] = Some(result),
                            Err(_) => failed.store(true, AtomicOrdering::Relaxed),
                        }
                    }
                };
                if std::thread::Builder::new()
                    .spawn_scoped(scope, work)
                    .is_err()
                {
                    break;
                }
            }
            drop(receiver);
            let blocks = Blocks::of(self);
            for (index, entry) in fingerprints.iter().enumerate() {
                let Ok(packet) = Packet::pack(entry.clone(), &blocks) else {
                    break;
                };
                let source = entry.1.getSource().as_deref().cloned();
                if failed.load(AtomicOrdering::Relaxed)
                    || sender.send((index, packet, source)).is_err()
                {
                    break;
                }
            }
            drop(sender);
        });
        Ok(results.into_inner().unwrap_or_else(PoisonError::into_inner))
    }
}
/// No lock of this file is held while something can panic.
fn locked<T>(mutex: &Mutex<T>) -> MutexGuard<'_, T> {
    mutex.lock().unwrap_or_else(PoisonError::into_inner)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::analysis::single_pass_sam_program::tests::Lines;
    use crate::picard::fingerprint::calculate_fingerprint_metrics::CalculateFingerprintMetrics;
    use commons_math::random::MersenneTwister;
    use ruhtsjdk::htsjdk::tribble::util::RunningStat;
    use std::fmt::Write;

    #[test]
    fn crowded_bucket_preserves_distinct_ids_and_replaces_equal_keys() {
        let mut map = IdMap::default();
        let mut expected = Vec::new();
        let mut hashes = Vec::new();
        for i in 0..16 {
            // Each pair has the same String.hashCode(), as do all concatenations.
            let library = (0..4)
                .map(|bit| if i & (1 << bit) == 0 { "Aa" } else { "BB" })
                .collect::<String>();
            let mut group = SAMReadGroupRecord::new(i.to_string());
            group.setPlatformUnit(Some("unit.1"));
            group.setLibrary(Some(&library));
            let id = Id::from_group(Some(&group), None).unwrap();
            hashes.push(id.hashCode());
            let fp = Rc::new(FP::new(None, None, None));
            assert_eq!(map.put(id, fp.clone()), i);
            expected.push(fp);
        }
        assert!(hashes.iter().all(|&h| h == hashes[0]));
        assert!(!map.order.order_is_determined());
        // Picard with equal identity hashes (-XX:hashCode=2).
        let order = [3, 0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15];
        let first = map.entries[0].0.clone();
        expected[0] = Rc::new(FP::new(None, None, None));
        assert_eq!(map.put(first.borrow().clone(), expected[0].clone()), 0);
        let entries = map.values();
        assert_eq!(entries.len(), 16);
        for (index, (id, fingerprint)) in order.into_iter().zip(entries) {
            assert!(Rc::ptr_eq(&fingerprint, &expected[index]));
            if index == 0 {
                assert!(Rc::ptr_eq(&id, &first));
            }
        }
    }

    #[test]
    fn only_crowded_buckets_with_identity_ties_warn_once() {
        // Each child starts with a fresh process-wide warning guard.
        const PROBE: &str = "FINGERPRINT_ORDER_PROBE";
        if let Some(mode) = std::env::var_os(PROBE) {
            id_order(&[0; 10]); // Equal hashes, still a list.
            let distinct: [i32; 16] = std::array::from_fn(|i| i as i32 * 64);
            id_order(&distinct); // Same crowded bucket, distinct hashes.
            if mode == "ties" {
                id_order(&[0; 11]);
                id_order(&[0; 16]);
            }
            return;
        }
        for (mode, expected) in [("determined", 0), ("ties", 1)] {
            let child = std::process::Command::new(std::env::current_exe().unwrap())
                .args([
                    "only_crowded_buckets_with_identity_ties_warn_once",
                    "--nocapture",
                ])
                .env(PROBE, mode)
                .output()
                .unwrap();
            let stderr = String::from_utf8(child.stderr).unwrap();
            assert!(child.status.success(), "{stderr}");
            assert_eq!(
                stderr.matches("Some entries have equal hash codes").count(),
                expected,
                "{stderr}"
            );
        }
    }

    #[test]
    fn identity_ties_with_another_hash_in_the_same_bin() {
        // The distinct hash makes the direction of insertion observable.
        let mut hashes = [64; 12];
        hashes[0] = 0;
        assert_eq!(id_order(&hashes), [4, 0, 11, 1, 2, 3, 5, 6, 7, 8, 9, 10]);
    }

    #[test]
    fn identity_ties_when_a_crowded_bucket_splits() {
        // HashMap with -XX:hashCode=2. The first key moves to a separate
        // bucket at 49 or 385 entries. The remaining tail stays in order.
        for (n, hash, front) in [
            (49, 64, &[16, 15, 7, 3][..]),
            (385, 512, &[128, 127, 63, 31, 15, 7, 3][..]),
        ] {
            let mut hashes = vec![0; n];
            hashes[0] = hash;
            let mut expected = front.to_vec();
            expected.extend((1..n).filter(|i| !front.contains(i)));
            expected.push(0);
            assert_eq!(id_order(&hashes), expected);
        }
    }

    /// SplitMix64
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

        /// Blocks of one to three variants. The second and the third have the first as anchor.
        /// With `twice`, the second name of some blocks also has another place, often that of a
        /// variant of another block. The later line replaces the SNP of the earlier one, which
        /// stays the first of its block if no other is before it.
        fn haplotypes(&mut self, twice: bool) -> (String, Vec<[usize; 2]>) {
            let mut text = "@HD\tVN:1.6\n@SQ\tSN:c0\tLN:400\n@SQ\tSN:c1\tLN:400\n".to_owned();
            text += "#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS\n";
            let mut places = Vec::<[usize; 2]>::new();
            let mut lines = String::new();
            for contig in 0..2 {
                let start = places.len();
                let mut position = 5;
                for block in 0..4 {
                    let maf = self.pick(&["0.1", "0.25", "0.5", "0.333"]);
                    let size = 1 + self.below(3);
                    if twice && size > 1 && self.below(2) == 0 {
                        let earlier = places.len() - start;
                        let lost = match self.below(earlier + 4) {
                            i if i < earlier => vec![places[start + i][1]],
                            i if i == earlier => vec![1],
                            i if i == earlier + 1 => vec![399],
                            // Two such blocks are equal.
                            _ => vec![1, 399],
                        };
                        for place in lost {
                            let names =
                                format!("s{contig}{block}1\tA\tC\t{maf}\ts{contig}{block}0");
                            writeln!(text, "c{contig}\t{place}\t{names}\t").unwrap();
                        }
                    }
                    for i in 0..size {
                        position += 1 + self.below(30);
                        let anchor = if i > 0 {
                            format!("s{contig}{block}0")
                        } else {
                            String::new()
                        };
                        let line = format!(
                            "c{contig}\t{position}\ts{contig}{block}{i}\tA\tC\t{maf}\t{anchor}\t"
                        );
                        writeln!(lines, "{line}").unwrap();
                        places.push([contig, position]);
                    }
                }
            }
            (text + &lines, places)
        }

        fn sam(&mut self) -> String {
            let order = self.pick(&["coordinate", "coordinate", "coordinate", "unsorted"]);
            let mut text = format!("@HD\tVN:1.6\tSO:{order}\n@SQ\tSN:c0\tLN:400\n");
            // Another dictionary is refused.
            let length = if self.below(15) == 0 { 399 } else { 400 };
            writeln!(text, "@SQ\tSN:c1\tLN:{length}").unwrap();
            let groups = self.below(4);
            for i in 0..groups {
                let sample = self.pick(&["\tSM:a", "\tSM:b", "\tSM:a", ""]);
                let unit = self.pick(&["\tPU:x.1.ACGT", "\tPU:x.2", "\tPU:odd", ""]);
                writeln!(text, "@RG\tID:g{i}\tLB:l{}{sample}{unit}", self.below(2)).unwrap();
            }
            let mut starts: Vec<_> = (0..self.pick(&[0, 3, 30, 60]))
                .map(|_| (self.below(2), 1 + self.below(330)))
                .collect();
            starts.sort();
            for (i, (contig, start)) in starts.into_iter().enumerate() {
                let bases: String = (0..60)
                    .map(|_| self.pick(&['A', 'C', 'C', 'A', 'G']))
                    .collect();
                let quality: String = (0..60).map(|_| self.pick(&['I', '5', '#', '<'])).collect();
                let flags = self.pick(&[0, 0, 16, 1024, 256]);
                let group = match self.below(40) {
                    0 => String::new(),
                    _ if groups == 0 => String::new(),
                    _ => format!("\tRG:Z:g{}", self.below(groups)),
                };
                let name = i / self.pick(&[1, 1, 2]);
                let fields = format!("r{name}\t{flags}\tc{contig}\t{start}\t60\t60M\t*\t0\t0");
                writeln!(text, "{fields}\t{bases}\t{quality}{group}").unwrap();
            }
            text
        }

        fn vcf(&mut self, places: &[[usize; 2]]) -> String {
            let mut text = "##fileformat=VCFv4.2\n##contig=<ID=c0,length=400>\n".to_owned();
            text += "##contig=<ID=c1,length=400>\n";
            for (key, kind) in [("GT", "String"), ("PL", "Integer"), ("GL", "Float")] {
                let number = if key == "GT" { "1" } else { "G" };
                writeln!(
                    text,
                    "##FORMAT=<ID={key},Number={number},Type={kind},Description=\"d\">"
                )
                .unwrap();
            }
            let samples = self.below(3) + 1;
            text += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
            (0..samples).for_each(|i| write!(text, "\tv{i}").unwrap());
            text.push('\n');
            for [contig, position] in places {
                if self.below(4) == 0 {
                    continue;
                }
                let alleles = self.pick(&["A\tC", "C\tA", "A\tC", "A\tG", "A\t."]);
                let format = self.pick(&["GT", "GT:PL", "GT:PL", "GT:GL"]);
                write!(
                    text,
                    "c{contig}\t{position}\t.\t{alleles}\t.\t.\t.\t{format}"
                )
                .unwrap();
                for _ in 0..samples {
                    let called = !alleles.ends_with('.');
                    let genotype = self.pick(&["0/0", "0/1", "1/1", "./.", "0|1"]);
                    text += "\t";
                    text += if called { genotype } else { "0/0" };
                    if format != "GT" && called {
                        let numbers = [0; 3].map(|_| self.below(60));
                        let numbers = match format {
                            "GT:PL" => numbers.map(|n| n.to_string()),
                            _ => numbers.map(|n| format!("-{}.{n}", n / 7)),
                        };
                        write!(text, ":{}", numbers.join(",")).unwrap();
                    }
                }
                text.push('\n');
            }
            text
        }
    }

    /// Everything that a caller can ask for, numbers as bits
    fn describe(map: ReadGroupMap) -> Vec<String> {
        let bits = |values: &[f64]| values.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        let describe = |(id, print): FingerprintEntry| {
            let mut text = format!("{id:?} {:?} {:?}", print.getSample(), print.getInfo());
            write!(
                text,
                " {:?}",
                print.getPrintableId().map(|id| id.to_string())
            )
            .unwrap();
            for (block, model) in print.entries() {
                let own = Rc::ptr_eq(&block, &model.getHaplotype().unwrap());
                let snp = model.getRepresentativeSnp().unwrap().unwrap();
                write!(
                    text,
                    "\n{own} {} {:?} {}",
                    model.model_class(),
                    snp.getName(),
                    snp.getPos()
                )
                .unwrap();
                write!(text, " {:?}", model.sequence_counts()).unwrap();
                write!(text, " {:?}", model.getObsAllele1()).unwrap();
                for values in [
                    model.getLogLikelihoods(),
                    model.getLikelihoods(),
                    model.getPosteriorProbabilities(),
                ] {
                    write!(text, " {:?}", values.map(|v| bits(&*v.borrow()))).unwrap();
                }
            }
            text
        };
        map.into_iter().map(describe).collect()
    }

    /// The messages of an error and of all its causes
    fn causes(error: &(dyn std::error::Error + 'static)) -> Vec<String> {
        let errors = std::iter::successors(Some(error), |error| error.source());
        errors.map(ToString::to_string).collect()
    }

    /// Java with one thread, without packets
    fn in_turn(checker: &FingerprintChecker, files: &[PathBuf]) -> NativeResult<ReadGroupMap> {
        let mut map = ConcurrentHashMap::with_initial_capacity(files.len());
        for file in files {
            let entries = if file.extension().is_some_and(|kind| kind == "sam") {
                checker.fingerprintSamFile(file, None, false, &seq)
            } else {
                checker.fingerprintVcfWithIndex(file, None, false)
            };
            let entries =
                entries.map_err(|e| failed_execution(exceptions::throwable(&*e).unwrap()))?;
            map.put_all(
                entries
                    .into_iter()
                    .map(|(id, print)| (id.borrow().clone(), print)),
            );
        }
        Ok(map
            .iter()
            .map(|(id, print)| (Rc::new(RefCell::new(id.clone())), print.clone()))
            .collect())
    }

    /// All fields of a fingerprint with the order in which its entries came. A block is named by its
    /// number
    fn state(fp: &FP, blocks: &Blocks) -> String {
        let mut text = format!(
            "{:?} {:?} {:?}",
            fp.getSample(),
            fp.getSource(),
            fp.getInfo()
        );
        for (number, block, model) in fp.numbered() {
            let own = model.getHaplotype().unwrap();
            let numbers = [&block, &own].map(|block| blocks.number(block).unwrap());
            let any = &*model as &dyn std::any::Any;
            let state = if let Some(model) = any.downcast_ref::<Seq>() {
                model.state()
            } else if let Some(model) = any.downcast_ref::<GL>() {
                model.state()
            } else {
                any.downcast_ref::<GT>().unwrap().state()
            };
            let class = model.model_class();
            write!(text, "\n{number} {numbers:?} {class} {state}").unwrap();
        }
        text
    }

    /// All fields but the map
    fn settings(checker: &FingerprintChecker) -> String {
        let FingerprintChecker {
            haplotypes: _,
            minimumBaseQuality,
            minimumMappingQuality,
            genotypingErrorRate,
            referenceFasta,
            validationStringency,
            allowDuplicateReads,
            pLossofHet,
            locusMaxReads,
            defaultSampleID,
            missingRGFiles,
        } = checker;
        format!(
            "{minimumBaseQuality} {minimumMappingQuality} {genotypingErrorRate} {referenceFasta:?} {validationStringency:?} {allowDuplicateReads} {pLossofHet} {locusMaxReads} {defaultSampleID:?} {:p}",
            Arc::as_ptr(missingRGFiles)
        )
    }

    /// A copy of the checker keeps what the original keeps, and so does a fingerprint on its way
    /// to the copy and back.
    fn check_copies(checker: &FingerprintChecker, fingerprints: &[FingerprintEntry]) {
        let copy = WorkerMap::snapshot(checker).unwrap().checker().unwrap();
        let both = [checker, &copy];
        assert_eq!(settings(&copy), settings(checker));
        let [map, same] = both.map(|checker| checker.haplotypes.borrow().state());
        assert_eq!(same, map);
        let [map, same] = both.map(|checker| {
            checker.haplotypes.borrow_mut().getIntervalList().unwrap();
            checker.haplotypes.borrow().state()
        });
        assert_eq!(same, map);
        let [header, same] = both.map(|checker| checker.haplotypes.borrow().getHeader().unwrap());
        assert!(*same.borrow() == *header.borrow());
        let [here, there] = both.map(Blocks::of);
        for entry in fingerprints {
            let expected = state(&entry.1, &here);
            let source = entry.1.getSource();
            let packet = Packet::pack(entry.clone(), &here).unwrap();
            let (id, fp) = packet.restore(&there, source.clone()).unwrap();
            assert_eq!(state(&fp, &there), expected);
            assert_eq!(format!("{id:?}"), format!("{:?}", entry.0.borrow()));
            let packet = Packet::pack((Rc::new(RefCell::new(id)), fp), &there).unwrap();
            let (_, fp) = packet.restore(&here, source).unwrap();
            assert_eq!(state(&fp, &here), expected);
        }
    }

    /// Fingerprints of a few random files, merged in one of the four ways, with their checker
    fn merged(
        random: &mut Random,
        folder: &Path,
        twice: bool,
    ) -> Option<(FingerprintChecker, ReadGroupMap)> {
        let (map, places) = random.haplotypes(twice);
        let map_file = folder.join("map.txt");
        std::fs::write(&map_file, map).unwrap();
        let files = (0..1 + random.below(4)).map(|i| {
            let file = folder.join(format!("{i}.{}", random.pick(&["sam", "vcf"])));
            let text = if file.extension().unwrap() == "sam" {
                random.sam()
            } else {
                random.vcf(&places)
            };
            std::fs::write(&file, text).unwrap();
            file
        });
        let files: Vec<_> = files.collect();
        let checker = FingerprintChecker::from_file(Some(&map_file)).unwrap();
        let found = checker.fingerprintFilesLegacy(&files, 1, 1, TimeUnit::Days);
        let by = random.pick(&[
            DataType::SAMPLE,
            DataType::READGROUP,
            DataType::LIBRARY,
            DataType::FILE,
        ]);
        let by = FP::getFingerprintIdDetailsStringFunction(Some(by)).unwrap();
        let merged = FP::mergeFingerprintsBy(Some(&found.ok()?), Some(&*by)).ok()?;
        check_copies(&checker, &merged);
        Some((checker, merged))
    }

    /// The self check and the mean of the trials as Java computes them
    fn all_of_every_trial(fp: &FP) -> NativeResult<[f64; 2]> {
        let mut random = MersenneTwister::from_i32(42);
        let mut trials = RunningStat::new();
        for _ in 0..CalculateFingerprintMetrics::NUMBER_OF_SAMPLING {
            let other = CalculateFingerprintMetrics::randomizeFingerprint(fp, &mut random)?;
            trials.push(FingerprintChecker::calculateMatchResultsDefault(fp, &other)?.getLOD());
        }
        let own = FingerprintChecker::calculateMatchResultsDefault(fp, fp)?.getLOD();
        Ok([own, own - trials.mean()])
    }

    #[test]
    fn trials_and_threads_give_the_metrics_of_complete_trials_in_turn() {
        let mut random = Random(2);
        let folder = std::env::temp_dir().join(format!("trials-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        let (mut prints, mut several, mut failed, mut lost) = (0, 0, 0, 0);
        for round in 0..200 {
            let twice = round % 2 == 1;
            let Some((checker, mut merged)) = merged(&mut random, &folder, twice) else {
                continue;
            };
            // One without sites has no metrics. A block from another map cannot go to a thread.
            for block in [None, Some(HaplotypeBlock::new(0.25))] {
                if random.below(3) > 0 {
                    continue;
                }
                let fp = FP::new(Some(text("other")), None, None);
                if let Some(mut block) = block {
                    let chrom = Some(Rc::new("c2".into()));
                    let snp = NativeSnp::new(None, chrom, 7, b'A', b'C', 0.25, None).unwrap();
                    block.addSnp(Some(Rc::new(snp))).unwrap();
                    let model = Seq::new(Some(Rc::new(RefCell::new(block))));
                    fp.add(Some(Rc::new(model))).unwrap();
                }
                let entry = (Rc::new(RefCell::new(Id::new())), Rc::new(fp));
                merged.insert(random.below(merged.len() + 1), entry);
            }
            for (_, fp) in &merged {
                if let Ok(metrics) = CalculateFingerprintMetrics::getFingerprintMetrics(fp) {
                    let found = [metrics.LOD_SELF_CHECK, metrics.DISCRIMINATORY_POWER];
                    let expected = all_of_every_trial(fp).unwrap();
                    assert_eq!(found.map(f64::to_bits), expected.map(f64::to_bits));
                    prints += 1;
                }
            }
            let metrics = |threads| {
                let result = CalculateFingerprintMetrics::allMetrics(&checker, &merged, threads);
                let show = |rows: Vec<_>| rows.iter().map(|row| format!("{row:?}")).collect();
                result.map(show).map_err(|e| causes(&*e))
            };
            let expected: Result<Vec<String>, _> = metrics(1);
            for threads in [2, 3, 8] {
                assert_eq!(
                    metrics(threads),
                    expected,
                    "round {round}, {threads} threads"
                );
            }
            several += usize::from(expected.is_ok() && merged.len() > 1);
            failed += usize::from(expected.is_err() && merged.len() > 1);
            let strange = |text: &String| text.contains("does not belong to haplotype");
            lost += usize::from(expected.is_err_and(|e| e.iter().any(strange)));
        }
        std::fs::remove_dir_all(folder).unwrap();
        assert!(prints > 100, "{prints}");
        assert!(several > 15 && failed > 5, "{several} {failed}");
        assert!(lost > 5, "{lost}");
    }

    /// The name rsX comes twice in a block. The second SNP replaces the first one, which stays the
    /// first of the block. In the second map another block has a SNP at the place of the first one.
    #[test]
    fn threads_fail_at_a_block_without_its_first_snp() {
        let folder = std::env::temp_dir().join(format!("first-snp-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        let header = "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:400\n@SQ\tSN:chr2\tLN:400\n";
        let block = [
            "200\trsA\tA\tC\t0.3",
            "100\trsX\tA\tG\t0.3\trsA",
            "300\trsX\tA\tG\t0.3\trsA",
        ];
        let other = [
            "chr1\t100\trsR\tA\tG\t0.05\n",
            "chr2\t300\trsN\tC\tT\t0.2\n",
        ];
        let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\tS2\n";
        let genotypes = "GT\t0/0\t0/1\t1/1";
        let likelihoods = "GT:PL\t0/0:0,30,60\t0/1:30,0,30\t1/1:60,30,0";
        for (others, calls) in [
            (&other[1..], genotypes),
            (&other[1..], likelihoods),
            (&other[..], genotypes),
            (&other[..], likelihoods),
        ] {
            let map: String = block.iter().map(|line| format!("chr1\t{line}\n")).collect();
            let map_file = folder.join("map.txt");
            std::fs::write(&map_file, format!("{header}{map}{}", others.concat())).unwrap();
            let mut text = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=400>\n".to_owned();
            text += "##contig=<ID=chr2,length=400>\n";
            text += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n";
            text += "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"d\">\n";
            text += columns;
            if others.len() == 2 {
                writeln!(text, "chr1\t100\trsR\tA\tG\t.\t.\t.\t{calls}").unwrap();
            }
            writeln!(text, "chr1\t200\trsA\tA\tC\t.\t.\t.\t{calls}").unwrap();
            writeln!(text, "chr2\t300\trsN\tC\tT\t.\t.\t.\t{calls}").unwrap();
            let file = folder.join("in.vcf");
            std::fs::write(&file, text).unwrap();
            let mut checker = FingerprintChecker::from_file(Some(&map_file)).unwrap();
            checker.setReferenceFasta(Some(Path::new("not used")));
            let unit = TimeUnit::Days;
            let found = checker.fingerprintFilesLegacy(&[file], 1, 1, unit).unwrap();
            assert_eq!(found.len(), 3);
            check_copies(&checker, &found);
            for threads in [1, 2, 8] {
                let result = CalculateFingerprintMetrics::allMetrics(&checker, &found, threads);
                let message = "Snp chr1:100 does not belong to haplotype chr1[100-300].";
                let error = causes(&*result.map(|_| ()).unwrap_err());
                assert!(error[0].contains(message), "{threads} threads: {error:?}");
            }
        }
        std::fs::remove_dir_all(folder).unwrap();
    }

    /// The second SNP of the block replaces the first, which remains the representative one.
    #[test]
    fn a_trial_that_only_the_rows_can_stop_fails_as_in_java() {
        let snp = |pos| {
            let (name, chrom) = (Some(Rc::new("s".into())), Some(Rc::new("c".into())));
            Rc::new(NativeSnp::new(name, chrom, pos, b'A', b'C', 0.25, None).unwrap())
        };
        let block = Rc::new(RefCell::new(HaplotypeBlock::new(0.25)));
        block.borrow_mut().addSnp(Some(snp(3))).unwrap();
        block.borrow_mut().addSnp(Some(snp(5))).unwrap();
        let fp = FP::new(None, None, None);
        // This model has a SNP of its own, which is in the block.
        let model = GT::new(Some(snp(5)), Some(block), 0.5, 0.25, 0.125);
        fp.add(Some(Rc::new(model))).unwrap();
        let expected = causes(&*all_of_every_trial(&fp).unwrap_err());
        assert!(
            expected[0].contains("Snp c:3 does not belong"),
            "{expected:?}"
        );
        let found = CalculateFingerprintMetrics::getFingerprintMetrics(&fp);
        assert_eq!(causes(&*found.unwrap_err()), expected);
        let mut random = MersenneTwister::from_i32(42);
        let other = CalculateFingerprintMetrics::randomizeFingerprint(&fp, &mut random).unwrap();
        let short =
            FingerprintChecker::calculateMatchResultsWithOptions(&fp, &other, 0., false, false);
        assert!(short.is_ok());
    }

    #[test]
    fn threads_give_the_fingerprints_of_a_loop_over_the_files() {
        let mut random = Random(1);
        let folder = std::env::temp_dir().join(format!("fingerprints-{}", std::process::id()));
        let (lines, mut logged) = (Lines::new(), 0);
        std::fs::create_dir(&folder).unwrap();
        let mut classes = HashMap::new();
        let (mut failed, mut several, mut prints) = (0, 0, 0);
        for round in 0..90 {
            let (map, places) = random.haplotypes(round % 2 == 1);
            let map_file = folder.join("map.txt");
            std::fs::write(&map_file, map).unwrap();
            let mut files = Vec::new();
            for i in 0..random.below(7) {
                let reads = random.below(2) == 0;
                let file = folder.join(format!("{i}.{}", if reads { "sam" } else { "vcf" }));
                let text = if reads {
                    random.sam()
                } else {
                    random.vcf(&places)
                };
                std::fs::write(&file, text).unwrap();
                files.push(file);
            }
            if !files.is_empty() && random.below(6) == 0 {
                // The same file twice
                let file = files[random.below(files.len())].clone();
                files.push(file);
            }
            let mut checker = FingerprintChecker::from_file(Some(&map_file)).unwrap();
            checker.setValidationStringency(random.pick(&[
                ValidationStringency::SILENT,
                ValidationStringency::SILENT,
                ValidationStringency::SILENT,
                ValidationStringency::STRICT,
            ]));
            checker.setMinimumBaseQuality(random.pick(&[20, 0, 25]));
            checker.setMinimumMappingQuality(random.pick(&[10, 60, 61]));
            checker.setGenotypingErrorRate(random.pick(&[0.01, 0.2]));
            checker.setAllowDuplicateReads(random.below(2) == 0);
            checker.setDefaultSampleID(random.pick(&[Some("d"), None]).map(text));
            checker.setpLossofHet(random.pick(&[0.0, 0.3]));
            let copy = WorkerMap::snapshot(&checker).unwrap().checker().unwrap();
            assert_eq!(settings(&copy), settings(&checker));
            let show = |result: NativeResult<_>| result.map(describe).map_err(|e| causes(&*e));
            let expected = show(in_turn(&checker, &files));
            let (mut printed, folder) = (None, folder.to_str().unwrap());
            // Without the time
            let text = |line: String| line[line.find("Finger").unwrap_or(0)..].to_owned();
            for threads in [1, 2, 7] {
                let unit = Some(TimeUnit::Days);
                let before = lines.with(folder).len();
                let found = checker.fingerprintFiles(&files, None, Some(false), threads, 1, unit);
                let messages = lines.with(folder).into_iter().skip(before).map(text);
                let messages: Vec<_> = messages.collect();
                assert_eq!(show(found), expected, "round {round}, {threads} threads");
                logged += messages.len();
                // As many as with one thread, and in the same order, also if a file fails.
                let one = printed.get_or_insert_with(|| messages.clone());
                assert_eq!(&messages, one, "round {round}, {threads} threads");
            }
            match expected {
                Ok(found) => {
                    prints += found.len();
                    for class in found.iter().flat_map(|text| text.lines().skip(1)) {
                        let class = class.split(' ').nth(1).unwrap().to_owned();
                        *classes.entry(class).or_insert(0) += 1;
                    }
                }
                Err(first) => {
                    failed += 1;
                    assert!(first.len() > 2, "{first:?}");
                    let alone = |file: &PathBuf| in_turn(&checker, std::slice::from_ref(file));
                    let errors = files.iter().filter_map(|file| alone(file).err());
                    several += usize::from(errors.map(|e| causes(&*e)).any(|e| e != first));
                }
            }
        }
        std::fs::remove_dir_all(folder).unwrap();
        assert!(
            logged > 300 && classes.len() == 3 && classes.values().all(|&n| n > 50),
            "{logged} {classes:?}"
        );
        assert!(prints > 100, "{prints}");
        assert!(failed > 10 && several > 3, "{failed} {several}");
    }

    #[test]
    fn a_file_is_named_once_for_its_reads_without_a_group() {
        let folder = std::env::temp_dir().join(format!("read-groups-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        let mut random = Random(2);
        let (map, _) = random.haplotypes(false);
        let map_file = folder.join("map.txt");
        std::fs::write(&map_file, map).unwrap();
        let header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c0\tLN:400\n@SQ\tSN:c1\tLN:400\n";
        let mut text = header.to_owned();
        for start in [1, 2, 3] {
            let (bases, qualities) = ("A".repeat(300), "I".repeat(300));
            writeln!(
                text,
                "r{start}\t0\tc0\t{start}\t60\t300M\t*\t0\t0\t{bases}\t{qualities}"
            )
            .unwrap();
        }
        let files = ["a.sam", "b.sam"].map(|name| folder.join(name));
        for file in &files {
            std::fs::write(file, &text).unwrap();
        }
        let mut checker = FingerprintChecker::from_file(Some(&map_file)).unwrap();
        checker.setValidationStringency(ValidationStringency::LENIENT);
        let warnings = |checker: &FingerprintChecker, file| {
            let held = held_messages::hold();
            checker.fingerprintFile(file, None, Some(false), 0).unwrap();
            let messages = format!("{:?}", held.take());
            ["Found read with no readgroup: r1 ", "will be suppressed"]
                .map(|part| messages.matches(part).count())
        };
        // Two workers, and after them the checker that has made them
        let image = WorkerMap::snapshot(&checker).unwrap();
        let workers = [image.checker().unwrap(), image.checker().unwrap()];
        assert_eq!(warnings(&workers[0], &files[0]), [1, 1]);
        assert_eq!(warnings(&workers[0], &files[0]), [0, 0]);
        assert_eq!(warnings(&workers[1], &files[0]), [0, 0]);
        assert_eq!(warnings(&workers[1], &files[1]), [1, 1]);
        assert_eq!(warnings(&checker, &files[0]), [0, 0]);
        assert_eq!(warnings(&checker, &files[1]), [0, 0]);
        // A read without qualities
        std::fs::write(&files[0], text.replace(&"I".repeat(300), "*")).unwrap();
        let failed = checker.fingerprintFile(&files[0], None, Some(false), 0);
        let error = failed.err().unwrap();
        let class = exceptions::class_of(&*error);
        assert_eq!(class, Some("java.lang.ArrayIndexOutOfBoundsException"));
        // The same error through the workers
        for threads in [1, 2] {
            let unit = Some(TimeUnit::Days);
            let found = checker.fingerprintFiles(&files, None, Some(false), threads, 1, unit);
            let causes = causes(&*found.err().unwrap());
            let last = causes.last().unwrap();
            assert!(
                last.starts_with("java.lang.ArrayIndexOutOfBoundsException: Index "),
                "{threads} {causes:?}"
            );
        }
        std::fs::remove_dir_all(folder).unwrap();
    }
}
