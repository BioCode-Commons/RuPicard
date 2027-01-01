//! Port of `picard/fingerprint/FingerprintChecker.java` (owner: U-FP).
#![allow(non_snake_case)]
use super::fingerprint_id_details::{FingerprintIdDetails, Text};
use super::haplotype_map::HaplotypeMap as NativeMap;
use crate::picard::util::graph_utils::{GraphKey, map_order};
use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, SamReader, SortOrder,
        util::{IntervalList, SamLocusIterator, SequenceUtil},
    },
    variant::{
        variantcontext::{GenotypeLikelihoods, VariantContext},
        vcf::{VCFFileReader, VCFReader},
    },
};
use std::{cell::Cell, cmp::Ordering, collections::HashSet};

/// HashMap.put retains the first equal key. Only tree nodes with equal
/// full hashes of distinct keys depend on the VM's identity tie breaker.
/// Record those comparisons rather than inventing an identity hash.
#[derive(PartialEq)]
struct GroupKey<'a> {
    first: usize,
    hash: i32,
    identity_tie: Option<&'a Cell<bool>>,
}
impl GraphKey for GroupKey<'_> {
    fn graph_hash(&self) -> i32 {
        self.hash
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        if self.first != other.first
            && let Some(tie) = self.identity_tie
        {
            tie.set(true);
        }
        self.first.cmp(&other.first)
    }
}

/// The Boolean reports whether a VM-specific tree tie was encountered.
/// The diagnostic is true for equal full hashes of distinct keys in
/// a tree bin. Traversal then uses the insertion index. Do not infer
/// equivalence of downstream reports for this case before checking the
/// pending FingerprintChecker consumers of that traversal.
pub fn read_group_order(groups: &[SAMReadGroupRecord], file: Option<Text>) -> (Vec<usize>, bool) {
    let mut seen = HashSet::with_capacity(groups.len());
    let mut keys = Vec::new();
    let tie = Cell::new(false);
    for (first, group) in groups.iter().enumerate() {
        let id =
            FingerprintIdDetails::from_group(Some(group), file.clone()).expect("group is present");
        let hash = id.hashCode();
        if seen.insert(id) {
            keys.push(GroupKey {
                first,
                hash,
                identity_tie: Some(&tie),
            });
        }
    }
    let order = map_order(&keys)
        .into_iter()
        .map(|index| keys[index].first)
        .collect();
    (order, tie.get())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tree_bin_preserves_distinct_ids_and_replaces_equal_keys() {
        let mut map = IdMap::default();
        let mut expected = Vec::new();
        let mut groups = Vec::new();
        for i in 0..16 {
            // Each pair has the same String.hashCode(), as do all concatenations.
            let library = (0..4)
                .map(|bit| if i & (1 << bit) == 0 { "Aa" } else { "BB" })
                .collect::<String>();
            let mut group = SAMReadGroupRecord::new(i.to_string());
            group.setPlatformUnit(Some("unit.1"));
            group.setLibrary(Some(&library));
            let id = Id::from_group(Some(&group), None).unwrap();
            let fp = Rc::new(FP::new(None, None, None));
            assert_eq!(map.put(id, fp.clone()), i);
            expected.push(fp);
            groups.push(group);
        }
        let (order, tie) = read_group_order(&groups, None);
        assert!(tie);
        let first = map.entries[0].0.clone();
        expected[0] = Rc::new(FP::new(None, None, None));
        assert_eq!(map.put(first.borrow().clone(), expected[0].clone()), 0);
        let entries = map.values().unwrap();
        assert_eq!(entries.len(), 16);
        for (index, (id, fingerprint)) in order.into_iter().zip(entries) {
            assert!(Rc::ptr_eq(&fingerprint, &expected[index]));
            if index == 0 {
                assert!(Rc::ptr_eq(&id, &first));
            }
        }
    }

    #[test]
    fn order_retains_first_key() {
        let mut a = SAMReadGroupRecord::new("a");
        let mut b = SAMReadGroupRecord::new("b");
        a.setPlatformUnit(Some("unit.1"));
        b.setPlatformUnit(Some("unit.1"));
        assert_eq!(read_group_order(&[a, b], None), (vec![0], false));
    }
}

use super::{haplotype_block::HaplotypeBlock, snp::NativeSnp};
use crate::picard::util::graph_utils::map_order_with_capacity;
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};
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
struct Site {
    name: Option<JStr>,
    chrom: Option<JStr>,
    pos: i32,
    a: u8,
    b: u8,
    maf: f64,
}
struct WorkerMap {
    header: SAMFileHeader,
    blocks: Vec<(f64, Vec<Site>)>,
    minimum_base: i32,
    minimum_map: i32,
    rate: f64,
    reference: Option<PathBuf>,
    stringency: ValidationStringency,
    duplicates: bool,
    limit: i32,
    default_sample: Option<Text>,
}
impl WorkerMap {
    fn snapshot(checker: &FingerprintChecker) -> NativeResult<Self> {
        let map = checker.haplotypes.borrow();
        let header = map
            .getHeader()
            .ok_or("java.lang.NullPointerException: missing map header")?
            .borrow()
            .tryClone()?;
        let mut blocks = Vec::new();
        for b in map.getHaplotypes().values() {
            let b = b.ok_or("java.lang.NullPointerException: missing block")?;
            let block = b.borrow();
            let snps = block
                .getSnps()
                .values()
                .into_iter()
                .map(|s| Site {
                    name: s.getName().as_deref().cloned(),
                    chrom: s.getChrom().as_deref().cloned(),
                    pos: s.getPos(),
                    a: s.getAllele1(),
                    b: s.getAllele2(),
                    maf: s.getMaf(),
                })
                .collect();
            blocks.push((block.getMaf(), snps));
        }
        Ok(Self {
            header,
            blocks,
            minimum_base: checker.minimumBaseQuality,
            minimum_map: checker.minimumMappingQuality,
            rate: checker.genotypingErrorRate,
            reference: checker.referenceFasta.clone(),
            stringency: checker.validationStringency,
            duplicates: checker.allowDuplicateReads,
            limit: checker.locusMaxReads,
            default_sample: checker.defaultSampleID.clone(),
        })
    }
    fn checker(&self) -> NativeResult<FingerprintChecker> {
        let mut map = NativeMap::new(Rc::new(RefCell::new(self.header.tryClone()?)))?;
        for (maf, snps) in &self.blocks {
            let mut b = HaplotypeBlock::new(*maf);
            for s in snps {
                b.addSnp(Some(Rc::new(NativeSnp::new(
                    s.name.clone().map(Rc::new),
                    s.chrom.clone().map(Rc::new),
                    s.pos,
                    s.a,
                    s.b,
                    s.maf,
                    None,
                )?)))?;
            }
            map.addHaplotype(Some(Rc::new(RefCell::new(b))))?;
        }
        let mut checker = FingerprintChecker::new(Rc::new(RefCell::new(map)));
        checker.setMinimumBaseQuality(self.minimum_base);
        checker.setMinimumMappingQuality(self.minimum_map);
        checker.setGenotypingErrorRate(self.rate);
        checker.setReferenceFasta(self.reference.as_deref());
        checker.setValidationStringency(self.stringency);
        checker.setAllowDuplicateReads(self.duplicates);
        checker.setLocusMaxReads(self.limit);
        checker.setDefaultSampleID(self.default_sample.clone());
        Ok(checker)
    }
}
enum Evidence {
    Genotype([f64; 3]),
    Logs([f64; 3]),
    Reads([f64; 3], [i32; 3]),
}
struct Packet {
    id: Id,
    sample: Option<Text>,
    info: Option<Text>,
    calls: Vec<(JStr, i32, Evidence)>,
}
impl Packet {
    fn pack(entry: FingerprintEntry) -> NativeResult<Self> {
        let (id, fp) = entry;
        let mut calls = Vec::new();
        for (_, model) in fp.entries() {
            let snp = model
                .getRepresentativeSnp()?
                .ok_or("missing representative SNP")?;
            let chr = snp.getChrom().ok_or("missing chromosome")?;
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
                Evidence::Genotype(*p.getLikelihoods().borrow())
            } else {
                return Err("Unexpected model in fingerprint worker".into());
            };
            calls.push(((*chr).clone(), snp.getPos(), data));
        }
        Ok(Self {
            id: id.borrow().clone(),
            sample: fp.getSample(),
            info: fp.getInfo(),
            calls,
        })
    }
    fn restore(self, map: &NativeMap, file: &Path) -> NativeResult<(Id, Rc<FP>)> {
        let fp = Rc::new(FP::new(self.sample, source(file), self.info));
        for (chrom, pos, data) in self.calls {
            let b = map
                .getHaplotypeByLocus(Some(&chrom), pos)
                .ok_or("missing original block")?;
            let hp: SharedProbabilities = match data {
                Evidence::Genotype([aa, ab, bb]) => {
                    Rc::new(GT::new(map.getSnp(Some(&chrom), pos), Some(b), aa, ab, bb))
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
            fp.add(Some(hp))?;
        }
        Ok((self.id, fp))
    }
}
use super::{
    crosscheck_metric::DataType,
    fingerprint::{FingerprintEntry, MergeError, NativeFingerprint as FP, SharedProbabilities},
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
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    nio::picard_hts_path::ResolvedPath,
    util::{allele_subsetting_utils::AlleleSubsettingUtils, math_util},
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SAMFileHeader, SAMRecord, SamFiles, SamInputResource, SamReaderFactory,
    SamReaderFactoryOption, ValidationStringency, filter::SecondaryAlignmentFilter, util::Interval,
};
use rupicard_jdk::java::{
    io::file::path_uri,
    lang::{j_str::JStr, throwable::JavaException},
    util::{hash_map::StringValueMap, random::Random},
};
use std::{
    cell::RefCell,
    collections::HashMap,
    path::{Path, PathBuf},
    rc::Rc,
    sync::{Arc, LazyLock, Mutex},
};
pub type SampleMap = StringValueMap<Rc<FP>>;
pub type ReadGroupMap = Vec<FingerprintEntry>;
pub type ProbabilityMapper<'a> = dyn Fn(SharedBlock) -> NativeResult<SharedProbabilities> + 'a;
type Header = Rc<RefCell<SAMFileHeader>>;
type FpSource = Option<Rc<ResolvedPath>>;
fn source(p: &Path) -> FpSource {
    Some(Rc::new(ResolvedPath::Local(p.to_path_buf())))
}
fn text(s: &str) -> Text {
    Arc::new(s.into())
}
fn name(s: Option<Text>) -> Option<Rc<JStr>> {
    s.map(|s| Rc::new((*s).clone()))
}
fn merge_error(e: MergeError) -> Box<dyn std::error::Error> {
    match e {
        MergeError::Java(e) => e.into(),
        MergeError::Unsupported(e) => format!("Unsupported JDK operation: {e:?}").into(),
    }
}
fn seq(block: SharedBlock) -> NativeResult<SharedProbabilities> {
    Ok(Rc::new(Seq::new(Some(block))))
}
static RANDOM: LazyLock<Mutex<Random>> = LazyLock::new(|| Mutex::new(Random::new(42)));
#[derive(Default)]
struct IdMap {
    entries: ReadGroupMap,
    index: HashMap<Id, usize>,
}
impl IdMap {
    fn put(&mut self, id: Id, fp: Rc<FP>) -> usize {
        if let Some(&i) = self.index.get(&id) {
            self.entries[i].1 = fp;
            return i;
        }
        let i = self.entries.len();
        self.index.insert(id.clone(), i);
        self.entries.push((Rc::new(RefCell::new(id)), fp));
        i
    }
    fn values(self) -> NativeResult<ReadGroupMap> {
        let keys: Vec<_> = self
            .entries
            .iter()
            .enumerate()
            .map(|(first, (id, _))| GroupKey {
                first,
                hash: id.borrow().hashCode(),
                identity_tie: None,
            })
            .collect();
        let order = map_order(&keys);
        // A full-hash collision can change Java's iteration order, but does
        // not invalidate the map. Keep all distinct keys and the existing
        // encounter-index tie break used by read_group_order.
        Ok(order.into_iter().map(|i| self.entries[i].clone()).collect())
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
    missingRGFiles: RefCell<HashSet<PathBuf>>,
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
            missingRGFiles: RefCell::new(HashSet::new()),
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
            return Err(format!("picard.PicardException: Input VCF file {} has no index while user required index to proceed.",file.display()).into());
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
        let check=check.ok_or("java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"sequenceDictionaryToCheck\" is null")?;
        if check.size() < active.size() {
            return Err("htsjdk.samtools.util.SequenceUtil$SequenceListsDifferException: Dictionary on fingerprinted file smaller than that on Haplotype Database!".into());
        }
        SequenceUtil::assertSequenceDictionariesEqualWithPrefix(Some(&active),Some(check),true).map_err(|_|"picard.PicardException: Dictionary on fingerprinted file does not match dictionary in Haplotype Database.")?;
        Ok(())
    }
    fn getActiveDictionary(map: &NativeMap) -> NativeResult<SAMSequenceDictionary> {
        let header = map
            .getHeader()
            .ok_or("java.lang.NullPointerException: missing map header")?;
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
    // Genotype decoding can be lazy. Its Display implementation may contain
    // only the message, so match the outer exception type, never its text.
    fn genotyping_argument_error(
        error: &(dyn std::error::Error + 'static),
    ) -> Option<(String, Option<String>)> {
        use ruhtsjdk::htsjdk::variant::variantcontext::{
            AlleleError, GenotypeError, GenotypeLikelihoodsError, GenotypesContextError,
            VariantContextError,
        };
        let (class, message) = if let Some(e) = error.downcast_ref::<VariantContextError>() {
            (e.className(), e.getMessage().map(str::to_owned))
        } else if let Some(e) = error.downcast_ref::<GenotypesContextError>() {
            (e.className(), e.getMessage().map(str::to_owned))
        } else if let Some(e) = error.downcast_ref::<JavaException>() {
            (e.class, e.message.as_ref().map(|s| s.to_string_lossy()))
        } else if let Some(e) = error.downcast_ref::<GenotypeLikelihoodsError>() {
            (e.className(), e.getMessage())
        } else if let Some(e) = error.downcast_ref::<GenotypeError>() {
            (e.className(), Some(e.getMessage().to_owned()))
        } else {
            let e = error.downcast_ref::<AlleleError>()?;
            (e.className(), Some(e.getMessage().to_owned()))
        };
        matches!(
            class,
            "java.lang.IllegalArgumentException" | "java.lang.NumberFormatException"
        )
        .then(|| (class.to_owned(), message))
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
                let Some((class, message)) = Self::genotyping_argument_error(e.as_ref()) else {
                    return Err(e);
                };
                let path = file.ok_or(
                    r#"java.lang.NullPointerException: Cannot invoke "java.nio.file.Path.toUri()" because "source" is null"#,
                )?;
                let uri = path_uri(path)?;
                let trace = match message.as_deref() {
                    Some(m) => format!("{class}: {m}"),
                    None => class,
                };
                ruhtsjdk::htsjdk::samtools::util::Log::getInstance(
                    "picard.fingerprint.FingerprintChecker",
                )
                .warnWithThrowable(
                    &trace,
                    [format!(
                        "There was a genotyping error in File: {uri}\n{}",
                        message.as_deref().unwrap_or("null")
                    )],
                );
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
        snps.sort_by(|a, b| a.compareTo(Some(b)).expect("validated SNPs").cmp(&0));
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
            .ok_or("java.lang.NullPointerException: missing SNP")?;
        let Some(site) = AlleleSubsettingUtils::subsetVCToMatchSnp(vc, &snp)? else {
            return Ok(());
        };
        for a in site.getAlleles() {
            let bases = a.getBases();
            if bases.is_empty() {
                return Err(
                    "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0"
                        .into(),
                );
            }
            if bases.len() > 1 || ![snp.getAllele1(), snp.getAllele2()].contains(&bases[0]) {
                return Err(JavaException {
                    class: "java.lang.IllegalArgumentException",
                    message: Some("Alleles do not match between database and file".into()),
                }
                .into());
            }
        }
        for fp in fps.values() {
            let sample = fp.getSample().map(|x| x.to_string_lossy());
            let g = site
                .getGenotype(sample.as_deref())?
                .ok_or_else(|| JavaException {
                    class: "java.lang.IllegalArgumentException",
                    message: Some(
                        format!(
                            "Cannot find sample {} in provided file. ",
                            sample.as_deref().unwrap_or("null")
                        )
                        .into(),
                    ),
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
                .ok_or("java.lang.IllegalArgumentException: SAMFileHeader cannot be null.")?
                .borrow()
                .tryClone()?,
        );
        for fp in fps {
            for (_, model) in fp.entries() {
                let block = model
                    .getHaplotype()
                    .ok_or("java.lang.NullPointerException: missing block")?;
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
        output.values()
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
        let mut factory = SamReaderFactory::makeDefault();
        factory
            .enable([SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES])
            .referenceSequenceNullable(self.referenceFasta.as_deref())?;
        let reader = factory.openResource(input)?;
        if force && !reader.isQueryable() {
            return Err(format!("picard.PicardException: Input SAM file {} has no index while user required index to proceed.",file.display()).into());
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
        let header = reader
            .getFileHeader()
            .ok_or("java.lang.NullPointerException: missing SAM header")?;
        self.checkDictionaryGoodForFingerprinting(Some(header.getSequenceDictionary()))?;
        let sorted = self.haplotypes.borrow_mut().getIntervalList()?;
        let mut intervals = IntervalList::new(header.tryClone()?);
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
                fp.add(Some(mapper(
                    b.ok_or("java.lang.NullPointerException: missing block")?,
                )?))?;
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
                    format!(
                        "picard.PicardException: Unknown read group: {} in file: {}",
                        key.flatten().unwrap_or("null"),
                        file.display()
                    )
                })?;
                found = true;
                let read = record.getReadName();
                if used.contains(&read.map(str::to_owned)) {
                    continue;
                }
                let model = groups.entries[*ix]
                    .1
                    .lookup(
                        b.as_ref()
                            .ok_or("java.lang.NullPointerException: missing block")?,
                    )
                    .ok_or("java.lang.NullPointerException: missing sequence probabilities")?;
                let any = &*model as &dyn std::any::Any;
                let base = (row.getReadBase()? as u8).to_ascii_uppercase();
                let qual = row.getBaseQuality()?;
                if let Some(p) = any.downcast_ref::<Seq>() {
                    p.addToProbs(s.as_deref(), base, qual)?;
                } else if let Some(p) = any.downcast_ref::<Contam>() {
                    p.addToProbs(s.as_deref(), base, qual)?;
                } else {
                    return Err(format!("java.lang.ClassCastException: class {} cannot be cast to class picard.fingerprint.HaplotypeProbabilitiesFromSequence",model.model_class()).into());
                }
                used.insert(read.map(str::to_owned));
            }
        }
        if !found && order != SortOrder::coordinate {
            return Err(format!("picard.PicardException: Couldn't even find one locus with reads to fingerprint in file {}, which in addition isn't coordinate-sorted. Please sort the file and try again.",file.display()).into());
        }
        groups.values()
    }
    fn createUnknownFP(&self, file: &Path, record: &SAMRecord) -> NativeResult<Id> {
        let msg = format!(
            "Found read with no readgroup: {} in file: {}",
            record.getReadName().unwrap_or("null"),
            file.display()
        );
        if self.validationStringency == ValidationStringency::STRICT {
            return Err(format!("picard.PicardException: {msg}").into());
        }
        let uri = path_uri(file)?;
        let mut rg = SAMReadGroupRecord::new(format!("<UNKNOWN>:::{uri}"));
        rg.setLibrary(Some("<UNKNOWN>"));
        let sample = self.defaultSampleID.as_ref().map(|s| s.to_string_lossy());
        rg.setSample(sample.as_deref());
        rg.setPlatformUnit(Some("<UNKNOWN>.0.ZZZ"));
        if self.validationStringency != ValidationStringency::SILENT
            && self.missingRGFiles.borrow_mut().insert(file.to_owned())
        {
            eprintln!("{msg}\nfurther messages from this file will be suppressed");
        }
        Ok(Id::from_group(Some(&rg), Some(text(&uri)))?)
    }
    pub fn identifyContaminant(&self, file: &Path, contamination: f64) -> NativeResult<SampleMap> {
        let groups = self.fingerprintSamFileWithMapper(file, &|b| {
            Ok(Rc::new(Contam::new(Some(b), contamination)?))
        })?;
        let by = FP::getFingerprintIdDetailsStringFunction(Some(DataType::SAMPLE))?;
        let by_sample = FP::mergeFingerprintsBy(Some(&groups), Some(&by)).map_err(merge_error)?;
        let mut result = SampleMap::default();
        for (id, fp) in by_sample {
            let key = id.borrow().sample.as_deref().cloned();
            if result.contains(&key) {
                return Err("java.lang.IllegalStateException: Duplicate key".into());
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
                    fp.merge(Some(&group)).map_err(merge_error)?;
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
            return Err(format!(
                "java.lang.IllegalStateException: Could not find any fingerprints in: {}",
                paths(files)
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
                return Err(format!("java.lang.IllegalStateException: Found no fingerprints in observed genotypes file: {}",paths(files)).into());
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
            let b = second
                .getHaplotype()
                .ok_or("java.lang.NullPointerException: missing haplotype")?;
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
    pub fn fingerprintFiles(
        &self,
        files: &[PathBuf],
        indices: Option<&HashMap<PathBuf, PathBuf>>,
        force: Option<bool>,
        threads: i32,
        _wait: i32,
        unit: Option<TimeUnit>,
    ) -> NativeResult<ReadGroupMap> {
        if threads <= 0 {
            return Err("java.lang.IllegalArgumentException".into());
        }
        if unit.is_none() {
            return Err("java.lang.NullPointerException: time unit is null".into());
        }
        if files.is_empty() {
            return Ok(Vec::new());
        }
        // Java awaits termination, ignores the timeout result, then takes every
        // completion. A scoped pool therefore also waits for every completed file.
        let image = WorkerMap::snapshot(self)?;
        let next = AtomicUsize::new(0);
        let (sender, receiver) = std::sync::mpsc::channel();
        let workers = files.len().min(threads as usize);
        std::thread::scope(|scope| {
            for _ in 0..workers {
                let send = sender.clone();
                let next = &next;
                let image = &image;
                scope.spawn(move || {
                    let Ok(checker) = image.checker() else { return };
                    loop {
                        let ix = next.fetch_add(1, AtomicOrdering::Relaxed);
                        let Some(path) = files.get(ix) else { break };
                        let index = indices.and_then(|x| x.get(path)).map(PathBuf::as_path);
                        let task = (|| -> NativeResult<Vec<Packet>> {
                            let force = force
                                .ok_or("java.lang.NullPointerException: forceIndex is null")?;
                            let rg =
                                if super::check_fingerprint::CheckFingerprint::fileContainsReads(
                                    path,
                                ) {
                                    checker.fingerprintSamFile(path, index, force, &seq)?
                                } else {
                                    checker.fingerprintVcfWithIndex(path, index, force)?
                                };
                            rg.into_iter().map(Packet::pack).collect()
                        })()
                        .map_err(|e| e.to_string());
                        if send.send((ix, task)).is_err() {
                            return;
                        }
                    }
                });
            }
        });
        drop(sender);
        let mut out = IdMap::default();
        // Java 17 pre-sizes each ConcurrentHashMap.putAll before inserting
        // the individual entries. A single-file map of 27 read groups
        // therefore uses 128 slots, even though 64 would fit every entry.
        const MAXIMUM_CAPACITY: usize = 1 << 30;
        let requested = |n: usize| {
            if n >= MAXIMUM_CAPACITY / 2 {
                MAXIMUM_CAPACITY
            } else {
                (n + n / 2 + 1).next_power_of_two()
            }
        };
        let mut capacity = requested(files.len());
        for _ in files {
            let (ix, rows) = receiver
                .recv()
                .map_err(|_| "picard.PicardException: Failed to fingerprint")?;
            let rows = rows.map_err(|_| "picard.PicardException: Failed to fingerprint")?;
            let target = requested(rows.len());
            // tryPresize compares the requested capacity to sizeCtl (the
            // resize threshold), not to the current table length.
            while capacity < MAXIMUM_CAPACITY && target > capacity - (capacity >> 2) {
                capacity *= 2;
            }
            for packet in rows {
                let (id, fp) = packet.restore(&self.haplotypes.borrow(), &files[ix])?;
                out.put(id, fp);
            }
        }
        // Ordinary puts resize on reaching the threshold. Hashes discard
        // the top bit in a ConcurrentHashMap.
        while capacity < MAXIMUM_CAPACITY && out.entries.len() >= capacity - (capacity >> 2) {
            capacity *= 2;
        }
        let keys: Vec<_> = out
            .entries
            .iter()
            .enumerate()
            .map(|(first, (id, _))| {
                let spread = super::fingerprint::spread(id.borrow().hashCode()) & i32::MAX;
                GroupKey {
                    first,
                    hash: super::fingerprint::spread(spread),
                    identity_tie: None,
                }
            })
            .collect();
        let order = map_order_with_capacity(&keys, capacity);
        // ConcurrentHashMap.putAll also accepts distinct IDs with equal
        // hashes. Its iteration order is not an error condition.
        Ok(order.into_iter().map(|i| out.entries[i].clone()).collect())
    }
}
