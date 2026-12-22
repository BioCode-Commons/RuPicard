//! Port of picard/fingerprint/HaplotypeMap.java.
#![allow(non_snake_case)]
use super::{
    haplotype_block::HaplotypeBlock,
    haplotype_probabilities::SharedBlock,
    snp::{NativeSnp as Snp, SharedPanels},
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    util::graph_utils::{GraphKey, map_order},
    vcf::vcf_utils::{VcfUtils, open_variant_reader},
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader, SAMTextHeaderCodec,
        reference::{IndexedFastaSequenceFile, ReferenceSequenceFile},
        util::{FormatUtil, IOUtil, Interval, IntervalList, SequenceUtil, StringLineReader},
    },
    variant::{
        variantcontext::{
            GenotypeBuilder, VariantContext, VariantContextBuilder,
            writer::VariantContextWriterBuilder,
        },
        vcf::{
            VCFFormatHeaderLine, VCFHeader, VCFHeaderLine, VCFHeaderLineCount,
            VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFReader, VCFUtils,
        },
    },
};
use rupicard_jdk::java::lang::j_str::JStr;
use std::{
    cell::RefCell,
    cmp::Ordering,
    collections::{BTreeMap, BTreeSet},
    io::{BufRead, BufReader, BufWriter, Write},
    path::Path,
    rc::Rc,
};

pub const HET_GENOTYPE_FOR_PHASING: &str = "HetGenotypeForPhasing";
pub const SYNTHETIC_PHASESET_PREFIX: &str = "Synthetic";
pub const PHASESET_PREFIX: &str = "PhaseSet";

type Header = Rc<RefCell<SAMFileHeader>>;
type Panels = Vec<Option<Rc<JStr>>>;
fn text(s: Option<Rc<JStr>>) -> String {
    s.as_deref()
        .map_or_else(|| "null".into(), JStr::to_string_lossy)
}
fn absolute(path: &Path) -> String {
    if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir().unwrap_or_default().join(path)
    }
    .to_string_lossy()
    .into_owned()
}
fn java_string_cmp(a: &str, b: &str) -> i32 {
    for (x, y) in a.encode_utf16().zip(b.encode_utf16()) {
        if x != y {
            return i32::from(x) - i32::from(y);
        }
    }
    (a.encode_utf16().count() as i32).wrapping_sub(b.encode_utf16().count() as i32)
}
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
struct Locus(JStr, i32);
impl GraphKey for Locus {
    fn graph_hash(&self) -> i32 {
        self.0.hashCode().wrapping_mul(31).wrapping_add(self.1)
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        self.0
            .cmp(&other.0)
            .then_with(|| self.1.wrapping_sub(other.1).cmp(&0))
    }
}
impl Locus {
    fn of(s: &Snp) -> NativeResult<Self> {
        s.hashCode()?;
        Ok(Self(
            (*s.getChrom().expect("hashCode checked chrom")).clone(),
            s.getPos(),
        ))
    }
}
#[derive(Clone, Default)]
pub struct HaplotypeView(Rc<RefCell<Vec<Option<SharedBlock>>>>);
impl HaplotypeView {
    pub fn values(&self) -> Vec<Option<SharedBlock>> {
        self.0.borrow().clone()
    }
    pub fn size(&self) -> usize {
        self.0.borrow().len()
    }
}
#[derive(Clone, Default)]
pub struct SnpView(Rc<RefCell<Vec<Rc<Snp>>>>);
impl SnpView {
    pub fn values(&self) -> NativeResult<Vec<Rc<Snp>>> {
        let rows = self.0.borrow();
        let keys = rows
            .iter()
            .map(|s| Locus::of(s))
            .collect::<NativeResult<Vec<_>>>()?;
        Ok(map_order(&keys)
            .into_iter()
            .map(|i| rows[i].clone())
            .collect())
    }
    pub fn size(&self) -> usize {
        self.0.borrow().len()
    }
}
#[derive(Default)]
pub struct HaplotypeMap {
    blocks: HaplotypeView,
    by_snp: BTreeMap<Locus, SharedBlock>,
    by_name: BTreeMap<Option<Rc<JStr>>, SharedBlock>,
    by_locus: BTreeMap<JStr, SharedBlock>,
    by_position: BTreeMap<JStr, Rc<Snp>>,
    snps: SnpView,
    intervals: Option<Rc<RefCell<IntervalList>>>,
    intervals_sorted: bool,
    header: Option<Header>,
}
#[derive(Default)]
struct Anchors {
    names: Vec<String>,
    blocks: BTreeMap<String, SharedBlock>,
}
impl Anchors {
    fn put(&mut self, name: String, block: SharedBlock) {
        if self.blocks.insert(name.clone(), block).is_none() {
            self.names.push(name);
        }
    }
    fn values(&self) -> Vec<Option<SharedBlock>> {
        map_order(&self.names)
            .into_iter()
            .map(|i| Some(self.blocks[&self.names[i]].clone()))
            .collect()
    }
}
fn block(maf: f64) -> SharedBlock {
    Rc::new(RefCell::new(HaplotypeBlock::new(maf)))
}

impl HaplotypeMap {
    fn fromVcf(&mut self, file: &Path) -> NativeResult<()> {
        let mut reader = open_variant_reader(file, false)?;
        let data = (|| -> NativeResult<()> {
            let dict=reader.getFileHeader().getSequenceDictionary()?.filter(|d|!d.isEmpty()).ok_or_else(||format!("java.lang.IllegalStateException: Haplotype map VCF file must contain header: {}",absolute(file)))?;
            self.initialize(Rc::new(RefCell::new(
                SAMFileHeader::withSequenceDictionary(dict),
            )))?;
            let mut anchors = Anchors::default();
            let mut iter = reader.iterator()?;
            for next in iter.by_ref() {
                let vc = next?;
                if vc.getNSamples() > 1 {
                    return Err(format!("java.lang.IllegalStateException: Haplotype map VCF file must contain at most one sample: {}",absolute(file)).into());
                }
                let gc = vc.getGenotypeByIndex(0)?;
                let invalid = if vc.getAlternateAlleles().len() != 1 {
                    Some(
                        "Haplotype map VCF file must contain exactly one alternate allele per site: ",
                    )
                } else if !vc.isSNP() {
                    Some("Haplotype map VCF file must contain only SNPs: ")
                } else if !vc.hasAttribute("AF") {
                    Some("Haplotype map VCF Variants must have an 'AF' INFO field: ")
                } else if gc.is_some_and(|g| g.isPhased() && !g.hasExtendedAttribute("PS")) {
                    Some(
                        "Haplotype map VCF Variants' genotypes that are phased must have a PhaseSet (PS)",
                    )
                } else if gc.is_some_and(|g| g.isPhased() && !g.isHet()) {
                    Some("Haplotype map VCF Variants' genotypes that are phased must be HET")
                } else {
                    None
                };
                if let Some(message) = invalid {
                    return Err(format!(
                        "java.lang.IllegalStateException: {message}{}",
                        vc.toString()?
                    )
                    .into());
                }
                let mut major = vc.getReference().getBases()[0];
                let mut minor = vc.getAlternateAllele(0)?.getBases()[0];
                let mut maf = vc.getAttributeAsDouble("AF", 0.)?;
                if let Some(g) = gc
                    && g.getAllele(0)? != vc.getReference()
                {
                    std::mem::swap(&mut major, &mut minor);
                    maf = 1. - maf;
                }
                let anchor = Self::anchorFromVc(&vc)?;
                if !anchors.blocks.contains_key(&anchor) {
                    anchors.put(anchor.clone(), block(maf));
                }
                let snp = Rc::new(Snp::new(
                    Some(Rc::new(vc.getID().into())),
                    Some(Rc::new(vc.getContig().into())),
                    vc.getStart(),
                    major,
                    minor,
                    maf,
                    None,
                )?);
                anchors.blocks[&anchor].borrow_mut().addSnp(Some(snp))?;
            }
            iter.close();
            self.fromHaplotypes(Some(anchors.values()))
        })();
        let closed = reader.close();
        data?;
        closed?;
        Ok(())
    }
    fn fromHaplotypes(&mut self, haplotypes: Option<Vec<Option<SharedBlock>>>) -> NativeResult<()> {
        for b in haplotypes.ok_or("java.lang.NullPointerException: Cannot invoke \"java.util.Collection.forEach(java.util.function.Consumer)\" because \"haplotypes\" is null")?{self.addHaplotype(b)?;}
        Ok(())
    }
    fn anchorFromVc(vc: &VariantContext) -> NativeResult<String> {
        let phase = vc
            .getGenotypeByIndex(0)?
            .and_then(|g| g.getExtendedAttribute("PS"));
        Ok(if let Some(key) = phase {
            format!("{PHASESET_PREFIX}_{}_{key}", vc.getContig())
        } else {
            format!(
                "{SYNTHETIC_PHASESET_PREFIX}_{}_{}",
                vc.getContig(),
                vc.getStart()
            )
        })
    }
    fn fromHaplotypeDatabase(&mut self, file: &Path) -> NativeResult<()> {
        let mut reader = BufReader::new(IOUtil::openFileForReading(file)?);
        let mut input = Vec::new();
        let mut header = String::new();
        let mut headers = true;
        let mut deferred = Vec::new();
        let mut anchors = Anchors::default();
        let format = FormatUtil::new();
        loop {
            input.clear();
            let bytes = reader
                .read_until(b'\n', &mut input)
                .map_err(|_| "picard.PicardException: Error parsing haplotype map.")?;
            let row = String::from_utf8_lossy(&input);
            let raw = row
                .strip_suffix("\r\n")
                .or_else(|| row.strip_suffix('\n'))
                .unwrap_or(&row);
            for line in raw.split('\r') {
                if headers {
                    if line.starts_with('@') {
                        header.push_str(line);
                        header.push('\n');
                        continue;
                    }
                    if header.is_empty() {
                        return Err(format!("java.lang.IllegalStateException: Haplotype map file must contain header: {}",absolute(file)).into());
                    }
                    let h = SAMTextHeaderCodec::new()
                        .decode(&mut StringLineReader::new(&header), Some("BufferedReader"))?;
                    self.initialize(Rc::new(RefCell::new(h)))?;
                    headers = false;
                }
                if line.trim_matches(|c| c <= ' ').is_empty() || line.starts_with('#') {
                    continue;
                }
                let f: Vec<_> = line.trim_end_matches('\t').split('\t').collect();
                if !(6..=8).contains(&f.len()) {
                    return Err(format!("picard.PicardException: Invalid haplotype map record contains {} fields: {line}",f.len()).into());
                }
                let pos = format
                    .parseInt(f[1])
                    .map_err(|s| format!("java.lang.NumberFormatException: {s}"))?;
                let base = |s: &str| {
                    s.encode_utf16().next().map(|x| x as u8).ok_or(
                        "java.lang.StringIndexOutOfBoundsException: String index out of range: 0",
                    )
                };
                let major = base(f[3])?;
                let minor = base(f[4])?;
                let maf = format
                    .parseDouble(f[5])
                    .map_err(|s| format!("java.lang.NumberFormatException: {s}"))?;
                let anchor = f.get(6).copied();
                let panels = f.get(7).map(|s| {
                    let mut parts = s.split(',').collect::<Vec<_>>();
                    while parts.last() == Some(&"") {
                        parts.pop();
                    }
                    Rc::new(RefCell::new(
                        parts
                            .into_iter()
                            .map(|v| Some(Rc::new(v.into())))
                            .collect::<Panels>(),
                    ))
                });
                if anchor.is_none_or(|a| a.trim_matches(|c| c <= ' ').is_empty() || f[2] == a) {
                    let current = block(maf);
                    let snp = Snp::new(
                        Some(Rc::new(f[2].into())),
                        Some(Rc::new(f[0].into())),
                        pos,
                        major,
                        minor,
                        maf,
                        panels,
                    )?;
                    current.borrow_mut().addSnp(Some(Rc::new(snp)))?;
                    anchors.put(f[2].into(), current);
                } else {
                    deferred.push(self.makeHaplotypeMapFileEntry(
                        f[0].into(),
                        pos,
                        f[2].into(),
                        major,
                        minor,
                        maf,
                        anchor.map(String::from),
                        panels,
                    ));
                }
            }
            if bytes == 0 {
                break;
            }
        }
        for e in deferred {
            let anchor = e.anchor.as_deref().unwrap();
            let current = anchors.blocks.get(anchor).ok_or_else(|| {
                format!("picard.PicardException: No haplotype found for anchor snp {anchor}")
            })?;
            let snp = Snp::new(
                Some(Rc::new(e.name.into())),
                Some(Rc::new(e.chrom.into())),
                e.pos,
                e.major,
                e.minor,
                e.maf,
                Some(e.panels),
            )?;
            current.borrow_mut().addSnp(Some(Rc::new(snp)))?;
        }
        self.fromHaplotypes(Some(anchors.values()))
    }
    #[allow(clippy::too_many_arguments)]
    fn makeHaplotypeMapFileEntry(
        &self,
        chrom: String,
        pos: i32,
        name: String,
        major: u8,
        minor: u8,
        maf: f64,
        anchor: Option<String>,
        panels: Option<SharedPanels>,
    ) -> HaplotypeMapFileEntry {
        HaplotypeMapFileEntry::new(
            self.header.clone(),
            chrom,
            pos,
            name,
            major,
            minor,
            maf,
            anchor,
            panels,
        )
    }
    pub fn new(header: impl Into<Option<Header>>) -> NativeResult<Self> {
        let mut result = Self::default();
        result.initialize(
            header
                .into()
                .ok_or("java.lang.IllegalArgumentException: SAMFileHeader cannot be null.")?,
        )?;
        Ok(result)
    }
    pub fn from_file(file: Option<&Path>) -> NativeResult<Self> {
        let mut result = Self::default();
        if VcfUtils::isVariantFile(file)? {
            result.fromVcf(file.unwrap())?;
        } else {
            result.fromHaplotypeDatabase(file.unwrap())?;
        }
        Ok(result)
    }
    pub fn from_blocks(blocks: Option<Vec<Option<SharedBlock>>>) -> NativeResult<Self> {
        let mut result = Self::default();
        result.fromHaplotypes(blocks)?;
        Ok(result)
    }
    fn initialize(&mut self, header: Header) -> NativeResult<()> {
        // Until the first sorted() call Java's IntervalList shares the input
        // header. Do not clone it early: updates and clone failures are observable.
        self.intervals = Some(Rc::new(RefCell::new(IntervalList::new(
            SAMFileHeader::new(),
        ))));
        self.header = Some(header);
        Ok(())
    }
    pub fn addHaplotype(&mut self, provided: Option<SharedBlock>) -> NativeResult<()> {
        self.blocks.0.borrow_mut().push(provided.clone());
        let b=provided.ok_or("java.lang.NullPointerException: Cannot invoke \"picard.fingerprint.HaplotypeBlock.getSnps()\" because \"haplotypeBlock\" is null")?;
        for snp in b.borrow().getSnps().values() {
            let locus = Locus::of(&snp)?;
            if self.by_snp.contains_key(&locus) {
                return Err(format!(
                    "java.lang.IllegalStateException: Same snp name cannot be used twice{}",
                    snp.toString().to_string_lossy()
                )
                .into());
            }
            let chr = snp.getChrom();
            let name = snp.getName();
            let pos = snp.getPos();
            let key = Self::toKey(chr.as_deref(), pos);
            self.by_snp.insert(locus, b.clone());
            self.snps.0.borrow_mut().push(snp.clone());
            self.by_name.insert(name.clone(), b.clone());
            self.by_locus.insert(key.clone(), b.clone());
            self.by_position.insert(key, snp);
            let chrom = text(chr);
            let title = name.map(|v| v.to_string_lossy());
            let interval =
                Interval::withStrandAndName(chrom.as_str(), pos, pos, false, title.as_deref());
            let mut list = self.intervals.as_ref().ok_or("java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.util.IntervalList.add(htsjdk.samtools.util.Interval)\" because \"this.intervals\" is null")?.borrow_mut();
            let added = if self.intervals_sorted {
                list.add(interval)
            } else {
                let shared = self.header.as_ref().expect("initialized with intervals");
                if let Ok(mut h) = shared.try_borrow_mut() {
                    // The owned RuHTSJDK list temporarily borrows this header.
                    std::mem::swap(list.getHeaderMut(), &mut *h);
                    let result = list.add(interval);
                    std::mem::swap(list.getHeaderMut(), &mut *h);
                    result
                } else {
                    *list.getHeaderMut() = shared.borrow().tryClone()?;
                    list.add(interval)
                }
            };
            added.map_err(|s| format!("java.lang.IllegalArgumentException: {s}"))?;
        }
        Ok(())
    }
    pub fn getHaplotype(&self, snp: Option<&Snp>) -> NativeResult<Option<SharedBlock>> {
        let Some(s) = snp else { return Ok(None) };
        Ok(self.by_snp.get(&Locus::of(s)?).cloned())
    }
    pub fn getHaplotypeByName(&self, name: Option<&JStr>) -> Option<SharedBlock> {
        self.by_name.get(&name.map(|s| Rc::new(s.clone()))).cloned()
    }
    pub fn getHaplotypeByLocus(&self, chrom: Option<&JStr>, pos: i32) -> Option<SharedBlock> {
        self.by_locus.get(&Self::toKey(chrom, pos)).cloned()
    }
    pub fn getHaplotypes(&self) -> HaplotypeView {
        self.blocks.clone()
    }
    pub fn getSnp(&self, chrom: Option<&JStr>, pos: i32) -> Option<Rc<Snp>> {
        self.by_position.get(&Self::toKey(chrom, pos)).cloned()
    }
    pub fn getAllSnps(&self) -> SnpView {
        self.snps.clone()
    }
    pub fn getIntervalList(&mut self) -> NativeResult<Rc<RefCell<IntervalList>>> {
        let current=self.intervals.as_ref().ok_or("java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.util.IntervalList.sorted()\" because \"this.intervals\" is null")?;
        let sorted = if self.intervals_sorted {
            current.borrow().sorted()?
        } else {
            let mut list = current.borrow_mut();
            let shared = self.header.as_ref().expect("initialized with intervals");
            *list.getHeaderMut() = shared.borrow().tryClone()?;
            list.sort();
            self.intervals_sorted = true;
            return Ok(current.clone());
        };
        let sorted = Rc::new(RefCell::new(sorted));
        self.intervals = Some(sorted.clone());
        Ok(sorted)
    }
    fn toKey(chrom: Option<&JStr>, pos: i32) -> JStr {
        let mut key = chrom.cloned().unwrap_or_else(|| "null".into());
        key.push_str(&format!(":{pos}"));
        key
    }
    pub fn withoutChromosomes(&self, chroms: Option<&BTreeSet<JStr>>) -> NativeResult<Self> {
        let mut out = Self::new(self.getHeader())?;
        for item in self.getHaplotypes().values() {
            let block = item.ok_or("java.lang.NullPointerException: block is null")?;
            let first=block.borrow().getFirstSnp().ok_or("java.lang.NullPointerException: Cannot invoke \"picard.fingerprint.Snp.getChrom()\" because the return value of \"picard.fingerprint.HaplotypeBlock.getFirstSnp()\" is null")?;
            let set=chroms.ok_or("java.lang.NullPointerException: Cannot invoke \"java.util.Set.contains(Object)\" because \"chroms\" is null")?;
            if !first.getChrom().is_some_and(|c| set.contains(c.as_ref())) {
                out.addHaplotype(Some(block))?;
            }
        }
        Ok(out)
    }
    pub fn writeAsVcf(&self, output: &Path, ref_file: &Path) -> NativeResult<()> {
        let mut reference = IndexedFastaSequenceFile::new(ref_file)?;
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(output)?
            .setReferenceDictionary(reference.getSequenceDictionary().cloned());
        let mut writer = builder.build()?;
        let written = (|| -> NativeResult<()> {
            let header = self
                .getHeader()
                .ok_or("java.lang.NullPointerException: header is null")?;
            let header = header.borrow();
            let dict = header.getSequenceDictionary();
            let lines = VCFUtils::withUpdatedContigsAsLines(&[], Some(ref_file), dict)?;
            let mut vcf =
                VCFHeader::fromMetaDataAndSamples(lines, vec![HET_GENOTYPE_FOR_PHASING.into()])?;
            VCFUtils::withUpdatedContigsAsLines(&[], Some(ref_file), dict)?;
            vcf.addMetaDataLine(VCFHeaderLine::new("fileformat", "VCFv4.2")?);
            vcf.addMetaDataLine(VCFInfoHeaderLine::new(
                "AF",
                VCFHeaderLineCount::A,
                Type::Float,
                "Allele Frequency, for each ALT allele, in the same order as listed",
            )?);
            vcf.addMetaDataLine(VCFFormatHeaderLine::new("GT", 1, Type::String, "Genotype")?);
            vcf.addMetaDataLine(VCFFormatHeaderLine::new(
                "PS",
                1,
                Type::String,
                "Phase-set identifier for phased genotypes.",
            )?);
            for key in ["source", "reference"] {
                vcf.addMetaDataLine(VCFHeaderLine::new(key, "HaplotypeMap::writeAsVcf")?);
            }
            writer.writeHeader(&vcf)?;
            let mut variants = self.asVcf(&mut reference)?;
            variants.sort_by_cached_key(|v| (dict.getSequenceIndex(v.getContig()), v.getStart()));
            for variant in variants {
                writer.add(variant)?;
            }
            Ok(())
        })();
        let closed = writer.close();
        written?;
        closed?;
        Ok(())
    }
    pub fn asVcf(
        &self,
        reference: &mut dyn ReferenceSequenceFile,
    ) -> NativeResult<Vec<VariantContext>> {
        let mut snps = self.getAllSnps().values()?;
        sort_snps(&mut snps)?;
        let mut matched = BTreeMap::new();
        for s in snps {
            let chrom = text(s.getChrom());
            let pos = i64::from(s.getPos());
            let seq = reference
                .getSubsequenceAt(&chrom, pos, pos)?
                .ok_or("java.lang.NullPointerException: seq is null")?;
            let base = *seq.getBases().first().ok_or(
                "java.lang.ArrayIndexOutOfBoundsException: Index 0 out of bounds for length 0",
            )?;
            let swap = SequenceUtil::basesEqual(base, s.getAllele1());
            if !swap && !SequenceUtil::basesEqual(base, s.getAllele2()) {
                return Err(format!("java.lang.RuntimeException: One of the two alleles should agree with the reference: {}",s.toString().to_string_lossy()).into());
            }
            matched.insert(Locus::of(&s)?, swap);
        }
        let mut result = Vec::with_capacity(matched.len());
        for item in self.getHaplotypes().values() {
            let block = item.ok_or("java.lang.NullPointerException: block is null")?;
            let mut sites = block.borrow().getSnps().values();
            sort_snps(&mut sites)?;
            for snp in &sites {
                let swap = *matched
                    .get(&Locus::of(snp)?)
                    .ok_or("java.lang.NullPointerException: missing allele match")?;
                let mut letters = [snp.getAllele1(), snp.getAllele2().to_ascii_lowercase()];
                if swap {
                    letters.swap(0, 1);
                }
                let maf = if swap {
                    1. - snp.getMaf()
                } else {
                    snp.getMaf()
                };
                let pos = i64::from(snp.getPos());
                let mut builder = VariantContextBuilder::new();
                builder
                    .chr(text(snp.getChrom()).as_str())
                    .start(pos)
                    .stop(pos)
                    .alleleStrings(letters.map(|x| char::from(x).to_string()))?
                    .attribute("AF", maf)
                    .id(text(snp.getName()).as_str());
                let mut genotype = GenotypeBuilder::withName(HET_GENOTYPE_FOR_PHASING);
                let mut alleles = builder.getAlleles()?;
                if sites.len() > 1 {
                    if swap {
                        alleles.swap(0, 1);
                    }
                    genotype.phased(true).attribute("PS", sites[0].getPos())?;
                }
                result.push(
                    builder
                        .genotypeList([genotype.alleles(alleles).make()])
                        .make()?,
                );
            }
        }
        Ok(result)
    }
    pub fn writeToFile(&self, file: &Path) -> NativeResult<()> {
        let mut raw = IOUtil::openFileForWriting(file)?;
        let mut out = BufWriter::new(&mut raw);
        let format = FormatUtil::new();
        if let Some(header) = &self.header {
            SAMTextHeaderCodec::new().encode(&mut out, &header.borrow())?;
        }
        writeln!(
            out,
            "#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS"
        )?;
        let mut entries = Vec::new();
        for item in self.getHaplotypes().values() {
            let block = item.ok_or("java.lang.NullPointerException: block is null")?;
            let mut sites = block.borrow().getSnps().values();
            sort_snps(&mut sites)?;
            let mut anchor = None;
            for snp in sites {
                let name = text(snp.getName());
                entries.push(self.makeHaplotypeMapFileEntry(
                    text(snp.getChrom()),
                    snp.getPos(),
                    name.clone(),
                    snp.getAllele1(),
                    snp.getAllele2(),
                    snp.getMaf(),
                    anchor.clone(),
                    Some(snp.getFingerprintPanels()),
                ));
                if anchor.is_none() {
                    anchor = Some(name);
                }
            }
        }
        entries.sort_by(|a, b| a.compareTo(b).cmp(&0));
        for e in entries {
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                e.chrom,
                format.formatInt(e.pos),
                e.name,
                char::from(e.major),
                char::from(e.minor),
                format.formatDouble(e.maf),
                e.anchor.as_deref().unwrap_or(""),
                e.getPanels()
            )?;
        }
        out.flush()?;
        drop(out);
        raw.close()?;
        Ok(())
    }
    pub fn getHeader(&self) -> Option<Header> {
        self.header.clone()
    }
}
fn sort_snps(sites: &mut Vec<Rc<Snp>>) -> NativeResult<()> {
    let mut error = None;
    sites.sort_by(|a, b| match a.compareTo(Some(b)) {
        Ok(d) => d.cmp(&0),
        Err(e) => {
            error = Some(e);
            Ordering::Equal
        }
    });
    if let Some(e) = error {
        return Err(e.into());
    }
    sites.dedup_by(|a, b| a.compareTo(Some(b)) == Ok(0));
    Ok(())
}
struct HaplotypeMapFileEntry {
    header: Option<Header>,
    chrom: String,
    pos: i32,
    name: String,
    major: u8,
    minor: u8,
    maf: f64,
    anchor: Option<String>,
    panels: SharedPanels,
}
impl HaplotypeMapFileEntry {
    #[allow(clippy::too_many_arguments)]
    fn new(
        header: Option<Header>,
        chrom: String,
        pos: i32,
        name: String,
        major: u8,
        minor: u8,
        maf: f64,
        anchor: Option<String>,
        panels: Option<SharedPanels>,
    ) -> Self {
        let mut values = panels.map(|v| v.borrow().clone()).unwrap_or_default();
        values.sort();
        Self {
            header,
            chrom,
            pos,
            name,
            major,
            minor,
            maf,
            anchor,
            panels: Rc::new(RefCell::new(values)),
        }
    }
    fn getPanels(&self) -> String {
        let mut result = String::new();
        for p in self.panels.borrow().iter() {
            if !result.is_empty() {
                result.push(',');
            }
            result.push_str(&text(p.clone()));
        }
        result
    }
    fn compareTo(&self, other: &Self) -> i32 {
        let header = self
            .header
            .as_ref()
            .expect("non-empty maps have a header")
            .borrow();
        for diff in [
            header
                .getSequenceIndex(self.chrom.as_str())
                .wrapping_sub(header.getSequenceIndex(other.chrom.as_str())),
            self.pos.wrapping_sub(other.pos),
            java_string_cmp(&self.name, &other.name),
            i32::from(self.major as i8) - i32::from(other.major as i8),
            i32::from(self.minor as i8) - i32::from(other.minor as i8),
            if self.maf.is_nan() {
                i32::from(!other.maf.is_nan())
            } else if other.maf.is_nan() {
                -1
            } else {
                self.maf.total_cmp(&other.maf) as i32
            },
        ] {
            if diff != 0 {
                return diff;
            }
        }
        let diff = match (&self.anchor, &other.anchor) {
            (Some(a), Some(b)) => java_string_cmp(a, b),
            (Some(_), None) => 1,
            (None, Some(_)) => -1,
            _ => 0,
        };
        if diff != 0 {
            return diff;
        }
        java_string_cmp(&self.getPanels(), &other.getPanels())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::samtools::SAMSequenceRecord;
    fn locus(pos: i32) -> SharedBlock {
        let b = block(0.25);
        let s = Snp::new(
            Some(Rc::new("s".into())),
            Some(Rc::new("1".into())),
            pos,
            b'A',
            b'C',
            0.25,
            None,
        )
        .unwrap();
        b.borrow_mut().addSnp(Some(Rc::new(s))).unwrap();
        b
    }
    #[test]
    fn collection_constructor_leaves_intervals_uninitialized() {
        let mut map = HaplotypeMap::from_blocks(Some(vec![])).unwrap();
        assert!(map.getHeader().is_none());
        assert!(map.getIntervalList().is_err());
        let view = map.getHaplotypes();
        let snps = map.getAllSnps();
        assert!(map.addHaplotype(Some(locus(7))).is_err());
        assert_eq!(view.size(), 1);
        assert_eq!(snps.size(), 1);
        assert!(map.getSnp(Some(&"1".into()), 7).is_some());
    }
    #[test]
    fn duplicate_locus_keeps_block_and_previous_indexes() {
        let mut header = SAMFileHeader::new();
        header
            .addSequence(SAMSequenceRecord::new("1", 200).unwrap())
            .unwrap();
        let mut map = HaplotypeMap::new(Rc::new(RefCell::new(header))).unwrap();
        let b = locus(1);
        map.addHaplotype(Some(b.clone())).unwrap();
        let first = map.getIntervalList().unwrap();
        assert!(map.addHaplotype(Some(locus(1))).is_err());
        assert_eq!(map.getHaplotypes().size(), 2);
        assert_eq!(map.getAllSnps().size(), 1);
        assert!(Rc::ptr_eq(
            &b,
            &map.getHaplotypeByName(Some(&"s".into())).unwrap()
        ));
        let second = map.getIntervalList().unwrap();
        assert!(!Rc::ptr_eq(&first, &second));
    }
}
