//! Port of `picard/fingerprint/HaplotypeMap.java` (owner: U-FP).
//!
//! Plain database form. The two observable HashMap traversals are
//! anchorToHaplotype.values() and each block's snpsByName.values().
use super::{haplotype_block::Block, snp::Snp};
use crate::helpers::{hts_fingerprint::HaplotypeVcf, hts_vcf};
use crate::helpers::{hts_records::exception, hts_wgs::caps};
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMTextHeaderCodec,
    util::{BufferedLineReader, Interval, IntervalList, StringLineReader},
};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMException,
        reference::{IndexedFastaSequenceFile, ReferenceSequenceFile},
        util::SequenceUtil,
    },
    variant::{
        variantcontext::{GenotypeBuilder, VariantContext, VariantContextBuilder},
        vcf::{
            VCFFormatHeaderLine, VCFHeader, VCFHeaderLine, VCFHeaderLineCount,
            VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFUtils,
        },
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    functions::{self, History, Key},
    runtime,
};
use std::path::Path;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{self, BufWriter, Write},
};

pub(super) struct HaplotypeMap {
    pub intervals: IntervalList,
    pub blocks: Vec<Block>,
    loci: BTreeSet<(String, i32)>,
}

fn map_history<'a>(names: impl Iterator<Item = &'a str>) -> History {
    let mut history = History::new();
    let map = history.map(None);
    for name in names {
        let key = history.key(Key::Value(Value::Str(JavaString::of(name))));
        history.put(map, key);
    }
    history.ask(map);
    history
}

fn unmapped(e: io::Error) -> Fault {
    Fault::Internal(format!("haplotype database I/O: {e}"))
}

impl HaplotypeMap {
    pub fn new(header: SAMFileHeader) -> Self {
        Self {
            intervals: IntervalList::new(header),
            blocks: Vec::new(),
            loci: BTreeSet::new(),
        }
    }

    pub fn add<T: Transport>(&mut self, ch: &mut Channel<T>, block: Block) -> Result<(), Fault> {
        for snp in &block.snps {
            if !self.loci.insert((snp.chrom.clone(), snp.pos)) {
                return Err(exception(
                    ch,
                    "java.lang.IllegalStateException",
                    Some(format!(
                        "Same snp name cannot be used twice{}:{}",
                        snp.chrom, snp.pos
                    )),
                ));
            }
            let interval = Interval::withStrandAndName(
                snp.chrom.as_str(),
                snp.pos,
                snp.pos,
                false,
                Some(&snp.name),
            );
            self.intervals
                .add(interval)
                .map_err(|m| exception(ch, "java.lang.IllegalArgumentException", Some(m)))?;
        }
        self.blocks.push(block);
        Ok(())
    }

    pub fn read<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<Self, Fault> {
        let file = File::open(path.to_string_lossy())
            .map_err(|_| bytes::failed_io_util_open(ch, path, false))?;
        let mut reader = BufferedLineReader::new(file);
        let mut header = String::new();
        let mut line = reader.readLine().map_err(unmapped)?;
        while let Some(h) = line.as_ref().filter(|h| h.starts_with('@')) {
            header.push_str(h);
            header.push('\n');
            line = reader.readLine().map_err(unmapped)?;
        }
        if header.is_empty() {
            let abs = runtime::file_absolute_path(ch, path)?.to_string_lossy();
            return Err(exception(
                ch,
                "java.lang.IllegalStateException",
                Some(format!("Haplotype map file must contain header: {abs}")),
            ));
        }
        let header = SAMTextHeaderCodec::new()
            .decode(&mut StringLineReader::new(&header), Some("BufferedReader"))
            .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
        let mut result = Self::new(header);
        let mut lines = Vec::new();
        while let Some(row) = line {
            if !row.starts_with('#') && !row.trim_matches(|c| c <= ' ').is_empty() {
                lines.push(JavaString::of(&row));
            }
            line = reader.readLine().map_err(unmapped)?;
        }
        let caps = caps(ch)?;
        let fields = functions::split(ch, &caps, "\t", None, &lines)?.all()?;
        let valid = fields
            .iter()
            .take_while(|f| (6..=8).contains(&f.len()))
            .collect::<Vec<_>>();
        let numbers = valid.iter().map(|f| (&f[1], &f[5])).collect::<Vec<_>>();
        let parsed = functions::parse_numbers(ch, &caps, &numbers)?;
        let panels = valid.iter().filter_map(|f| f.get(7)).collect::<Vec<_>>();
        let mut panels = functions::split(ch, &caps, ",", None, &panels)?
            .all()?
            .into_iter();
        let mut anchors = BTreeMap::new();
        let mut names = Vec::new();
        let mut deferred = Vec::new();
        for (f, (pos, maf)) in valid.iter().zip(parsed.values) {
            let base = |i: usize| f[i].0.first().copied().map(|c| c as u8);
            let (Some(a), Some(b)) = (base(3), base(4)) else {
                return Err(exception(
                    ch,
                    "java.lang.StringIndexOutOfBoundsException",
                    Some("String index out of range: 0".into()),
                ));
            };
            let mut panel = String::new();
            if f.len() == 8 {
                let mut values = panels
                    .next()
                    .ok_or_else(|| Fault::Internal("missing panels".into()))?;
                values.sort_by(|l, r| l.0.cmp(&r.0));
                for item in values {
                    if !panel.is_empty() {
                        panel.push(',');
                    }
                    panel.push_str(&item.to_string_lossy());
                }
            }
            let mut snp = Snp {
                chrom: f[0].to_string_lossy(),
                pos,
                name: f[2].to_string_lossy(),
                alleles: [a, b],
                maf,
                panels: panel,
            };
            let anchor = f
                .get(6)
                .map(JavaString::to_string_lossy)
                .unwrap_or_default();
            if anchor.trim_matches(|c| c <= ' ').is_empty() || anchor == snp.name {
                snp.validate(ch)?;
                let mut block = Block::new(maf);
                let name = snp.name.clone();
                block.add(ch, snp)?;
                names.push(name.clone());
                anchors.insert(name, block);
            } else {
                deferred.push((anchor, snp));
            }
        }
        if let Some(t) = parsed.thrown {
            return Err(Fault::Thrown(t));
        }
        if let Some(f) = fields.get(valid.len()) {
            return Err(picard_exception(
                ch,
                &JavaString::of(&format!(
                    "Invalid haplotype map record contains {} fields: {}",
                    f.len(),
                    lines[valid.len()].to_string_lossy()
                )),
            ));
        }
        for (name, mut snp) in deferred {
            let Some(block) = anchors.get_mut(&name) else {
                return Err(picard_exception(
                    ch,
                    &JavaString::of(&format!("No haplotype found for anchor snp {name}")),
                ));
            };
            snp.validate(ch)?;
            block.add(ch, snp)?;
        }
        let history = map_history(names.iter().map(String::as_str));
        let mut blocks = Vec::new();
        for index in &functions::orders(ch, &caps, &[history])?[0][0] {
            blocks.push(
                anchors
                    .remove(&names[*index as usize])
                    .ok_or_else(|| Fault::Internal("unknown anchor".into()))?,
            );
        }
        Self::order_snps(ch, &mut blocks)?;
        for block in blocks {
            result.add(ch, block)?;
        }
        Ok(result)
    }

    pub fn order_snps<T: Transport>(
        ch: &mut Channel<T>,
        blocks: &mut [Block],
    ) -> Result<(), Fault> {
        let caps = caps(ch)?;
        let histories = blocks
            .iter()
            .map(|b| map_history(b.snps.iter().map(|s| s.name.as_str())))
            .collect::<Vec<_>>();
        for (block, order) in blocks
            .iter_mut()
            .zip(functions::orders(ch, &caps, &histories)?)
        {
            // JVM returns the first key. A later put replaces its value.
            let by_name = block
                .snps
                .iter()
                .map(|s| (&s.name, s))
                .collect::<BTreeMap<_, _>>();
            block.snps = order[0]
                .iter()
                .map(|&i| by_name[&block.snps[i as usize].name].clone())
                .collect();
        }
        Ok(())
    }

    pub fn write<T: Transport>(&self, ch: &mut Channel<T>, path: &JavaString) -> Result<(), Fault> {
        let file = File::create(path.to_string_lossy())
            .map_err(|_| bytes::failed_io_util_open(ch, path, true))?;
        let mut out = BufWriter::new(file);
        let header = self.intervals.getHeader();
        SAMTextHeaderCodec::new()
            .encode(&mut out, header)
            .map_err(unmapped)?;
        writeln!(
            out,
            "#CHROMOSOME\tPOSITION\tNAME\tMAJOR_ALLELE\tMINOR_ALLELE\tMAF\tANCHOR_SNP\tPANELS"
        )
        .map_err(unmapped)?;
        let mut entries = Vec::new();
        for block in &self.blocks {
            // One chromosome per block, one SNP per locus. The lowest
            // position becomes the new anchor after lifting.
            if let Some(first) = block.snps.iter().min_by_key(|s| s.pos) {
                for snp in &block.snps {
                    entries.push((
                        header.getSequenceIndex(snp.chrom.as_str()),
                        snp,
                        if snp.pos == first.pos {
                            ""
                        } else {
                            first.name.as_str()
                        },
                    ));
                }
            }
        }
        entries.sort_by_key(|(index, s, _)| (*index, s.pos));
        let caps = caps(ch)?;
        let numbers = entries
            .iter()
            .map(|(_, s, _)| (s.pos, s.maf))
            .collect::<Vec<_>>();
        for ((_, s, anchor), (pos, maf)) in entries
            .iter()
            .zip(functions::format_numbers(ch, &caps, &numbers)?)
        {
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                s.chrom,
                pos.to_string_lossy(),
                s.name,
                char::from(s.alleles[0]),
                char::from(s.alleles[1]),
                maf.to_string_lossy(),
                anchor,
                s.panels
            )
            .map_err(unmapped)?;
        }
        out.flush().map_err(unmapped)
    }
}

const PHASING: &str = "HetGenotypeForPhasing";

fn reference_error<T: Transport>(ch: &mut Channel<T>, e: SAMException) -> Fault {
    exception(ch, e.getClassName(), e.getMessage().map(str::to_owned))
}

struct Variant<'a> {
    snp: &'a Snp,
    phase_set: Option<i32>,
    swap: bool,
}

impl Variant<'_> {
    fn make(&self, frequency: String) -> Result<VariantContext, Fault> {
        let snp = self.snp;
        let mut alleles = snp.alleles;
        if self.swap {
            alleles.swap(0, 1);
        }
        let pos = i64::from(snp.pos);
        let mut builder = VariantContextBuilder::new();
        builder
            .chr(snp.chrom.as_str())
            .start(pos)
            .stop(pos)
            .alleleStrings(alleles.map(|a| char::from(a).to_string()))
            .map_err(hts_vcf::unmapped)?
            .attribute("AF", frequency)
            .id(snp.name.as_str());
        let mut alleles = builder.getAlleles().map_err(hts_vcf::unmapped)?;
        let mut genotype = GenotypeBuilder::withName(PHASING);
        if let Some(anchor) = self.phase_set {
            if self.swap {
                alleles.swap(0, 1);
            }
            genotype
                .phased(true)
                .attribute("PS", anchor)
                .map_err(hts_vcf::unmapped)?;
        }
        builder
            .genotypeList([genotype.alleles(alleles).make()])
            .make()
            .map_err(hts_vcf::unmapped)
    }
}

/// HTSJDK VCFEncoder.formatVCFDouble selects the pattern, including
/// scientific notation for small AFs. Format a batch on the JVM.
fn frequencies<T: Transport>(
    ch: &mut Channel<T>,
    rows: &[Variant<'_>],
) -> Result<Vec<String>, Fault> {
    let mut pattern = String::new();
    let mut args = Vec::new();
    for row in rows {
        let maf = if row.swap {
            1.0 - row.snp.maf
        } else {
            row.snp.maf
        };
        if maf.abs() < 1e-20 {
            pattern.push_str("0.00\n");
        } else {
            pattern.push_str(if maf < 0.01 {
                "%.3e\n"
            } else if maf < 1.0 {
                "%.3f\n"
            } else {
                "%.2f\n"
            });
            args.push(Value::Double(maf.to_bits()));
        }
    }
    Ok(runtime::format_us(ch, &pattern, &args)?
        .to_string_lossy()
        .lines()
        .map(str::to_owned)
        .collect())
}

impl HaplotypeMap {
    fn vcf_header(&self, fasta: &Path) -> Result<VCFHeader, Fault> {
        let dict = self.intervals.getHeader().getSequenceDictionary();
        let lines = VCFUtils::withUpdatedContigsAsLines(&[], Some(fasta), dict)
            .map_err(hts_vcf::unmapped)?;
        let mut header = VCFHeader::fromMetaDataAndSamples(lines, vec![PHASING.to_owned()])
            .map_err(hts_vcf::unmapped)?;
        header.addMetaDataLine(
            VCFHeaderLine::new("fileformat", "VCFv4.2").map_err(hts_vcf::unmapped)?,
        );
        header.addMetaDataLine(
            VCFInfoHeaderLine::new(
                "AF",
                VCFHeaderLineCount::A,
                Type::Float,
                "Allele Frequency, for each ALT allele, in the same order as listed",
            )
            .map_err(hts_vcf::unmapped)?,
        );
        header.addMetaDataLine(
            VCFFormatHeaderLine::new("GT", 1, Type::String, "Genotype")
                .map_err(hts_vcf::unmapped)?,
        );
        header.addMetaDataLine(
            VCFFormatHeaderLine::new(
                "PS",
                1,
                Type::String,
                "Phase-set identifier for phased genotypes.",
            )
            .map_err(hts_vcf::unmapped)?,
        );
        for key in ["source", "reference"] {
            header.addMetaDataLine(
                VCFHeaderLine::new(key, "HaplotypeMap::writeAsVcf").map_err(hts_vcf::unmapped)?,
            );
        }
        Ok(header)
    }

    fn as_vcf<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        reference: &mut IndexedFastaSequenceFile,
    ) -> Result<Vec<VariantContext>, Fault> {
        let mut rows = Vec::new();
        for block in &self.blocks {
            let phase_set = (block.snps.len() > 1).then(|| block.first().pos);
            for snp in &block.snps {
                rows.push(Variant {
                    snp,
                    phase_set,
                    swap: false,
                });
            }
        }
        // Snp.compareTo for the reference scan. The final VCF sort
        // instead uses the order of contigs in the map's header.
        rows.sort_by(|a, b| {
            a.snp
                .chrom
                .encode_utf16()
                .cmp(b.snp.chrom.encode_utf16())
                .then(a.snp.pos.cmp(&b.snp.pos))
        });
        for row in &mut rows {
            let s = row.snp;
            let pos = i64::from(s.pos);
            let seq = reference
                .getSubsequenceAt(&s.chrom, pos, pos)
                .map_err(|e| reference_error(ch, e))?
                .ok_or_else(|| Fault::Internal("absent reference subsequence".into()))?;
            let base = *seq
                .getBases()
                .first()
                .ok_or_else(|| Fault::Internal("empty reference base".into()))?;
            // Picard swaps when allele 1 matches, including the AF complement.
            row.swap = SequenceUtil::basesEqual(base, s.alleles[0]);
            if !row.swap && !SequenceUtil::basesEqual(base, s.alleles[1]) {
                return Err(exception(
                    ch,
                    "java.lang.RuntimeException",
                    Some(format!(
                        "One of the two alleles should agree with the reference: {}:{}",
                        s.chrom, s.pos
                    )),
                ));
            }
        }
        let dict = self.intervals.getHeader().getSequenceDictionary();
        rows.sort_by_cached_key(|row| (dict.getSequenceIndex(row.snp.chrom.as_str()), row.snp.pos));
        let mut records = Vec::with_capacity(rows.len());
        for batch in rows.chunks(512) {
            let af = frequencies(ch, batch)?;
            if af.len() != batch.len() {
                return Err(Fault::Internal("short AF format response".into()));
            }
            for (row, text) in batch.iter().zip(af) {
                records.push(row.make(text)?);
            }
        }
        Ok(records)
    }

    pub fn write_as_vcf<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        output: &JavaString,
        reference: &JavaString,
        level: i32,
    ) -> Result<(), Fault> {
        let fasta = reference.to_string_lossy();
        let mut reader =
            IndexedFastaSequenceFile::new(&fasta).map_err(|e| reference_error(ch, e))?;
        let writer = HaplotypeVcf::open(ch, output, level)?;
        let header = self.vcf_header(Path::new(&fasta))?;
        let records = self.as_vcf(ch, &mut reader);
        let finish = writer.write(
            ch,
            &header,
            reader.getSequenceDictionary(),
            records.as_deref().unwrap_or_default(),
        );
        records?;
        finish
    }
}
