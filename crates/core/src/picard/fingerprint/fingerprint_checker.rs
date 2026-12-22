//! Port of `picard/fingerprint/FingerprintChecker.java` (owner: U-FP).
use super::haplotype_probabilities_from_sequence::{self as sequence, Observations};
use super::{
    fingerprint::{Call, Fingerprint},
    haplotype_block::Block,
    haplotype_map::HaplotypeMap as NativeMap,
    haplotype_probabilities::{Likelihood, set_logs},
    snp::Snp,
};
use crate::helpers::{
    hts_records::exception,
    hts_vcf::{read_error, unmapped},
    hts_wgs::caps,
};
use crate::picard::picard_exception::picard_exception_from;
use crate::{helpers::hts_records, picard::picard_exception::picard_exception};
use ruhtsjdk::htsjdk::samtools::{
    SamReader, SortOrder,
    util::{IntervalList, SamLocusIterator},
};
use ruhtsjdk::htsjdk::{
    samtools::{SAMSequenceDictionary, util::SequenceUtil},
    variant::{
        variantcontext::{GenotypeLikelihoods, VariantContext},
        vcf::{VCFFileReader, VCFReader},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    functions::{self, History, Key},
    runtime,
};
use std::collections::BTreeMap;

pub(super) const CLASS: &str = "picard.fingerprint.FingerprintChecker";

pub(super) fn compare_dicts<T: Transport>(
    ch: &mut Channel<T>,
    first: Option<&SAMSequenceDictionary>,
    second: Option<&SAMSequenceDictionary>,
    message: &str,
) -> Result<(), Fault> {
    SequenceUtil::assertSequenceDictionariesEqualWithPrefix(first, second, true).map_err(|e| {
        match exception(ch, e.className(), Some(e.getMessage())) {
            Fault::Thrown(t) => picard_exception_from(ch, &JavaString::of(message), &t),
            f => f,
        }
    })
}

pub(super) fn check_active<T: Transport>(
    ch: &mut Channel<T>,
    map: &HaplotypeMap,
    dict: &SAMSequenceDictionary,
) -> Result<(), Fault> {
    let header = map.intervals.getHeader();
    let all = header.getSequenceDictionary();
    let active = map
        .blocks
        .iter()
        .map(|b| header.getSequenceIndex(b.first().chrom.as_str()) + 1)
        .max()
        .unwrap_or(all.size());
    if dict.size() < active {
        return Err(exception(
            ch,
            "htsjdk.samtools.util.SequenceUtil$SequenceListsDifferException",
            Some(
                "Dictionary on fingerprinted file smaller than that on Haplotype Database!".into(),
            ),
        ));
    }
    let active =
        SAMSequenceDictionary::fromSequences(all.getSequences()[..active as usize].to_vec())
            .map_err(Fault::Internal)?;
    compare_dicts(
        ch,
        Some(&active),
        Some(dict),
        "Dictionary on fingerprinted file does not match dictionary in Haplotype Database.",
    )
}

pub(super) fn vcf<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<VCFFileReader, Fault> {
    VCFFileReader::withRequirement(path.to_string_lossy(), false)
        .map_err(|e| read_error(ch, path, e))
}

// AlleleSubsettingUtils.subsetVCToMatchSnp. Prefer an actual alternate
// over <NON_REF>. A matching multi-allelic site needs the subset PLs.
fn selected_alt(vc: &VariantContext, snp: &Snp) -> Option<usize> {
    if vc.isFiltered() {
        return None;
    }
    let &[reference] = vc.getReference().getBases() else {
        return None;
    };
    let index = snp.alleles.iter().position(|&a| a == reference)?;
    let alt = snp.alleles[1 - index];
    vc.getAlternateAlleles()
        .iter()
        .position(|a| a.getBases() == [alt])
        .or_else(|| {
            vc.getAlternateAlleles()
                .iter()
                .position(|a| a.getDisplayString() == "<NON_REF>")
        })
        .map(|i| i + 1)
}

fn add_variant<'a>(
    fp: &mut Fingerprint<'a>,
    vc: &VariantContext,
    sample: &str,
    block: &'a Block,
    snp: &'a Snp,
    alt: usize,
) -> Result<(), Fault> {
    let gt = vc
        .getGenotype(sample)
        .map_err(unmapped)?
        .ok_or_else(|| Fault::Internal("missing VCF genotype".into()))?;
    let (likelihood, representative) = if let Some(pl) = gt.getPL() {
        let subset;
        let selected = if vc.isBiallelic() {
            pl
        } else {
            if pl.len() == 3 {
                return Ok(());
            }
            let indices = GenotypeLikelihoods::getPLIndicesOfAlleles(0, alt as i32);
            if indices.iter().any(|&i| i as usize >= pl.len()) {
                return Err(Fault::Internal("short multi-allelic PL".into()));
            }
            let values = indices.map(|i| pl[i as usize]);
            let min = values[0].min(values[1]).min(values[2]);
            subset = values.map(|x| x.wrapping_sub(min));
            &subset
        };
        let gl = GenotypeLikelihoods::fromPLs(selected);
        let Some(&[a, b, c]) = gl.getAsVector().map_err(unmapped)? else {
            return Err(Fault::Internal("wrong PL count".into()));
        };
        let values = if vc.getReference().getBases() == [snp.alleles[0]] {
            [a, b, c]
        } else {
            [c, b, a]
        };
        (Likelihood::Log(values), block.first())
    } else {
        if !vc.isBiallelic() || gt.isNoCall() || fp.contains_key(&block.key()) {
            return Ok(());
        }
        let first = gt.getAllele(0).map_err(unmapped)?;
        let base = if first.isNonRefAllele() {
            if vc.getReference().getBases() == [snp.alleles[0]] {
                snp.alleles[1]
            } else {
                snp.alleles[0]
            }
        } else {
            *first
                .getBases()
                .first()
                .ok_or_else(|| Fault::Internal("no genotype allele".into()))?
        };
        let hom = gt.isHom();
        let probs = [
            hom && base == snp.alleles[0],
            !hom,
            hom && base == snp.alleles[1],
        ]
        .map(|matches| if matches { 1.0 - 0.01 } else { 0.01 / 2.0 });
        (Likelihood::Genotype(probs), snp)
    };
    fp.insert(
        block.key(),
        Call {
            snp: representative,
            maf: block.maf,
            likelihood,
            counts: [0; 2],
        },
    );
    Ok(())
}

/// loadFingerprints with a specific sample. Stock adds empty fingerprints
/// for every other header sample even when the caller selected just one.
pub(super) fn load<'a, T: Transport>(
    ch: &mut Channel<T>,
    map: &'a HaplotypeMap,
    path: &JavaString,
    sample: &str,
) -> Result<Vec<(String, Fingerprint<'a>)>, Fault> {
    let mut reader = vcf(ch, path)?;
    let header = reader.getFileHeader();
    let names = header.getGenotypeSamples().to_vec();
    let dict = header
        .getSequenceDictionary()
        .map_err(unmapped)?
        .ok_or_else(|| Fault::Internal("VCF has no dictionary".into()))?;
    check_active(ch, map, &dict)?;
    let loci = map
        .blocks
        .iter()
        .flat_map(|b| {
            b.snps
                .iter()
                .map(move |s| ((s.chrom.as_str(), s.pos), (b, s)))
        })
        .collect::<BTreeMap<_, _>>();
    let mut selected = Fingerprint::new();
    let mut any = false;
    if reader.isQueryable().map_err(unmapped)? {
        let mut sorted = loci.values().collect::<Vec<_>>();
        sorted.sort_by(|(_, l), (_, r)| {
            l.chrom
                .encode_utf16()
                .cmp(r.chrom.encode_utf16())
                .then(l.pos.cmp(&r.pos))
        });
        for (_, snp) in sorted {
            let rows = reader
                .query(&snp.chrom, snp.pos, snp.pos)
                .map_err(|e| read_error(ch, path, e))?
                .collect::<Result<Vec<_>, _>>()
                .map_err(|e| read_error(ch, path, e))?;
            if let Some(vc) = rows.iter().find(|v| selected_alt(v, snp).is_some()) {
                any = true;
                if let Some(&(b, s)) = loci.get(&(vc.getContig(), vc.getStart()))
                    && let Some(alt) = selected_alt(vc, s)
                {
                    add_variant(&mut selected, vc, sample, b, s, alt)?;
                }
            }
        }
    } else {
        runtime::log(
            ch,
            CLASS,
            runtime::Level::Warning,
            None,
            &[Value::Str(JavaString::of(&format!(
                "Couldn't find index for file {} going to read through it all.",
                path.to_string_lossy()
            )))],
        )?;
        for row in reader.iterator().map_err(|e| read_error(ch, path, e))? {
            let vc = row.map_err(|e| read_error(ch, path, e))?;
            any = true;
            if let Some(&(b, s)) = loci.get(&(vc.getContig(), vc.getStart()))
                && let Some(alt) = selected_alt(&vc, s)
            {
                add_variant(&mut selected, &vc, sample, b, s, alt)?;
            }
        }
    }
    let caps = caps(ch)?;
    let mut ll = selected
        .values_mut()
        .filter_map(|c| match &mut c.likelihood {
            Likelihood::Log(v) => Some(v),
            _ => None,
        })
        .collect::<Vec<_>>();
    let mut rows = ll.iter().map(|v| **v).collect::<Vec<_>>();
    set_logs(ch, &caps, &mut rows)?;
    for (p, v) in ll.iter_mut().zip(rows) {
        **p = v;
    }
    let mut history = History::new();
    let slot = history.map(None);
    if any {
        let key = history.key(Key::Value(Value::Str(JavaString::of(sample))));
        history.put(slot, key);
    }
    for name in &names {
        let key = history.key(Key::Value(Value::Str(JavaString::of(name))));
        history.compute_if_absent(slot, key);
    }
    history.ask(slot);
    let mut result = Vec::new();
    for &id in &functions::orders(ch, &caps, &[history])?[0][0] {
        let name = if any && id == 0 {
            sample
        } else {
            &names[id as usize - usize::from(any)]
        };
        let calls = if name == sample {
            std::mem::take(&mut selected)
        } else {
            Fingerprint::new()
        };
        result.push((name.to_owned(), calls));
    }
    Ok(result)
}

pub(super) type Observed<'a> = Vec<(Option<String>, Fingerprint<'a>)>;

pub(super) fn read_sample<T: Transport>(
    ch: &mut Channel<T>,
    path: &str,
) -> Result<Option<String>, Fault> {
    let reader = hts_records::open(ch, path, "STRICT")?;
    let header = reader
        .getFileHeader()
        .ok_or_else(|| Fault::Internal("no SAM header".into()))?;
    let mut sample = None;
    for rg in header.getReadGroups() {
        if sample.is_some() && sample != rg.getSample() {
            return Err(picard_exception(
                ch,
                &JavaString::of(
                    "inputPath SAM/BAM file must not contain data from multiple samples.",
                ),
            ));
        }
        sample = rg.getSample();
    }
    Ok(sample.map(str::to_owned))
}

pub(super) fn reads<'a, T: Transport>(
    ch: &mut Channel<T>,
    map: &'a HaplotypeMap,
    path: &JavaString,
) -> Result<Observed<'a>, Fault> {
    let mut reader = hts_records::pipeline_reader(ch, &path.to_string_lossy(), "STRICT")?;
    let uri = runtime::hts_path_uri_string(ch, path)?
        .ok_or_else(|| Fault::Internal("missing SAM URI".into()))?;
    let (level, action) = if reader.hasIndex() {
        (runtime::Level::Info, "Reading an indexed file")
    } else {
        (
            runtime::Level::Warning,
            "Operating without an index! We could be here for a while.",
        )
    };
    runtime::log(
        ch,
        CLASS,
        level,
        None,
        &[Value::str(&format!("{action} ({})", uri.to_string_lossy()))],
    )?;
    let header = reader
        .getFileHeader()
        .ok_or_else(|| Fault::Internal("no SAM header".into()))?;
    check_active(ch, map, header.getSequenceDictionary())?;
    let ordered = map.intervals.sorted().map_err(Fault::Internal)?;
    let mut intervals = IntervalList::new(header.tryClone().map_err(unmapped)?);
    intervals
        .addall(ordered.getIntervals().iter().cloned())
        .map_err(Fault::Internal)?;
    let groups = intervals.getHeader().getReadGroups();
    let sort = intervals.getHeader().getSortOrder();
    use crate::helpers::hts_pipeline2::locus_error;
    let log = crate::helpers::hts_fingerprint::LocusLog::new();
    let result = SamLocusIterator::withIntervals(&mut reader, &intervals);
    log.replay(ch)?;
    let mut iter = result.map_err(|e| locus_error(ch, e))?;
    iter.setEmitUncoveredLoci(true)
        .map_err(|e| locus_error(ch, e))?;
    iter.setMappingQualityScoreCutoff(10);
    iter.setQualityScoreCutoff(20)
        .map_err(|e| locus_error(ch, e))?;
    let file = std::sync::Arc::new(rupicard_jdk::java::lang::j_str::JStr::from_slice(
        uri.units(),
    ));
    // Preserve successful input handling even if tree tie order is VM-specific.
    let (order, _identity_tie) = read_group_order(groups, Some(file));
    let mut ids = BTreeMap::new();
    let mut owners = BTreeMap::new();
    for (index, rg) in groups.iter().enumerate() {
        let owner = *owners
            .entry((rg.getPlatformUnit(), rg.getLibrary(), rg.getSample()))
            .or_insert(index);
        ids.insert(rg.getId(), owner);
    }
    let n = map.blocks.len();
    let mut cells = (0..n * groups.len())
        .map(|_| Observations::default())
        .collect::<Vec<_>>();
    let loci = map
        .blocks
        .iter()
        .enumerate()
        .flat_map(|(i, b)| {
            b.snps
                .iter()
                .map(move |s| ((s.chrom.as_str(), s.pos), (i, s)))
        })
        .collect::<BTreeMap<_, _>>();
    let mut used = std::collections::BTreeSet::new();
    for locus in iter {
        log.replay(ch)?;
        let info = locus.map_err(|e| locus_error(ch, e))?;
        let key = (info.getSequenceName().unwrap_or(""), info.getPosition());
        let &(block, snp) = loci
            .get(&key)
            .ok_or_else(|| Fault::Internal("unknown locus".into()))?;
        for row in info.getRecordAndOffsets() {
            let record = row.getRecord();
            let name = record.getReadName().unwrap_or("null");
            let Some(group) = record
                .getReadGroup()
                .map_err(unmapped)?
                .and_then(|rg| ids.get(&rg.getId()))
            else {
                let msg = JavaString::of(&format!(
                    "Found read with no readgroup: {name} in file: {}",
                    path.to_string_lossy()
                ));
                runtime::log(
                    ch,
                    CLASS,
                    runtime::Level::Error,
                    None,
                    &[Value::Str(msg.clone())],
                )?;
                return Err(picard_exception(ch, &msg));
            };
            if used.insert(name.to_owned()) {
                let base = (row.getReadBase().map_err(Fault::Internal)? as u8).to_ascii_uppercase();
                let qual = row.getBaseQuality().map_err(Fault::Internal)?;
                let allele = snp.alleles.iter().position(|&b| b == base).unwrap_or(2);
                cells[*group * n + block]
                    .bases
                    .push((allele, i32::from(qual)));
            }
        }
    }
    log.replay(ch)?;
    if used.is_empty() && sort != SortOrder::coordinate {
        return Err(picard_exception(
            ch,
            &JavaString::of(&format!(
                "Couldn't even find one locus with reads to fingerprint in file {}, which in addition isn't coordinate-sorted. Please sort the file and try again.",
                path.to_string_lossy()
            )),
        ));
    }
    sequence::accumulate(ch, &mut cells)?;
    Ok(order
        .into_iter()
        .map(|i| {
            (
                groups[i].getPlatformUnit().map(str::to_owned),
                sequence::calls(map, &cells[i * n..(i + 1) * n]),
            )
        })
        .collect())
}

use super::fingerprint_id_details::{FingerprintIdDetails, Text};
use crate::picard::util::graph_utils::{GraphKey, map_order};
use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;
use std::{cell::Cell, cmp::Ordering, collections::HashSet};

/// HashMap.put retains the first equal key. Only tree nodes with equal
/// full hashes of distinct keys depend on the VM's identity tie breaker.
/// Record those comparisons rather than inventing an identity hash.
#[derive(PartialEq)]
struct GroupKey<'a> {
    first: usize,
    hash: i32,
    identity_tie: &'a Cell<bool>,
}
impl GraphKey for GroupKey<'_> {
    fn graph_hash(&self) -> i32 {
        self.hash
    }
    fn graph_compare(&self, other: &Self) -> Ordering {
        if self.first != other.first {
            self.identity_tie.set(true);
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
                identity_tie: &tie,
            });
        }
    }
    let order = map_order(&keys)
        .into_iter()
        .map(|index| keys[index].first)
        .collect();
    (order, tie.get())
}

// Adapter for the legacy reader. Parsing and ordering are shared with
// the native API, including VCF input and deferred text anchors.
pub(super) struct ReaderMap {
    pub intervals: IntervalList,
    pub blocks: Vec<Block>,
}
type HaplotypeMap = ReaderMap;
impl ReaderMap {
    pub fn read<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<Self, Fault> {
        let parsed = NativeMap::from_file(Some(std::path::Path::new(&path.to_string_lossy())))
            .map_err(|e| {
                let msg = e.to_string();
                let (kind, detail) = msg
                    .split_once(": ")
                    .unwrap_or(("picard.PicardException", &msg));
                exception(ch, kind, Some(detail.to_owned()))
            })?;
        let header = parsed.getHeader().expect("parsed map header");
        let mut intervals = IntervalList::new(
            header
                .borrow()
                .tryClone()
                .map_err(|e| Fault::Internal(e.to_string()))?,
        );
        let mut blocks = Vec::new();
        for b in parsed.getHaplotypes().values().into_iter().flatten() {
            let mut output = Block::new(b.borrow().getMaf());
            for s in b.borrow().getSnps().values() {
                let chrom = s.getChrom().unwrap().to_string_lossy();
                let name = s.getName().unwrap().to_string_lossy();
                let pos = s.getPos();
                intervals
                    .add(
                        ruhtsjdk::htsjdk::samtools::util::Interval::withStrandAndName(
                            chrom.as_str(),
                            pos,
                            pos,
                            false,
                            Some(&name),
                        ),
                    )
                    .map_err(Fault::Internal)?;
                let mut snp = Snp {
                    chrom,
                    pos,
                    name,
                    alleles: [s.getAllele1(), s.getAllele2()],
                };
                snp.validate(ch)?;
                output.add(ch, snp)?;
            }
            blocks.push(output);
        }
        Ok(Self { intervals, blocks })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn order_retains_first_key() {
        let mut a = SAMReadGroupRecord::new("a");
        let mut b = SAMReadGroupRecord::new("b");
        a.setPlatformUnit(Some("unit.1"));
        b.setPlatformUnit(Some("unit.1"));
        assert_eq!(read_group_order(&[a, b], None), (vec![0], false));
    }
}
