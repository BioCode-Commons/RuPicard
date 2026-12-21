//! Port of `picard/sam/markduplicates/EstimateLibraryComplexity.java` (owner: T16).

use super::elc_duplicates_finder::{Groups, bounds, failure, null};
use super::elc_duplicates_finder_resolver::ElcDuplicatesFinderResolver;
use super::util::abstract_mark_duplicates_command_line_program::caps;
use super::util::optical_duplicate_finder::{BASE, OpticalDuplicateFinder, locate};
use super::util::read_ends_for_mark_duplicates::End;
use super::util::read_ends_for_mate_cigar::record_error;
use crate::helpers::hts_pipeline2::{Codec as SpillCodec, spill};
use crate::helpers::{hts_metrics2::Report, hts_records as hts, hts_sort::info};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, SamReader,
    util::{SequenceUtil, SortingCollection, SortingCollectionCodec},
};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_jdk::java::lang::throwable::JResult;
use rupicard_spi::{
    functions::{self, Function, History, Key},
    runtime,
};
use std::{
    collections::BTreeMap,
    io::{self, Read, Write},
};

const CLASS: &str = "picard.sam.markduplicates.EstimateLibraryComplexity";

#[derive(Default)]
pub struct EstimateLibraryComplexity;

#[derive(Clone)]
pub(super) struct Pair {
    pub end: End,
    pub bases: [Vec<u8>; 2],
}

/// The barcode variant has all three fields, even when one or more are zero.
/// The two hash arrays are absent until initHashes is called.
pub struct PairedReadSequence {
    pub bases: [Option<Vec<u8>>; 2],
    pub hashes: [Option<Vec<i32>>; 2],
    pub barcodes: Option<[i32; 3]>,
    pub(super) end: End,
}
#[allow(non_snake_case)]
impl PairedReadSequence {
    pub fn new(bases: [Option<Vec<u8>>; 2], barcodes: Option<[i32; 3]>) -> Self {
        Self {
            bases,
            hashes: [None, None],
            barcodes,
            end: location(),
        }
    }
    pub fn set_location(&mut self, rg: i16, tile: i16, x: i32, y: i32) {
        self.end.rg = rg;
        self.end.tile = tile;
        self.end.x = x;
        self.end.y = y;
    }
    pub(super) fn reads(&self) -> JResult<[&[u8]; 2]> {
        Ok([
            self.bases[0].as_deref().ok_or_else(null)?,
            self.bases[1].as_deref().ok_or_else(null)?,
        ])
    }
    pub fn initHashes(&mut self, n: i32, skip: i32, length: i32) -> JResult<()> {
        for (hashes, read) in self.hashes.iter_mut().zip(&self.bases) {
            *hashes = Some(Self::getHashes(read.as_deref(), n, skip, length)?);
        }
        Ok(())
    }
    fn getHashes(read: Option<&[u8]>, n: i32, skip: i32, length: i32) -> JResult<Vec<i32>> {
        let size =
            usize::try_from(n).map_err(|_| failure("java.lang.NegativeArraySizeException"))?;
        if n == i32::MAX {
            return Err(failure("java.lang.OutOfMemoryError"));
        }
        let mut hashes = Vec::new();
        hashes
            .try_reserve_exact(size)
            .map_err(|_| failure("java.lang.OutOfMemoryError"))?;
        for k in 0..n {
            let mut hash = 1i32;
            let mut pos = skip.wrapping_add(k);
            while pos < length {
                let value = *read
                    .ok_or_else(null)?
                    .get(pos as usize)
                    .ok_or_else(bounds)?;
                hash = hash.wrapping_mul(31).wrapping_add(i32::from(value as i8));
                pos = pos.wrapping_add(n);
            }
            hashes.push(hash);
        }
        Ok(hashes)
    }
}

fn location() -> End {
    End {
        library: 0,
        barcode: [0; 3],
        first: (-1, -1),
        orientation: 0,
        second: (-1, -1),
        tile: -1,
        x: -1,
        y: -1,
        index: 0,
        mate_index: -1,
        rg: -1,
        optical_orientation: 0,
        score: 0,
    }
}

impl Pair {
    fn compare(&self, b: &Self, n: usize) -> i32 {
        self.bases[0][..n]
            .cmp(&b.bases[0][..n])
            .then_with(|| self.bases[1][..n].cmp(&b.bases[1][..n])) as i32
    }

    fn library<'a>(&self, groups: &'a [SAMReadGroupRecord]) -> &'a str {
        groups
            .get(self.end.rg as usize)
            .and_then(|rg| rg.getLibrary())
            .unwrap_or("Unknown")
    }
}

// PairedReadWithBarcodesCodec. Only complete pairs passing both quality
// checks enter the sort, so qualityOk is implicit on decode.
#[derive(Clone)]
struct Codec;
fn read<const N: usize>(input: &mut dyn Read) -> io::Result<[u8; N]> {
    let mut bytes = [0; N];
    input.read_exact(&mut bytes)?;
    Ok(bytes)
}

impl SortingCollectionCodec<Pair> for Codec {
    fn encode(&mut self, pair: &Pair, out: &mut dyn Write) -> io::Result<()> {
        let e = &pair.end;
        out.write_all(&e.rg.to_be_bytes())?;
        out.write_all(&e.tile.to_be_bytes())?;
        out.write_all(&e.x.to_be_bytes())?;
        out.write_all(&e.y.to_be_bytes())?;
        for bases in &pair.bases {
            out.write_all(&(bases.len() as i32).to_be_bytes())?;
            out.write_all(bases)?;
        }
        for n in e.barcode {
            out.write_all(&n.to_be_bytes())?;
        }
        Ok(())
    }
    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<Pair>> {
        let mut rg = [0; 2];
        if input.read(&mut rg[..1])? == 0 {
            return Ok(None);
        }
        input.read_exact(&mut rg[1..])?;
        let mut end = location();
        end.rg = i16::from_be_bytes(rg);
        end.tile = i16::from_be_bytes(read(input)?);
        end.x = i32::from_be_bytes(read(input)?);
        end.y = i32::from_be_bytes(read(input)?);
        let mut bases = [Vec::new(), Vec::new()];
        for b in &mut bases {
            b.resize(u32::from_be_bytes(read(input)?) as usize, 0);
            input.read_exact(b)?;
        }
        for n in &mut end.barcode {
            *n = i32::from_be_bytes(read(input)?);
        }
        Ok(Some(Pair { end, bases }))
    }
}

struct Pending {
    pair: Pair,
    first: bool,
    tag: Option<JavaString>,
    good: bool,
}

fn submit<T: Transport>(
    ch: &mut Channel<T>,
    batch: &mut Vec<Pending>,
    sort: &mut SortingCollection<Pair, Codec, impl Fn(&Pair, &Pair) -> i32>,
) -> Result<(), Fault> {
    // Same JVM operation as MarkDuplicates' read barcode column. Percent h
    // requests String.hashCode for every non-null tag in one format call.
    let values: Vec<_> = batch
        .iter()
        .filter_map(|p| p.tag.clone().map(Value::Str))
        .collect();
    if !values.is_empty() {
        let hashes = runtime::format(ch, &"%h\n".repeat(values.len()), &values)?.to_string_lossy();
        let mut it = hashes.lines();
        for p in batch.iter_mut().filter(|p| p.tag.is_some()) {
            p.pair.end.barcode[0] = u32::from_str_radix(it.next().unwrap_or_default(), 16)
                .map_err(|_| Fault::Internal("bad barcode hash".into()))?
                as i32;
        }
    }
    for p in batch.drain(..) {
        sort.add(p.pair).map_err(|e| {
            spill(ch, &e, SpillCodec::ReadPairs)
                .unwrap_or_else(|| hts::exception(ch, e.className(), e.getMessage()))
        })?;
    }
    Ok(())
}

fn order<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    names: &[String],
) -> Result<Vec<usize>, Fault> {
    if names.len() <= 1 {
        return Ok((0..names.len()).collect());
    }
    let mut h = History::new();
    let map = h.map(None);
    for name in names {
        let key = h.key(Key::Value(Value::Str(JavaString::of(name))));
        h.put(map, key);
    }
    h.ask(map);
    Ok(functions::orders(ch, caps, &[h])?[0][0]
        .iter()
        .map(|&n| n as usize)
        .collect())
}

#[derive(Default)]
struct Libraries {
    names: Vec<String>,
    groups: BTreeMap<String, Groups>,
}
impl Libraries {
    fn process<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        search: &mut ElcDuplicatesFinderResolver<'_>,
        reads: Vec<Pair>,
        groups: &[SAMReadGroupRecord],
    ) -> Result<(), Fault> {
        let mut by_library = BTreeMap::new();
        let mut names = Vec::new();
        for p in reads {
            let name = p.library(groups);
            by_library
                .entry(name)
                .or_insert_with(|| {
                    names.push(name.to_owned());
                    Vec::new()
                })
                .push(p);
        }
        for i in order(ch, caps, &names)? {
            let name = &names[i];
            let metrics = self.groups.entry(name.clone()).or_insert_with(|| {
                self.names.push(name.clone());
                Groups::default()
            });
            let mut pool: Vec<_> = by_library
                .remove(name.as_str())
                .unwrap()
                .into_iter()
                .map(|p| PairedReadSequence {
                    bases: p.bases.map(Some),
                    hashes: [None, None],
                    barcodes: Some(p.end.barcode),
                    end: p.end,
                })
                .collect();
            let mut slots: Vec<_> = (0..pool.len()).map(Some).collect();
            search
                .resolveAndSearch(&mut pool, &mut slots, metrics)
                .map_err(|e| Fault::Internal(e.to_string()))?;
        }
        Ok(())
    }

    fn write<T: Transport>(
        mut self,
        clp: &mut Clp<'_, T>,
        caps: &Caps,
        minimum: i32,
        output: &JavaString,
    ) -> Result<(), Fault> {
        let mut report = Report {
            rows: Vec::new(),
            histograms: Vec::new(),
        };
        for i in order(clp.ch, caps, &self.names)? {
            let name = &self.names[i];
            let groups = self
                .groups
                .remove(name)
                .ok_or_else(|| Fault::Internal("missing library".into()))?;
            let (hist, pairs, dups, optical) = groups.summarize(minimum);
            let percent = if pairs == 0 {
                0.
            } else {
                dups as f64 / pairs as f64
            };
            let size = estimate(clp.ch, caps, pairs - optical, pairs - dups)?;
            report.rows.push(vec![
                Value::Str(JavaString::of(name)),
                Value::Int(0),
                Value::Long(pairs),
                Value::Int(0),
                Value::Int(0),
                Value::Int(0),
                Value::Long(dups),
                Value::Long(optical),
                Value::double(percent),
                size.map_or_else(|| Value::Str(JavaString::of("")), Value::Long),
            ]);
            report.histograms.push((name.clone(), hist));
        }
        report.write(
            clp,
            output,
            "picard.sam.DuplicationMetrics",
            COLUMNS,
            "duplication_group_count",
        )
    }
}
const COLUMNS: &str = "LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\tUNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\tREAD_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE";

// DuplicationMetrics. Same bisection as the private MarkDuplicates helper.
fn estimate<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    pairs: i64,
    unique: i64,
) -> Result<Option<i64>, Fault> {
    if pairs <= 0 || pairs <= unique {
        return Ok(None);
    }
    let c = unique as f64;
    let mut f = |x: f64| -> Result<f64, Fault> {
        Ok(c / x - 1. + functions::math(ch, caps, Function::Exp, &[-(pairs as f64) / x])?[0])
    };
    let (mut lo, mut hi) = (1., 100.);
    if f(c)? < 0. {
        let msg = runtime::format(
            ch,
            "Invalid values for pairs and unique pairs: %d, %d",
            &[Value::Long(pairs), Value::Long(unique)],
        )?;
        return Err(hts::exception(
            ch,
            "java.lang.IllegalStateException",
            Some(msg.to_string_lossy()),
        ));
    }
    while f(hi * c)? > 0. {
        hi *= 10.;
    }
    for _ in 0..40 {
        let r = (lo + hi) / 2.;
        let u = f(r * c)?;
        if u == 0. {
            break;
        }
        if u > 0. {
            lo = r
        } else if u < 0. {
            hi = r
        }
    }
    Ok(Some((c * (lo + hi) / 2.) as i64))
}

impl<T: Transport> Program<T> for EstimateLibraryComplexity {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let common = hts::common(clp)?;
        let dirs: Vec<_> = clp
            .tmp_dir
            .iter()
            .map(JavaString::to_string_lossy)
            .collect();
        let output = JavaString::of(&hts::file(clp, CLASS, "OUTPUT")?);
        let (
            Value::List(input),
            Value::Str(tag),
            Value::Int(prefix),
            Value::Int(quality),
            Value::Double(rate),
            Value::Int(ratio),
            Value::Int(minimum),
            Value::Int(distance),
            Value::Long(max_set),
        ) = (
            hts::field(clp, CLASS, "INPUT")?,
            hts::field(clp, CLASS, "BARCODE_TAG")?,
            hts::field(clp, CLASS, "MIN_IDENTICAL_BASES")?,
            hts::field(clp, CLASS, "MIN_MEAN_QUALITY")?,
            hts::field(clp, CLASS, "MAX_DIFF_RATE")?,
            hts::field(clp, CLASS, "MAX_GROUP_RATIO")?,
            hts::field(clp, CLASS, "MIN_GROUP_COUNT")?,
            hts::field(clp, BASE, "OPTICAL_DUPLICATE_PIXEL_DISTANCE")?,
            hts::field(clp, BASE, "MAX_OPTICAL_DUPLICATE_SET_SIZE")?,
        )
        else {
            return Err(Fault::Internal("unexpected ELC arguments".into()));
        };
        let limit = common
            .max_records_in_ram
            .ok_or_else(|| Fault::Internal("missing pair limit".into()))?;
        let mut finder = OpticalDuplicateFinder::new();
        finder.optical_duplicate_pixel_distance = distance;
        finder.setMaxDuplicateSetSize(max_set);
        let mut search =
            ElcDuplicatesFinderResolver::new(f64::from_bits(rate), 0, prefix, true, Some(&finder));
        let prefix_length = prefix as usize;
        let tag = tag.to_string_lossy();
        let ch = &mut *clp.ch;
        let caps = caps(runtime::memory(ch)?.max)?;
        info(
            ch,
            CLASS,
            &format!("Will store {limit} read pairs in memory before sorting."),
        )?;
        let mut sort = SortingCollection::newInstanceFromPaths(
            Codec,
            |a: &Pair, b: &Pair| a.compare(b, prefix_length),
            limit,
            dirs,
        )
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        let mut progress = hts::Progress::new(ch)?;
        let mut groups = Vec::new();
        let mut warned = false;
        for item in input {
            let Value::File(path) = item else {
                return Err(Fault::Internal("expected ELC input file".into()));
            };
            let mut reader =
                hts::pipeline_reader(ch, &path.to_string_lossy(), &common.validation_stringency)?;
            let header = reader
                .getSharedFileHeader()
                .ok_or_else(|| Fault::Internal("missing header".into()))?;
            groups.extend_from_slice(header.getReadGroups());
            let mut pending = BTreeMap::new();
            let mut batch = Vec::new();
            let mut byte_count = 0;
            for row in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let r = row.map_err(|e| hts::read_error(ch, e))?;
                if !r.getReadPairedFlag() {
                    continue;
                }
                let first = r.getFirstOfPairFlag().map_err(|e| record_error(ch, e))?;
                if (!first && !r.getSecondOfPairFlag().map_err(|e| record_error(ch, e))?)
                    || r.isSecondaryOrSupplementary()
                {
                    continue;
                }
                let name = r.getReadName().unwrap_or("null");
                let old = pending.remove(name);
                let new = old.is_none();
                let mut p = if let Some(old) = old {
                    old
                } else {
                    let mut end = location();
                    locate(ch, &mut end, name, -1, &mut warned)?;
                    if end.tile != -1
                        && let Some(rg) = r.getReadGroup().map_err(|e| record_error(ch, e))?
                    {
                        end.rg = groups.iter().position(|g| g == rg).map_or(-1, |i| i as i16);
                    }
                    Pending {
                        pair: Pair {
                            end,
                            bases: Default::default(),
                        },
                        first,
                        tag: None,
                        good: true,
                    }
                };
                let mut bases = r.getReadBases().unwrap_or_default().to_vec();
                let quals = r.getBaseQualities().unwrap_or_default();
                let passed = if bases.len() < prefix_length
                    || bases[..prefix_length]
                        .iter()
                        .copied()
                        .any(SequenceUtil::isNoCall)
                {
                    false
                } else {
                    if quals.len() < bases.len() {
                        return Err(hts::exception(
                            ch,
                            "java.lang.ArrayIndexOutOfBoundsException",
                            Some(format!(
                                "Index {} out of bounds for length {}",
                                quals.len(),
                                quals.len()
                            )),
                        ));
                    }
                    let sum = quals[..bases.len()]
                        .iter()
                        .fold(0i32, |s, &q| s.wrapping_add(i32::from(q as i8)));
                    sum / bases.len() as i32 >= quality
                };
                p.good &= passed;
                if r.getReadNegativeStrandFlag() {
                    SequenceUtil::reverseComplementInPlace(&mut bases);
                }
                p.pair.bases[usize::from(!first)] = bases;
                if first {
                    p.tag = r
                        .getStringAttribute(&tag)
                        .map_err(|e| record_error(ch, e.into()))?
                        .map(JavaString::of);
                }
                if new {
                    pending.insert(name.to_owned(), p);
                } else if p.first != first && p.good {
                    byte_count += p.pair.bases[0].len()
                        + p.pair.bases[1].len()
                        + p.tag.as_ref().map_or(0, |s| 2 * s.0.len())
                        + 64;
                    batch.push(p);
                    if batch.len() >= caps.records.min(4096) as usize
                        || byte_count >= caps.bytes.min(1024 * 1024) as usize
                    {
                        submit(ch, &mut batch, &mut sort)?;
                        byte_count = 0;
                    }
                }
                progress.record(ch, CLASS, "Read", &r)?;
            }
            submit(ch, &mut batch, &mut sort)?;
            drop(pending);
            reader.close().map_err(|e| hts::read_error(ch, e))?;
        }
        let line = runtime::format(
            ch,
            "Finished reading - read %d records - moving on to scanning for duplicates.",
            &[Value::Long(progress.count)],
        )?;
        info(ch, CLASS, &line.to_string_lossy())?;
        let mut it = sort.iterator().map_err(|e| {
            spill(ch, &e, SpillCodec::ReadPairs)
                .unwrap_or_else(|| hts::exception(ch, e.className(), e.getMessage()))
        })?;
        let mut next = it
            .next()
            .transpose()
            .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        let mut libraries = Libraries::default();
        let mut processed = 0i32;
        let mut last = runtime::now(ch)?.0;
        let denominator = functions::pow(ch, &caps, &[(4., f64::from(prefix * 2))])?[0] as i32;
        let mean = (progress.count / 2 / i64::from(denominator)).max(1) as i32;
        while let Some(first) = next.take() {
            let mut group = vec![first];
            while let Some(pair) = it
                .next()
                .transpose()
                .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?
            {
                if group[0].compare(&pair, prefix_length) != 0 {
                    next = Some(pair);
                    break;
                }
                group.push(pair);
            }
            if group.len() as i32 > mean.wrapping_mul(ratio) {
                let [a, b] = &group[0].bases;
                let message = format!(
                    "Omitting group with over {ratio} times the expected mean number of read pairs. Mean={mean}, Actual={}. Prefixes: {} / {}",
                    group.len(),
                    String::from_utf8_lossy(&a[..prefix_length]),
                    String::from_utf8_lossy(&b[..prefix_length])
                );
                runtime::log(
                    ch,
                    CLASS,
                    runtime::Level::Warning,
                    None,
                    &[Value::Str(JavaString::of(&message))],
                )?;
                ch.flush()?;
            } else {
                libraries.process(ch, &caps, &mut search, group, &groups)?;
                processed = processed.wrapping_add(1);
                if last < runtime::now(ch)?.0 - 60000 {
                    info(ch, CLASS, &format!("Processed {processed} groups."))?;
                    last = runtime::now(ch)?.0;
                }
            }
        }
        it.close();
        drop(it);
        sort.cleanup();
        libraries.write(clp, &caps, minimum, &output)?;
        Ok(0)
    }
}
