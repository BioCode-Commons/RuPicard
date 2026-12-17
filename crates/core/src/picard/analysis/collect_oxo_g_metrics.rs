//! Port of `picard/analysis/CollectOxoGMetrics.java` (owner: T13).

use super::single_pass_sam_program::boolean;
use crate::helpers::hts_metrics2::{Report, pair_error};
use crate::helpers::hts_metrics3::{bounds, check_dictionary, integer, null, set_order};
use crate::helpers::hts_records::{self as hts, exception, field};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::filter::{
    DuplicateReadFilter, InsertSizeFilter, SamRecordFilter, SecondaryAlignmentFilter,
};
use ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFileWalker;
use ruhtsjdk::htsjdk::samtools::util::{
    IntervalList, LocusInfo, LocusIteratorError, SamLocusIterator, SequenceUtil,
};
use ruhtsjdk::htsjdk::samtools::{SamReader, SamReaderFactory, ValidationStringency};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, functions, runtime};
use std::collections::BTreeMap;

const COLUMNS: &str = concat!(
    "SAMPLE_ALIAS\tLIBRARY\tCONTEXT\tTOTAL_SITES\tTOTAL_BASES\tREF_NONOXO_BASES\tREF_OXO_BASES\tREF_TOTAL_BASES\t",
    "ALT_NONOXO_BASES\tALT_OXO_BASES\tOXIDATION_ERROR_RATE\tOXIDATION_Q\tC_REF_REF_BASES\tG_REF_REF_BASES\t",
    "C_REF_ALT_BASES\tG_REF_ALT_BASES\tC_REF_OXO_ERROR_RATE\tC_REF_OXO_Q\tG_REF_OXO_ERROR_RATE\tG_REF_OXO_Q"
);

/// Counts in output order. Both commands use these same rate calculations.
#[derive(Default)]
pub(super) struct Cpcg {
    pub library: String,
    pub context: String,
    pub sites: i32,
    pub alleles: [i64; 4],
    pub bias: [i64; 4],
}

impl Cpcg {
    fn rates(&self) -> [f64; 3] {
        let [_, _, control, oxo] = self.alleles;
        let [cr, gr, ca, ga] = self.bias;
        let c = ca as f64 / ca.wrapping_add(cr) as f64;
        let g = ga as f64 / ga.wrapping_add(gr) as f64;
        let floor = |x: f64| if x < 1e-10 { 1e-10 } else { x };
        [
            oxo.wrapping_sub(control).max(1) as f64 / self.total() as f64,
            floor(c - g),
            floor(g - c),
        ]
    }
    fn total(&self) -> i64 {
        self.alleles.into_iter().fold(0, i64::wrapping_add)
    }
}

pub(super) fn write_cpcg<T: Transport>(
    clp: &mut Clp<'_, T>,
    caps: &Caps,
    output: &JavaString,
    sample: &str,
    rows: Vec<Cpcg>,
) -> Result<(), Fault> {
    let mut report = Report::default();
    let rates: Vec<_> = rows.iter().flat_map(Cpcg::rates).collect();
    let logs = functions::math(clp.ch, caps, functions::Function::Log10, &rates)?;
    for (i, m) in rows.into_iter().enumerate() {
        let [r0, r1, a0, a1] = m.alleles;
        let mut row = vec![
            Value::str(sample),
            Value::str(&m.library),
            Value::str(&m.context),
            Value::Int(m.sites),
            Value::Long(m.total()),
            Value::Long(r0),
            Value::Long(r1),
            Value::Long(r0.wrapping_add(r1)),
            Value::Long(a0),
            Value::Long(a1),
        ];
        for j in 0..3 {
            if j == 1 {
                row.extend(m.bias.map(Value::Long));
            }
            row.extend([
                Value::double(rates[i * 3 + j]),
                Value::double(-10. * logs[i * 3 + j]),
            ]);
        }
        report.rows.push(row);
    }
    report.write(
        clp,
        output,
        "picard.analysis.CollectOxoGMetrics$CpcgMetrics",
        COLUMNS,
        "",
    )
}

const CLASS: &str = "picard.analysis.CollectOxoGMetrics";
#[derive(Default)]
pub struct CollectOxoGMetrics;

fn log<T: Transport>(ch: &mut Channel<T>, parts: &[Value]) -> Result<(), Fault> {
    runtime::log(ch, CLASS, runtime::Level::Info, None, parts)
}

// HTSJDK ListMap.add inserts a new list once for each distinct context.
fn context_order<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    size: usize,
) -> Result<Vec<String>, Fault> {
    let kmers = SequenceUtil::generateAllKmers((2 * size + 1) as i32)
        .map_err(|e| exception(ch, e.className(), Some(e.getMessage())))?;
    let contexts = set_order(
        ch,
        caps,
        kmers
            .into_iter()
            .filter(|k| k[size] == b'C')
            .map(|k| String::from_utf8_lossy(&k).into_owned())
            .collect(),
    )?;
    log(
        ch,
        &[
            Value::str("Generated "),
            Value::Int(contexts.len() as i32),
            Value::str(" context strings."),
        ],
    )?;
    let mut history = functions::History::new();
    let map = history.map(None);
    for s in &contexts {
        let key = history.key(functions::Key::Value(Value::str(s)));
        history.put(map, key);
    }
    history.ask(map);
    Ok(functions::orders(ch, caps, &[history])?[0][0]
        .iter()
        .map(|&n| contexts[n as usize].clone())
        .collect())
}

// The admitted flanks are 0..=2. Index only the ACGT words generated
// above. Their *row order* still comes from the two JVM collections.
fn context_code(bases: &[u8], reverse: bool) -> Option<usize> {
    let mut code = 0;
    for &b in bases {
        let digit = match b.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => return None,
        };
        if reverse {
            code = (code >> 2) | ((3 - digit) << (2 * (bases.len() - 1)));
        } else {
            code = (code << 2) | digit;
        }
    }
    Some(code)
}

struct Calculators {
    rows: Vec<Cpcg>,
    group_library: BTreeMap<String, usize>,
    seen: Vec<bool>,
    min_q: i32,
    use_oq: bool,
}
impl Calculators {
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        locus: &LocusInfo,
        reference: u8,
        start: usize,
    ) -> Result<(), Fault> {
        use ruhtsjdk::htsjdk::samtools::{SAMRecordError, SAMTag, SAMTagValue};

        self.seen.fill(false);
        for item in locus.getRecordAndOffsets() {
            let rec = item.getRecord();
            let offset = item.getOffset() as usize;
            let oq = if self.use_oq {
                rec.getOriginalBaseQualities()
                    .map_err(|e| pair_error(ch, e.into()))?
            } else {
                None
            };
            let qualities = oq
                .as_deref()
                .or_else(|| rec.getBaseQualities())
                .unwrap_or_default();
            let q = *qualities
                .get(offset)
                .ok_or_else(|| bounds(ch, offset, qualities.len()))? as i8;
            if i32::from(q) < self.min_q {
                continue;
            }
            // Resolve the immutable header's group -> library mapping once.
            // Keep the checked attribute access after the quality test. Use the
            // original getter for the cast exception on a non-string RG.
            let rg = rec
                .getAttribute(SAMTag::RG)
                .map_err(|e| pair_error(ch, SAMRecordError::from(e).into()))?;
            let id = match rg {
                Some(SAMTagValue::String(s)) => Some(s.as_str()),
                _ => rec
                    .getReadGroup()
                    .map_err(|e| pair_error(ch, e.into()))?
                    .and_then(|group| group.getId()),
            };
            let &lib = id.and_then(|key| self.group_library.get(key))
                .ok_or_else(||null(ch,r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getLibrary()" because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#))?;
            let base = item.getReadBase().map_err(Fault::Internal)? as u8;
            let alt = base != reference;
            if alt && base != if reference == b'C' { b'A' } else { b'T' } {
                continue;
            }
            let second = rec.getReadPairedFlag()
                && rec
                    .getSecondOfPairFlag()
                    .map_err(|e| pair_error(ch, e.into()))?;
            let oxo = (reference == b'G') ^ rec.getReadNegativeStrandFlag() ^ second;
            let row = &mut self.rows[start + lib];
            if !self.seen[lib] {
                row.sites = row.sites.wrapping_add(1);
                self.seen[lib] = true;
            }
            for count in [
                &mut row.alleles[2 * usize::from(alt) + usize::from(oxo)],
                &mut row.bias[2 * usize::from(alt) + usize::from(reference == b'G')],
            ] {
                *count = count.wrapping_add(1);
            }
        }
        Ok(())
    }
}

fn locus_error<T: Transport>(ch: &mut Channel<T>, e: LocusIteratorError) -> Fault {
    exception(ch, e.className(), e.getMessage())
}

impl<T: Transport> Program<T> for CollectOxoGMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = JavaString::of(&hts::file(clp, CLASS, "INPUT")?);
        let out = JavaString::of(&hts::file(clp, CLASS, "OUTPUT")?);
        bytes::assert_file_is_writable(clp.ch, &out)?;
        let reference = clp
            .reference_sequence
            .clone()
            .ok_or_else(|| Fault::Internal("missing reference".into()))?;
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference.to_string_lossy())
            .map_err(|e| exception(clp.ch, e.getClassName(), e.getMessage().map(str::to_owned)))?;
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(
            ValidationStringency::valueOf(&hts::common(clp)?.validation_stringency)
                .map_err(Fault::Internal)?,
        );
        factory
            .referenceSequence(reference.to_string_lossy())
            .map_err(|e| exception(clp.ch, e.className(), e.getMessage()))?;
        let mut reader = factory
            .open(input.to_string_lossy())
            .map_err(|e| exception(clp.ch, e.className(), e.getMessage()))?;
        let header = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing header".into()))?;
        check_dictionary(clp.ch, header, &walker, &input, &reference)?;
        let groups = header.getReadGroups();
        if groups.is_empty() {
            return Err(picard_exception(
                clp.ch,
                &JavaString::of(
                    "This analysis requires a read group entry in the alignment file header",
                ),
            ));
        }
        let caps = caps(runtime::memory(clp.ch)?.max)?;
        let samples = set_order(
            clp.ch,
            &caps,
            groups
                .iter()
                .map(|g| g.getSample().unwrap_or("UnknownSample").into())
                .collect(),
        )?;
        let libs = set_order(
            clp.ch,
            &caps,
            groups
                .iter()
                .map(|g| g.getLibrary().unwrap_or("UnknownLibrary").into())
                .collect(),
        )?;
        let size = integer(clp, CLASS, "CONTEXT_SIZE")? as usize;
        let libraries: BTreeMap<_, _> = libs
            .iter()
            .enumerate()
            .map(|(i, s)| (s.as_str(), i))
            .collect();
        let mut group_library = BTreeMap::new();
        for group in groups {
            if let Some(id) = group.getId() {
                group_library.insert(
                    id.to_owned(),
                    libraries[group.getLibrary().unwrap_or("UnknownLibrary")],
                );
            }
        }
        let mut calc = Calculators {
            rows: Vec::new(),
            seen: vec![false; libs.len()],
            group_library,
            min_q: integer(clp, CLASS, "MINIMUM_QUALITY_SCORE")?,
            use_oq: boolean(clp, CLASS, "USE_OQ")?,
        };
        let mut index = vec![None; 1 << (2 * (2 * size + 1))];
        for context in context_order(clp.ch, &caps, size)? {
            let code = context_code(context.as_bytes(), false)
                .ok_or_else(|| Fault::Internal("non-ACGT generated context".into()))?;
            index[code] = Some(calc.rows.len());
            for library in &libs {
                calc.rows.push(Cpcg {
                    context: context.clone(),
                    library: library.clone(),
                    ..Default::default()
                });
            }
        }
        log(clp.ch, &[Value::str("Loading dbSNP File: null")])?;
        let intervals = match field(clp, CLASS, "INTERVALS")? {
            Value::File(p) => Some(
                IntervalList::fromFile(p.to_string_lossy())
                    .map_err(|e| Fault::Internal(e.to_string()))?
                    .uniqued()
                    .map_err(Fault::Internal)?,
            ),
            _ => None,
        };
        let mut loci = if let Some(list) = &intervals {
            SamLocusIterator::withOptions(&mut reader, Some(list), false)
        } else {
            SamLocusIterator::new(&mut reader)
        }
        .map_err(|e| locus_error(clp.ch, e))?;
        loci.setEmitUncoveredLoci(false)
            .map_err(|e| locus_error(clp.ch, e))?;
        loci.setMappingQualityScoreCutoff(integer(clp, CLASS, "MINIMUM_MAPPING_QUALITY")?);
        loci.setIncludeNonPfReads(boolean(clp, CLASS, "INCLUDE_NON_PF_READS")?);
        let min = integer(clp, CLASS, "MINIMUM_INSERT_SIZE")?;
        let max = integer(clp, CLASS, "MAXIMUM_INSERT_SIZE")?;
        let mut filters: Vec<Box<dyn SamRecordFilter>> = vec![
            Box::new(SecondaryAlignmentFilter::new()),
            Box::new(DuplicateReadFilter),
        ];
        if min > 0 || max > 0 {
            filters.push(Box::new(
                InsertSizeFilter::new(min, max).map_err(|e| Fault::Internal(e.to_string()))?,
            ));
        }
        loci.setSamFilters(Some(filters));
        let stop = integer(clp, CLASS, "STOP_AFTER")?;
        log(clp.ch, &[Value::str("Starting iteration.")])?;
        let mut sites = 0i32;
        let mut next = 0;
        while let Some(info) = loci.nextLocus().map_err(|e| locus_error(clp.ch, e))? {
            let pos = info.getPosition() as usize;
            let bases = walker
                .get(info.getSequenceIndex())
                .map_err(|e| {
                    exception(clp.ch, e.getClassName(), e.getMessage().map(str::to_owned))
                })?
                .getBases();
            if pos <= size || pos + size > bases.len() {
                continue;
            }
            let base = bases[pos - 1].to_ascii_uppercase();
            if !matches!(base, b'C' | b'G') {
                continue;
            }
            let Some(start) = context_code(&bases[pos - 1 - size..pos + size], base == b'G')
                .and_then(|code| index[code])
            else {
                continue;
            };
            calc.accept(clp.ch, &info, base, start)?;
            sites = sites.wrapping_add(1);
            if sites % 100 == 0 {
                let now = runtime::now(clp.ch)?.0;
                if now > next {
                    log(
                        clp.ch,
                        &[
                            Value::str("Visited "),
                            Value::Int(sites),
                            Value::str(" sites of interest. Last site: "),
                            Value::str(info.getSequenceName().unwrap_or("null")),
                            Value::str(":"),
                            Value::Int(pos as i32),
                        ],
                    )?;
                    next = now.wrapping_add(60000);
                }
            }
            if sites >= stop {
                break;
            }
        }
        drop(loci);
        write_cpcg(clp, &caps, &out, &samples.join(","), calc.rows)?;
        let _ = reader.close();
        Ok(0)
    }
}
