//! Port of `picard/sam/SamErrorMetric/ReadBaseStratification.java` (owner: T31).

use crate::helpers::{hts_dupmisc::record_error, hts_records as hts};
use ruhtsjdk::htsjdk::samtools::util::{AlignmentType, RecordAndOffset, SequenceUtil};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::runtime;

// Parallel to the fixed default ERROR_METRICS list. A combined stratum
// compares its read ordinality first. All keys in one table have the same
// shape. Enum variants below follow their Picard declaration order.
pub(super) const SUFFIXES: [&str; 18] = [
    "all",
    "base_quality",
    "insert_length",
    "gc",
    "read_direction",
    "pair_orientation",
    "homopolymer_and_following_ref_base",
    "binned_length_homopolymer_and_following_ref_base",
    "cycle",
    "read_ordinality",
    "read_ordinality_and_cycle",
    "read_ordinality_and_homopolymer_and_following_ref_base",
    "read_ordinality_and_gc",
    "read_ordinality_and_pre_dinuc",
    "mapping_quality",
    "read_group",
    "mismatches_in_read",
    "one_base_padded_context",
];
pub(super) const OVERLAP: [usize; 7] = [0, 1, 2, 9, 10, 11, 12];

#[derive(Clone, Eq, PartialEq, Ord, PartialOrd)]
pub(super) enum Stratum {
    All,
    Number(i32),
    Gc(i32),
    Direction(bool),
    Orientation(usize),
    Run(i32, char, char),
    Binned(bool, char, char),
    Pre(char, char),
    Context(String),
    Group(String),
    Ordinal,
}

#[derive(Clone, Eq, PartialEq, Ord, PartialOrd)]
pub(super) struct Key(Option<bool>, Stratum);

impl Key {
    pub fn label<T: Transport>(&self, ch: &mut Channel<T>) -> Result<JavaString, Fault> {
        use Stratum::*;
        let first = match self.0 {
            Some(false) => "FIRST",
            Some(true) => "SECOND",
            None => "",
        };
        let name = match &self.1 {
            All => "all".to_owned(),
            Number(n) => runtime::to_string(ch, &Value::Int(*n))?.to_string_lossy(),
            Gc(n) => {
                runtime::to_string(ch, &Value::double(f64::from(*n) / 100.))?.to_string_lossy()
            }
            Direction(false) => "+".into(),
            Direction(true) => "-".into(),
            Orientation(i) => ["F1R2", "F2R1", "F1F2", "R1R2"][*i].to_owned(),
            Run(n, a, b) => format!("{},{a},{b}", runtime::to_string(ch, &Value::Int(*n))?),
            Binned(long, a, b) => format!(
                "{},{a},{b}",
                if *long {
                    "LONG_HOMOPOLYMER"
                } else {
                    "SHORT_HOMOPOLYMER"
                }
            ),
            Pre(a, b) => format!("{a},{b}"),
            Context(text) => text.clone(),
            Group(name) => name.clone(),
            Ordinal => return Ok(JavaString::of(first)),
        };
        Ok(if first.is_empty() {
            JavaString::of(&name)
        } else {
            JavaString::of(&format!("{first},{name}"))
        })
    }
}

pub(super) fn keys<T: Transport>(
    ch: &mut Channel<T>,
    rao: &RecordAndOffset,
    reference: u8,
    quality: i8,
    base: u8,
) -> Result<Vec<(usize, Key)>, Fault> {
    use Stratum::*;
    let r = rao.getRecord();
    let mut out = Vec::with_capacity(18);
    let mut add = |index, ordinal, value| out.push((index, Key(ordinal, value)));
    let neg = r.getReadNegativeStrandFlag();
    let offset = rao.getOffset();
    let bases = r.getReadBases().unwrap_or_default();
    let gc = (100. * SequenceUtil::calculateGc(bases)).round() as i32;
    add(0, None, All);
    add(1, None, Number(quality.into()));
    add(
        2,
        None,
        Number((r.getReadLength() * 10).min(r.getInferredInsertSize().wrapping_abs())),
    );
    add(3, None, Gc(gc));
    add(4, None, Direction(neg));
    let ordinal = if r.getReadPairedFlag() {
        let second = !r.getFirstOfPairFlag().map_err(|e| record_error(ch, &e))?;
        if !r.getReadUnmappedFlag() && !r.getMateUnmappedFlag().map_err(|e| record_error(ch, &e))? {
            let mate = r
                .getMateNegativeStrandFlag()
                .map_err(|e| record_error(ch, &e))?;
            let strands = if second { (mate, neg) } else { (neg, mate) };
            add(
                5,
                None,
                Orientation(match strands {
                    (false, true) => 0,
                    (true, false) => 1,
                    (true, true) => 2,
                    (false, false) => 3,
                }),
            );
        }
        Some(second)
    } else {
        None
    };
    let cycle = if neg {
        r.getReadLength() - offset
    } else {
        offset + 1
    };
    add(8, None, Number(cycle));
    if ordinal.is_some() {
        add(9, ordinal, Ordinal);
        add(10, ordinal, Number(cycle));
        add(12, ordinal, Gc(gc));
    }
    add(14, None, Number(r.getMappingQuality()));
    // Message from the no-rg stock run.
    const MISSING_RG: &str = concat!(
        r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()" "#,
        r#"because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#
    );
    let group = r
        .getReadGroup()
        .map_err(|e| record_error(ch, &e))?
        .ok_or_else(|| {
            hts::exception(
                ch,
                "java.lang.NullPointerException",
                Some(MISSING_RG.into()),
            )
        })?;
    if let Some(id) = group.getReadGroupId() {
        add(15, None, Group(id.to_owned()));
    }
    if let Some(nm) = r
        .getIntegerAttribute("NM")
        .map_err(|e| record_error(ch, &e.into()))?
    {
        add(
            16,
            None,
            Number(nm.wrapping_sub(i32::from(base != reference))),
        );
    }
    let dir = if neg { -1 } else { 1 };
    let normalize =
        |b| SequenceUtil::upperCase(if neg { SequenceUtil::complement(b) } else { b }) as char;
    if let Some(&prev) = bases.get((offset - dir) as usize) {
        let a = normalize(prev);
        let b = normalize(reference);
        if let Some(&next) = bases.get((offset + dir) as usize) {
            let c = normalize(next);
            // A missing middle base is appended as "null" in this stratum.
            // Adjacent-base pairs and homopolymers omit that observation.
            let text = if SequenceUtil::isNoCall(reference) {
                format!("{a}null{c}")
            } else {
                format!("{a}{b}{c}")
            };
            add(17, None, Context(text));
        }
        if SequenceUtil::isNoCall(reference) {
            return Ok(out);
        }
        if offset >= 0 && offset < r.getReadLength() {
            let mut len = 1;
            while bases.get((offset - dir * (len + 1)) as usize) == Some(&prev) {
                len += 1;
            }
            add(6, None, Run(len, a, b));
            add(7, None, Binned(len >= 6, a, b));
            if ordinal.is_some() {
                add(11, ordinal, Run(len, a, b));
            }
        }
        if ordinal.is_some() {
            add(13, ordinal, Pre(a, b));
        }
    }
    Ok(out)
}

pub(super) fn indel_length<T: Transport>(
    ch: &mut Channel<T>,
    rao: &RecordAndOffset,
) -> Result<i64, Fault> {
    let mut pos = 0;
    let offset = rao.getOffset();
    let cigar = rao
        .getRecord()
        .getCigar()
        .map_err(|e| record_error(ch, &e))?;
    for element in cigar.getCigarElements() {
        if pos > offset + 1 {
            break;
        }
        let consumes = element.getOperator().consumesReadBases();
        let hit = match rao.getAlignmentType() {
            AlignmentType::Insertion => consumes && pos == offset,
            AlignmentType::Deletion => pos == offset + 1,
            _ => false,
        };
        if hit {
            return Ok(i64::from(element.getLength()));
        }
        if consumes {
            pos += element.getLength();
        }
    }
    Ok(0)
}
