//! Port of `picard/sam/SamErrorMetric/ReadBaseStratification.java` (owner: T31).

use crate::helpers::{hts_dupmisc::record_error, hts_records as hts};
use ruhtsjdk::htsjdk::samtools::util::{AlignmentType, RecordAndOffset, SequenceUtil};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};

// Compatibility for the unconverted CollectSamErrorMetrics caller.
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
    pub fn label<T: Transport>(&self, _ch: &mut Channel<T>) -> Result<JavaString, Fault> {
        use Stratum::*;
        let first = match self.0 {
            Some(false) => "FIRST",
            Some(true) => "SECOND",
            None => "",
        };
        let name = match &self.1 {
            All => "all".to_owned(),
            Number(n) => n.to_string(),
            Gc(n) => rupicard_jdk::java::lang::double::toString(f64::from(*n) / 100.),
            Direction(false) => "+".into(),
            Direction(true) => "-".into(),
            Orientation(i) => ["F1R2", "F2R1", "F1F2", "R1R2"][*i].to_owned(),
            Run(n, a, b) => format!("{},{a},{b}", n),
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

// Native ReadBaseStratification API.
use ruhtsjdk::htsjdk::samtools::{
    CigarElement, CigarOperator, SAMRecord, reference::SAMLocusAndReference,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::io::Write;

pub struct ReadBaseStratification;

#[allow(non_snake_case)]
impl ReadBaseStratification {
    pub fn stratifyIndelLength(
        at: &RecordAndOffset,
        _locus: &SAMLocusAndReference,
    ) -> JResult<Option<i32>> {
        let expected = match at.getAlignmentType() {
            AlignmentType::Insertion => CigarOperator::I,
            AlignmentType::Deletion => CigarOperator::D,
            AlignmentType::Match => return Ok(Some(0)),
        };
        let Some(element) = Self::getIndelElement(at)? else {
            return Ok(None);
        };
        if element.getOperator() != expected {
            return Err(JavaException {
                class: "java.lang.IllegalStateException",
                message: Some("Wrong CIGAR operator for the given position.".into()),
            });
        }
        Ok(Some(element.getLength()))
    }

    pub fn getIndelElement(at: &RecordAndOffset) -> JResult<Option<CigarElement>> {
        Self::get_indel_element_for(Some(at.getRecord()), at.getOffset(), at.getAlignmentType())
    }

    /// Java also permits constructing a RecordAndOffset with a null record.
    /// The native RecordAndOffset always owns a non-null shared reference.
    pub fn get_indel_element_for(
        record: Option<&SAMRecord>,
        offset: i32,
        kind: AlignmentType,
    ) -> JResult<Option<CigarElement>> {
        if kind == AlignmentType::Match {
            let _ = writeln!(
                std::io::stderr(),
                "WARNING\tCollectSamErrorMetrics\tThis method is not supported for matching bases."
            );
            return Ok(None);
        }
        let invalid = |message: &str| JavaException {
            class: "java.lang.IllegalArgumentException",
            message: Some(message.into()),
        };
        let record = record.ok_or_else(|| invalid("record must not be null."))?;
        if kind == AlignmentType::Insertion && offset < 0 {
            return Err(invalid("offset must greater than zero for an insertion."));
        }
        if kind == AlignmentType::Deletion && offset < -1 {
            return Err(invalid("offset must greater than -1 for a deletion."));
        }
        let cigar = record
            .getCigarOrNull()
            .map_err(|err| JavaException {
                class: err.className(),
                message: err.getMessageOrNull().map(Into::into),
            })?
            .ok_or_else(|| JavaException {
                class: "java.lang.NullPointerException",
                message: Some(
                    r#"Cannot invoke "htsjdk.samtools.Cigar.isEmpty()" because "cigar" is null"#
                        .into(),
                ),
            })?;
        if cigar.isEmpty() {
            return Ok(None);
        }
        if offset == -1 {
            return Ok(cigar.getCigarElements().first().copied());
        }

        // The public lookup returns the element at the offset, even with an
        // unexpected operator. Only stratifyIndelLength checks the operator.
        let after = offset.wrapping_add(1);
        let mut position = 0_i32;
        for &element in cigar.getCigarElements() {
            if position > after {
                return Ok(None);
            }
            let consumes = element.getOperator().consumesReadBases();
            if (kind == AlignmentType::Insertion && consumes && position == offset)
                || (kind == AlignmentType::Deletion && position == after)
            {
                return Ok(Some(element));
            }
            if consumes {
                position = position.wrapping_add(element.getLength());
            }
        }
        Ok(None)
    }
}

/// The key represents Java's Comparable result. Its Ord and Display must
/// implement compareTo and toString. Use JStr for UTF-16 string ordering.
#[allow(non_snake_case)]
pub trait RecordAndOffsetStratifier {
    type Stratum: Eq + std::hash::Hash + Ord + std::fmt::Display;

    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>>;

    fn getSuffix(&self) -> JResult<String>;
}

use crate::picard::sam::util::pair::Pair;
use rupicard_jdk::java::lang::j_str::JStr;
use std::sync::{
    LazyLock, Mutex, OnceLock,
    atomic::{AtomicI32, Ordering},
};

static LONG_HOMOPOLYMER: AtomicI32 = AtomicI32::new(6);
static GC_CACHE_SIZE: AtomicI32 = AtomicI32::new(1000);
static LOCATION_BIN_SIZE: AtomicI32 = AtomicI32::new(2500);
static BINNED_LIMIT: OnceLock<i32> = OnceLock::new();
// The Java static GC cache is created on class initialization. The setter
// affects only subsequently constructed instances.
static GC_STRATIFIER: LazyLock<Mutex<GCContentStratifier>> = LazyLock::new(|| {
    Mutex::new(GCContentStratifier::new().expect("the default GC cache size is positive"))
});
fn gc_cache_size() -> i32 {
    GC_CACHE_SIZE.load(Ordering::Relaxed)
}
fn location_bin_size() -> i32 {
    LOCATION_BIN_SIZE.load(Ordering::Relaxed)
}

#[allow(non_snake_case)]
pub trait RecordStratifier: RecordAndOffsetStratifier {
    fn stratify_at(
        &mut self,
        at: &RecordAndOffset,
        _: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        self.stratify_record(at.getRecord())
    }
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<Self::Stratum>>;
}

pub trait PositionBasedStratifier: RecordAndOffsetStratifier<Stratum = i32> {
    fn stratify_at(
        &mut self,
        at: &RecordAndOffset,
        _: &SAMLocusAndReference,
    ) -> JResult<Option<i32>> {
        self.stratify_record(at.getRecord())
    }
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<i32>>;
}

/// Every key in a stratum table has the same runtime shape. Java orders
/// values by their original type, before converting them to text.
#[derive(Debug, Clone, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum StratumValue {
    Integer(i32),
    Base(char),
    Quality(i8),
    Text(JStr),
    Gc(GcContent),
    Cycle(CycleBin),
    Direction(ReadDirection),
    Orientation(PairOrientation),
    Ordinal(ReadOrdinality),
    Proper(ProperPaired),
    Consensus(Consensus),
    Length(LongShortHomopolymer),
    Pair(Box<Pair<Self, Self>>),
}

impl std::fmt::Display for StratumValue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Integer(n) => n.fmt(f),
            Self::Base(n) => n.fmt(f),
            Self::Quality(n) => n.fmt(f),
            Self::Text(n) => n.fmt(f),
            Self::Gc(n) => n.fmt(f),
            Self::Cycle(n) => n.fmt(f),
            Self::Direction(n) => n.fmt(f),
            Self::Orientation(n) => n.fmt(f),
            Self::Ordinal(n) => n.fmt(f),
            Self::Proper(n) => n.fmt(f),
            Self::Consensus(n) => n.fmt(f),
            Self::Length(n) => n.fmt(f),
            Self::Pair(n) => n.fmt(f),
        }
    }
}

type StratumResult = JResult<Option<StratumValue>>;
pub struct BoxedStratifier(Box<dyn RecordAndOffsetStratifier<Stratum = StratumValue>>);
#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for BoxedStratifier {
    type Stratum = StratumValue;
    fn stratify(&mut self, a: &RecordAndOffset, l: &SAMLocusAndReference) -> StratumResult {
        self.0.stratify(a, l)
    }
    fn getSuffix(&self) -> JResult<String> {
        self.0.getSuffix()
    }
}
impl BoxedStratifier {
    pub fn new(s: impl RecordAndOffsetStratifier<Stratum = StratumValue> + 'static) -> Self {
        Self(Box::new(s))
    }
}
struct TypedStratifier<S: RecordAndOffsetStratifier> {
    inner: S,
    convert: fn(S::Stratum) -> StratumValue,
}
#[allow(non_snake_case)]
impl<S: RecordAndOffsetStratifier> RecordAndOffsetStratifier for TypedStratifier<S> {
    type Stratum = StratumValue;
    fn stratify(&mut self, a: &RecordAndOffset, l: &SAMLocusAndReference) -> StratumResult {
        Ok(self.inner.stratify(a, l)?.map(self.convert))
    }
    fn getSuffix(&self) -> JResult<String> {
        self.inner.getSuffix()
    }
}
fn boxed_value<S: RecordAndOffsetStratifier + 'static>(
    inner: S,
    convert: fn(S::Stratum) -> StratumValue,
) -> BoxedStratifier {
    BoxedStratifier::new(TypedStratifier { inner, convert })
}

struct StaticFunction<F> {
    apply: F,
    suffix: String,
}
#[allow(non_snake_case)]
impl<F> RecordAndOffsetStratifier for StaticFunction<F>
where
    F: FnMut(&RecordAndOffset, &SAMLocusAndReference) -> StratumResult,
{
    type Stratum = StratumValue;
    fn stratify(&mut self, a: &RecordAndOffset, l: &SAMLocusAndReference) -> StratumResult {
        (self.apply)(a, l)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok(self.suffix.clone())
    }
}

struct StaticReadFunction<F> {
    apply: F,
    suffix: String,
}
impl<F> RecordStratifier for StaticReadFunction<F>
where
    F: FnMut(&SAMRecord) -> StratumResult,
{
    fn stratify_record(&mut self, sam: &SAMRecord) -> StratumResult {
        (self.apply)(sam)
    }
}
#[allow(non_snake_case)]
impl<F> RecordAndOffsetStratifier for StaticReadFunction<F>
where
    F: FnMut(&SAMRecord) -> StratumResult,
{
    type Stratum = StratumValue;
    fn stratify(&mut self, a: &RecordAndOffset, l: &SAMLocusAndReference) -> StratumResult {
        self.stratify_at(a, l)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok(self.suffix.clone())
    }
}

struct FixedSuffix(String);
#[allow(non_snake_case)]
impl FixedSuffix {
    fn getSuffix(&self) -> String {
        self.0.clone()
    }
}
pub struct PairStratifier {
    a: BoxedStratifier,
    b: BoxedStratifier,
    suffix: Option<FixedSuffix>,
}
impl PairStratifier {
    pub fn new(a: BoxedStratifier, b: BoxedStratifier) -> Self {
        Self { a, b, suffix: None }
    }
    pub fn boxed(self) -> BoxedStratifier {
        BoxedStratifier::new(self)
    }
}
#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for PairStratifier {
    type Stratum = StratumValue;
    fn stratify(&mut self, at: &RecordAndOffset, l: &SAMLocusAndReference) -> StratumResult {
        let a = self.a.stratify(at, l)?;
        // A null left value must not hide an exception from the right side.
        let b = self.b.stratify(at, l)?;
        Ok(a.zip(b)
            .map(|(x, y)| StratumValue::Pair(Box::new(Pair::new(Some(x), Some(y))))))
    }
    fn getSuffix(&self) -> JResult<String> {
        if let Some(s) = &self.suffix {
            return Ok(s.getSuffix());
        }
        Ok(format!(
            "{}_and_{}",
            self.a.getSuffix()?,
            self.b.getSuffix()?
        ))
    }
}
pub struct CollectionStratifier {
    stratifier: BoxedStratifier,
}
impl CollectionStratifier {
    pub fn new(stratifiers: Vec<BoxedStratifier>) -> JResult<Self> {
        let stratifier = stratifiers
            .into_iter()
            .reduce(|a, b| PairStratifier::new(a, b).boxed())
            .ok_or_else(|| JavaException {
                class: "java.lang.IllegalArgumentException",
                message: Some("Must construct with a non-empty collection of stratifiers.".into()),
            })?;
        Ok(Self { stratifier })
    }
}
#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for CollectionStratifier {
    type Stratum = StratumValue;
    fn stratify(&mut self, at: &RecordAndOffset, l: &SAMLocusAndReference) -> StratumResult {
        self.stratifier.stratify(at, l)
    }
    fn getSuffix(&self) -> JResult<String> {
        self.stratifier.getSuffix()
    }
}

#[allow(non_snake_case)]
impl ReadBaseStratification {
    pub fn setGcCacheSize(n: i32) {
        LazyLock::force(&GC_STRATIFIER);
        GC_CACHE_SIZE.store(n, Ordering::Relaxed);
    }
    pub fn setLongHomopolymer(n: i32) {
        LONG_HOMOPOLYMER.store(n, Ordering::Relaxed)
    }
    pub fn setLocationBinSize(n: i32) {
        LOCATION_BIN_SIZE.store(n, Ordering::Relaxed)
    }
    pub fn wrapStaticFunction(
        f: impl FnMut(&RecordAndOffset, &SAMLocusAndReference) -> StratumResult + 'static,
        suffix: &str,
    ) -> BoxedStratifier {
        BoxedStratifier::new(StaticFunction {
            apply: f,
            suffix: suffix.to_owned(),
        })
    }
    pub fn wrapStaticFunctionAt(
        mut f: impl FnMut(&RecordAndOffset) -> StratumResult + 'static,
        suffix: &str,
    ) -> BoxedStratifier {
        Self::wrapStaticFunction(move |a, _| f(a), suffix)
    }
    pub fn wrapStaticReadFunction(
        f: impl FnMut(&SAMRecord) -> StratumResult + 'static,
        suffix: &str,
    ) -> BoxedStratifier {
        BoxedStratifier::new(StaticReadFunction {
            apply: f,
            suffix: suffix.to_owned(),
        })
    }
    pub fn PairStratifierFactory(
        a: BoxedStratifier,
        b: BoxedStratifier,
        suffix: String,
    ) -> PairStratifier {
        PairStratifier {
            a,
            b,
            suffix: Some(FixedSuffix(suffix)),
        }
    }
}

fn read_base_stratifier(offset: i32, suffix: &str) -> BoxedStratifier {
    ReadBaseStratification::wrapStaticFunctionAt(
        move |a| Ok(ReadBaseStratification::stratifyReadBase(a, offset)?.map(StratumValue::Base)),
        suffix,
    )
}
fn pair_with_suffix(a: BoxedStratifier, b: BoxedStratifier, suffix: &str) -> BoxedStratifier {
    ReadBaseStratification::PairStratifierFactory(a, b, suffix.to_owned()).boxed()
}

fn leaf_record_error(err: ruhtsjdk::htsjdk::samtools::SAMRecordError) -> JavaException {
    JavaException {
        class: err.className(),
        message: err.getMessageOrNull().map(Into::into),
    }
}

fn leaf_null(message: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(message.into()),
    }
}

#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum ReadOrdinality {
    FIRST,
    SECOND,
}

impl ReadOrdinality {
    pub fn of(sam: &SAMRecord) -> JResult<Option<Self>> {
        if !sam.getReadPairedFlag() {
            return Ok(None);
        }
        Ok(Some(
            if sam.getFirstOfPairFlag().map_err(leaf_record_error)? {
                Self::FIRST
            } else {
                Self::SECOND
            },
        ))
    }
}

#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum ProperPaired {
    PROPER,
    IMPROPER,
    CHIMERIC,
    DISCORDANT,
    UNKNOWN,
}

impl ProperPaired {
    pub fn of(sam: &SAMRecord) -> JResult<Self> {
        if sam.getReadPairedFlag()
            && !sam.getMateUnmappedFlag().map_err(leaf_record_error)?
            && !sam.getReadUnmappedFlag()
            && sam.getMateReferenceIndex().map_err(leaf_record_error)?
                != sam.getReferenceIndex().map_err(leaf_record_error)?
        {
            return Ok(Self::DISCORDANT);
        }
        if !sam.getReadUnmappedFlag()
            && sam.getCigarOrNull().map_err(leaf_record_error)?
                .ok_or_else(|| leaf_null(r#"Cannot invoke "htsjdk.samtools.Cigar.isClipped()" because the return value of "htsjdk.samtools.SAMRecord.getCigar()" is null"#))?
                .isClipped()
            && sam.hasAttribute("SA").map_err(|err| JavaException {
                class: err.className(),
                message: err.getMessageOrNull().map(Into::into),
            })?
        {
            return Ok(Self::CHIMERIC);
        }
        if sam.getReadUnmappedFlag()
            || sam.getReadPairedFlag() && sam.getMateUnmappedFlag().map_err(leaf_record_error)?
        {
            return Ok(Self::UNKNOWN);
        }
        // A mapped unpaired record can still reach HTSJDK's checked getter.
        if !sam.getProperPairFlag().map_err(leaf_record_error)? {
            return Ok(Self::IMPROPER);
        }
        Ok(Self::PROPER)
    }
}

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum CycleBin {
    QUINTILE_1,
    QUINTILE_2,
    QUINTILE_3,
    QUINTILE_4,
    QUINTILE_5,
}

#[derive(Clone, Copy, Debug)]
pub struct CycleBounds {
    pub lower: f64,
    pub upper: f64,
}

#[allow(non_snake_case)]
impl CycleBin {
    // Rust variants supply Java's enum identities. The source constructor
    // initializes the per-constant fields stored separately here.
    #[allow(clippy::new_ret_no_self)]
    pub const fn new(lower: f64, upper: f64) -> CycleBounds {
        CycleBounds { lower, upper }
    }

    const BOUNDS: [CycleBounds; 5] = [
        Self::new(0.0, 0.2),
        Self::new(0.2, 0.4),
        Self::new(0.4, 0.6),
        Self::new(0.6, 0.8),
        Self::new(0.8, 1.0),
    ];

    pub fn valueOf(value: f64) -> JResult<Self> {
        for bin in [
            Self::QUINTILE_1,
            Self::QUINTILE_2,
            Self::QUINTILE_3,
            Self::QUINTILE_4,
            Self::QUINTILE_5,
        ] {
            // Both ends are inclusive. A boundary belongs to the first match.
            if value >= bin.lower && value <= bin.upper {
                return Ok(bin);
            }
        }
        Err(JavaException {
            class: "java.lang.IllegalArgumentException",
            message: Some(
                format!(
                    "Value for CycleBin must be between 0 and 1 (inclusive), found: {}",
                    cycle_error_value(value)
                )
                .into(),
            ),
        })
    }
}

impl std::ops::Deref for CycleBin {
    type Target = CycleBounds;

    fn deref(&self) -> &CycleBounds {
        &Self::BOUNDS[*self as usize]
    }
}

// Java Formatter's default %g uses six significant digits, rounding the
// decimal digits half up before deciding whether to use exponential notation.
fn cycle_error_value(value: f64) -> String {
    use rupicard_jdk::java::lang::double;
    if !value.is_finite() {
        return double::toString(value);
    }
    let sign = if value.is_sign_negative() { "-" } else { "" };
    let text = double::toString(value.abs());
    let (mantissa, power) = text.split_once('E').map_or((text.as_str(), 0), |(m, e)| {
        (m, e.parse::<i32>().expect("decimal exponent"))
    });
    let digits = mantissa.replace('.', "");
    let significant = digits.trim_start_matches('0');
    let point = mantissa.find('.').unwrap_or(mantissa.len());
    let mut exponent = power + point as i32 - (digits.len() - significant.len()) as i32 - 1;
    let mut n = significant
        .bytes()
        .chain(std::iter::repeat(b'0'))
        .take(7)
        .fold(0_u32, |v, b| 10 * v + u32::from(b - b'0'));
    n = (n + 5) / 10;
    if n == 1_000_000 {
        n /= 10;
        exponent += 1;
    }
    let s = format!("{n:06}");
    if !(-4..6).contains(&exponent) {
        format!("{sign}{}.{}e{exponent:+03}", &s[..1], &s[1..])
    } else if exponent < 0 {
        format!("{sign}0.{}{s}", "0".repeat((-exponent - 1) as usize))
    } else if exponent == 5 {
        format!("{sign}{s}")
    } else {
        let point = exponent as usize + 1;
        format!("{sign}{}.{}", &s[..point], &s[point..])
    }
}

#[allow(clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum ReadDirection {
    POSITIVE,
    NEGATIVE,
}

#[derive(Clone, Copy, Debug)]
pub struct ReadDirectionFields {
    output_string: &'static str,
}

#[allow(non_snake_case)]
impl ReadDirection {
    // As for CycleBin, each variant has a fixed set of Java instance fields.
    #[allow(clippy::new_ret_no_self)]
    pub const fn new(output: &'static str) -> ReadDirectionFields {
        ReadDirectionFields {
            output_string: output,
        }
    }

    const FIELDS: [ReadDirectionFields; 2] = [Self::new("+"), Self::new("-")];

    pub fn toString(&self) -> String {
        Self::FIELDS[*self as usize].output_string.to_owned()
    }

    pub fn of(sam: &SAMRecord) -> JResult<Self> {
        Ok(if sam.getReadNegativeStrandFlag() {
            Self::NEGATIVE
        } else {
            Self::POSITIVE
        })
    }
}

impl std::fmt::Display for ReadDirection {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(Self::FIELDS[*self as usize].output_string)
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum PairOrientation {
    F1R2,
    F2R1,
    F1F2,
    R1R2,
}

#[allow(non_snake_case)]
impl PairOrientation {
    pub fn ofExplicit(first_positive: bool, second_positive: bool) -> JResult<Self> {
        // Keep the upstream labels for the two same-strand cases.
        Ok(match (first_positive, second_positive) {
            (true, true) => Self::R1R2,
            (false, false) => Self::F1F2,
            (true, false) => Self::F1R2,
            (false, true) => Self::F2R1,
        })
    }

    pub fn of(sam: &SAMRecord) -> JResult<Option<Self>> {
        let ordinality = ReadOrdinality::of(sam)?;
        let direction = ReadDirection::of(sam)?;
        if !sam.getReadPairedFlag() {
            return Ok(None);
        }
        if sam.getReadUnmappedFlag() || sam.getMateUnmappedFlag().map_err(leaf_record_error)? {
            return Ok(None);
        }
        let mate_positive = !sam.getMateNegativeStrandFlag().map_err(leaf_record_error)?;
        let positive = direction == ReadDirection::POSITIVE;
        if ordinality == Some(ReadOrdinality::FIRST) {
            Self::ofExplicit(positive, mate_positive).map(Some)
        } else {
            Self::ofExplicit(mate_positive, positive).map(Some)
        }
    }
}

#[allow(non_camel_case_types)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum LongShortHomopolymer {
    SHORT_HOMOPOLYMER,
    LONG_HOMOPOLYMER,
}

#[allow(non_camel_case_types, clippy::upper_case_acronyms)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub enum Consensus {
    SIMPLEX_SINGLETON,
    SIMPLEX_CONSENSUS,
    DUPLEX_SINGLETON,
    DUPLEX_CONSENSUS,
    UNKNOWN,
}

impl std::fmt::Display for ReadOrdinality {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::fmt::Display for ProperPaired {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::fmt::Display for CycleBin {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::fmt::Display for PairOrientation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::fmt::Display for LongShortHomopolymer {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

impl std::fmt::Display for Consensus {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{self:?}")
    }
}

fn leaf_base(bases: Option<&[u8]>, index: i32, variable: &str) -> JResult<u8> {
    let bases = bases.ok_or_else(|| {
        leaf_null(&format!(
            "Cannot load from byte/boolean array because {variable} is null"
        ))
    })?;
    bases
        .get(index as usize)
        .copied()
        .ok_or_else(|| JavaException {
            class: "java.lang.ArrayIndexOutOfBoundsException",
            message: Some(format!("Index {index} out of bounds for length {}", bases.len()).into()),
        })
}

#[allow(non_snake_case)]
impl ReadBaseStratification {
    pub fn stratifyCigarOperatorsInRead(
        sam: &SAMRecord,
        operator: impl Into<Option<CigarOperator>>,
    ) -> JResult<Option<i32>> {
        // This method alone catches Exception and returns null, including
        // when HTSJDK fails to decode the CIGAR.
        let Ok(cigar) = sam.getCigar() else {
            return Ok(None);
        };
        let operator = operator.into();
        Ok(Some(
            cigar
                .getCigarElements()
                .iter()
                .filter(|e| Some(e.getOperator()) == operator)
                .fold(0_i32, |sum, e| sum.wrapping_add(e.getLength())),
        ))
    }

    pub fn stratifySurroundingContext(
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
        before: i32,
        after: i32,
    ) -> JResult<Option<String>> {
        let capacity = after.wrapping_add(before).wrapping_add(1);
        if capacity < 0 {
            return Err(JavaException {
                class: "java.lang.NegativeArraySizeException",
                message: Some(capacity.to_string().into()),
            });
        }
        let mut text = String::with_capacity(capacity.min(1024) as usize);
        let mut offset = before.wrapping_neg();
        while offset <= after {
            if offset == 0 {
                // StringBuilder.append(Object) writes the literal "null" for
                // a missing reference base. Only a missing flank drops the key.
                match Self::stratifyReferenceBase(at, locus)? {
                    Some(base) => text.push(base),
                    None => text.push_str("null"),
                }
            } else {
                let Some(base) = Self::stratifyReadBase(at, offset)? else {
                    return Ok(None);
                };
                text.push(base);
            }
            offset = offset.wrapping_add(1);
        }
        Ok(Some(text))
    }

    pub fn stratifyCycle(at: &RecordAndOffset) -> JResult<i32> {
        let rec = at.getRecord();
        let offset = at.getOffset();
        let zero_based = if rec.getReadNegativeStrandFlag() {
            rec.getReadLength().wrapping_sub(offset).wrapping_sub(1)
        } else {
            offset
        };
        Ok(zero_based.wrapping_add(1))
    }

    pub fn stratifyHomopolymerLength(
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<i32>> {
        let record = at.getRecord();
        let direction = ReadDirection::of(record)?;
        let bases = record.getReadBases();
        if SequenceUtil::isNoCall(locus.getReferenceBase()) {
            return Ok(None);
        }
        let offset = at.getOffset();
        let length = record.getReadLength();
        if offset < 0 || offset >= length {
            return Ok(None);
        }
        // Compare the raw bytes preceding the current cycle. The base at
        // the current offset does not participate, even if it matches.
        let step = if direction == ReadDirection::POSITIVE {
            -1
        } else {
            1
        };
        let first = offset + step;
        let mut index = first;
        let mut count = 0;
        while index >= 0 && index < length {
            if leaf_base(bases, index, r#""readBases""#)?
                != leaf_base(bases, first, r#""readBases""#)?
            {
                break;
            }
            count += 1;
            index += step;
        }
        Ok(Some(count))
    }

    pub fn stratifyReadBase(at: &RecordAndOffset, offset: i32) -> JResult<Option<char>> {
        let record = at.getRecord();
        let direction = ReadDirection::of(record)?;
        let step = if direction == ReadDirection::POSITIVE {
            1
        } else {
            -1
        };
        let requested = at.getOffset().wrapping_add(offset.wrapping_mul(step));
        if requested < 0 || requested >= record.getReadLength() {
            return Ok(None);
        }
        let base = leaf_base(
            record.getReadBases(),
            requested,
            r#"the return value of "htsjdk.samtools.SAMRecord.getReadBases()""#,
        )?;
        Self::stratifySequenceBase(base as i8, direction == ReadDirection::NEGATIVE).map(Some)
    }

    pub fn stratifyReferenceBase(
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<char>> {
        let direction = ReadDirection::of(at.getRecord())?;
        if SequenceUtil::isNoCall(locus.getReferenceBase()) {
            return Ok(None);
        }
        Self::stratifySequenceBase(
            locus.getReferenceBase() as i8,
            direction == ReadDirection::NEGATIVE,
        )
        .map(Some)
    }

    pub fn stratifySequenceBase(
        input: i8,
        get_complement: impl Into<Option<bool>>,
    ) -> JResult<char> {
        let complement = get_complement.into().ok_or_else(|| leaf_null(
            r#"Cannot invoke "java.lang.Boolean.booleanValue()" because "getComplement" is null"#
        ))?;
        let byte = if complement {
            SequenceUtil::complement(input as u8)
        } else {
            input as u8
        };
        // Casting a signed byte to char in Java sign-extends it to 16 bits.
        let code = SequenceUtil::upperCase(byte) as i8 as u16;
        Ok(char::from_u32(u32::from(code)).expect("a sign-extended byte cannot be a surrogate"))
    }

    pub fn stratifyInsertLength(sam: &SAMRecord) -> JResult<i32> {
        Ok(sam
            .getReadLength()
            .wrapping_mul(10)
            .min(sam.getInferredInsertSize().wrapping_abs()))
    }

    pub const NOT_ALIGNED_ERROR: i32 = -1;

    pub fn stratifySoftClippedBases(sam: &SAMRecord) -> JResult<i32> {
        let Some(cigar) = sam.getCigarOrNull().map_err(leaf_record_error)? else {
            return Ok(Self::NOT_ALIGNED_ERROR);
        };
        Ok(cigar
            .getCigarElements()
            .iter()
            .filter(|e| e.getOperator() == CigarOperator::S)
            .fold(0_i32, |sum, e| sum.wrapping_add(e.getLength())))
    }

    pub fn stratifyBaseQuality(at: &RecordAndOffset) -> JResult<i8> {
        at.getBaseQuality().map_err(|message| JavaException {
            class: if at.getBaseQualities().is_none() {
                "java.lang.NullPointerException"
            } else {
                "java.lang.ArrayIndexOutOfBoundsException"
            },
            message: Some(message.into()),
        })
    }

    pub fn stratifyMappingQuality(sam: &SAMRecord) -> JResult<i32> {
        Ok(sam.getMappingQuality())
    }

    pub fn stratifyReadGroup(sam: &SAMRecord) -> JResult<Option<String>> {
        let group = sam.getReadGroup().map_err(leaf_record_error)?
            .ok_or_else(|| leaf_null(
                r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getReadGroupId()" because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#
            ))?;
        Ok(group.getReadGroupId().map(str::to_owned))
    }
}

/// GC rounded to a whole percent. The Java value is that integer divided by 100D.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct GcContent(i32);

impl GcContent {
    pub fn percent(self) -> i32 {
        self.0
    }
    pub fn as_double(self) -> f64 {
        f64::from(self.0) / 100.0
    }
}

impl std::fmt::Display for GcContent {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&rupicard_jdk::java::lang::double::toString(
            self.as_double(),
        ))
    }
}

struct CachedGc {
    read: SAMRecord,
    value: GcContent,
    access: u64,
}

/// A bounded, per-stratifier cache. HTSJDK hashCode eagerly decodes the
/// record, so even a zero-sized cache must ask for the hash before loading.
pub struct GCContentStratifier {
    limit: usize,
    cache: std::collections::HashMap<i32, Vec<CachedGc>>,
    recency: std::collections::BTreeMap<u64, i32>,
    clock: u64,
}

impl GCContentStratifier {
    pub fn new() -> JResult<Self> {
        let limit = usize::try_from(gc_cache_size()).map_err(|_| JavaException {
            class: "java.lang.IllegalArgumentException",
            message: Some("maximum size must not be negative".into()),
        })?;
        Ok(Self {
            limit,
            cache: std::collections::HashMap::new(),
            recency: std::collections::BTreeMap::new(),
            clock: 0,
        })
    }

    fn remember(&mut self, hash: i32, read: &SAMRecord, value: GcContent) {
        if self.limit == 0 {
            return;
        }
        if self.recency.len() == self.limit
            && let Some((oldest, old_hash)) = self.recency.pop_first()
        {
            let bucket = self.cache.get_mut(&old_hash).unwrap();
            bucket.retain(|entry| entry.access != oldest);
            if bucket.is_empty() {
                self.cache.remove(&old_hash);
            }
        }
        self.cache.entry(hash).or_default().push(CachedGc {
            read: read.clone(),
            value,
            access: self.clock,
        });
        self.recency.insert(self.clock, hash);
    }
}

fn mid_attribute_error(e: ruhtsjdk::htsjdk::samtools::SAMAttributeError) -> JavaException {
    JavaException {
        class: e.className(),
        message: e.getMessageOrNull().map(Into::into),
    }
}

impl RecordStratifier for GCContentStratifier {
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<Self::Stratum>> {
        let hash = sam.hashCode().map_err(leaf_record_error)?;
        self.clock = self.clock.wrapping_add(1);
        if let Some(bucket) = self.cache.get_mut(&hash) {
            for entry in bucket {
                if sam.equals(&entry.read).map_err(leaf_record_error)? {
                    self.recency.remove(&entry.access);
                    entry.access = self.clock;
                    self.recency.insert(entry.access, hash);
                    return Ok(Some(entry.value));
                }
            }
        }
        // Java wraps exceptions thrown by the loader, but not by key hashing.
        let bases=sam.getReadBases().ok_or_else(||JavaException{
    class:"com.google.common.util.concurrent.UncheckedExecutionException",
    message:Some(r#"java.lang.NullPointerException: Cannot read the array length because "<local2>" is null"#.into()),
})?;
        let value = GcContent((100.0 * SequenceUtil::calculateGc(bases)).round() as i32);
        self.remember(hash, sam, value);
        Ok(Some(value))
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for GCContentStratifier {
    type Stratum = GcContent;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        RecordStratifier::stratify_at(self, at, locus)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("gc".into())
    }
}

#[derive(Clone, Copy, Debug)]
pub struct LongShortHomopolymerStratifier {
    long_homopolymer: i32,
}
impl LongShortHomopolymerStratifier {
    pub fn new(long_homopolymer: i32) -> Self {
        Self { long_homopolymer }
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for LongShortHomopolymerStratifier {
    type Stratum = LongShortHomopolymer;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        let length = ReadBaseStratification::stratifyHomopolymerLength(at, locus)?;
        Ok(length.map(|n| {
            if n < self.long_homopolymer {
                LongShortHomopolymer::SHORT_HOMOPOLYMER
            } else {
                LongShortHomopolymer::LONG_HOMOPOLYMER
            }
        }))
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("long_short_homopolymer".into())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct ConsensusStratifier;
impl ConsensusStratifier {
    pub fn new() -> Self {
        Self
    }
}

impl RecordStratifier for ConsensusStratifier {
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<Self::Stratum>> {
        let present = |tag: &str| sam.hasAttribute(tag).map_err(mid_attribute_error);
        let copies = |tag: &str| {
            sam.getIntegerAttribute(tag)
                .map_err(mid_attribute_error)
                .map(|n| n.unwrap_or(0))
        };
        // A lone aD or bD is never converted, even if it has a malformed type.
        let (first, second) = if present("aD")? && present("bD")? {
            (copies("aD")?, copies("bD")?)
        } else {
            (0, 0)
        };
        let both = if present("cD")? { copies("cD")? } else { 0 };
        Ok(Some(if both == 1 {
            Consensus::SIMPLEX_SINGLETON
        } else if second == 0 && both > 1 {
            Consensus::SIMPLEX_CONSENSUS
        } else if first > 0 && second > 0 && (first == 1 || second == 1) {
            Consensus::DUPLEX_SINGLETON
        } else if first > 1 && second > 1 {
            Consensus::DUPLEX_CONSENSUS
        } else {
            Consensus::UNKNOWN
        }))
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for ConsensusStratifier {
    type Stratum = Consensus;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        RecordStratifier::stratify_at(self, at, locus)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("consensus".into())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct NsInReadStratifier;
impl NsInReadStratifier {
    pub fn new() -> Self {
        Self
    }
}

impl RecordStratifier for NsInReadStratifier {
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<Self::Stratum>> {
        const KEY: &str = "numberOfNs";
        if let Some(value) = sam.getTransientAttribute(KEY) {
            if let Some(n) = value.downcast_ref::<i32>() {
                return Ok(Some(*n));
            }
            let kind = if value.is::<String>()
                || value.is::<&str>()
                || value.is::<rupicard_jdk::java::lang::j_str::JStr>()
            {
                "String"
            } else if value.is::<i64>() {
                "Long"
            } else if value.is::<i16>() {
                "Short"
            } else if value.is::<i8>() {
                "Byte"
            } else if value.is::<f64>() {
                "Double"
            } else if value.is::<f32>() {
                "Float"
            } else if value.is::<bool>() {
                "Boolean"
            } else if value.is::<u16>() || value.is::<char>() {
                "Character"
            } else {
                "Object"
            };
            return Err(JavaException{
        class:"java.lang.ClassCastException",
        message:Some(format!("class java.lang.{kind} cannot be cast to class java.lang.Integer (java.lang.{kind} and java.lang.Integer are in module java.base of loader 'bootstrap')").into()),
    });
        }
        let bases = sam.getReadBases().ok_or_else(|| {
            leaf_null(r#"Cannot read the array length because "<local4>" is null"#)
        })?;
        let count = bases.iter().filter(|&&b| SequenceUtil::isNoCall(b)).count() as i32;
        sam.setTransientAttribute(KEY, Some(std::sync::Arc::new(count)));
        Ok(Some(count))
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for NsInReadStratifier {
    type Stratum = i32;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        RecordStratifier::stratify_at(self, at, locus)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("ns_in_read".into())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct BinnedReadCycleStratifier;
impl BinnedReadCycleStratifier {
    pub fn new() -> Self {
        Self
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for BinnedReadCycleStratifier {
    type Stratum = CycleBin;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        _locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        let cycle = ReadBaseStratification::stratifyCycle(at)?;
        let fraction = f64::from(cycle) / f64::from(at.getRecord().getReadLength());
        CycleBin::valueOf(fraction).map(Some)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("binned_cycle".into())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct MismatchesInReadStratifier;
impl MismatchesInReadStratifier {
    pub fn new() -> Self {
        Self
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for MismatchesInReadStratifier {
    type Stratum = i32;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        let count = at
            .getRecord()
            .getIntegerAttribute("NM")
            .map_err(mid_attribute_error)?;
        let Some(count) = count else {
            return Ok(None);
        };
        // Compare the literal bytes. SequenceUtil.basesEqual would fold case.
        let mismatch = super::base_error_calculator::read_base(at)? != locus.getReferenceBase();
        Ok(Some(count.wrapping_sub(i32::from(mismatch))))
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("mismatches_in_read".into())
    }
}

fn flow_location(
    sam: &SAMRecord,
) -> JResult<Option<crate::picard::sam::util::physical_location_int::PhysicalLocationInt>> {
    use crate::picard::sam::util::{
        physical_location_int::PhysicalLocationInt, read_name_parser::ReadNameParser,
    };
    static PARSER: std::sync::LazyLock<std::sync::Mutex<ReadNameParser>> =
        std::sync::LazyLock::new(|| std::sync::Mutex::new(ReadNameParser::new()));
    let name = sam.getReadName().ok_or_else(|| {
        leaf_null(r#"Cannot invoke "String.equals(Object)" because "readName" is null"#)
    })?;
    let mut location = PhysicalLocationInt::default();
    let mut parser = PARSER.lock().unwrap_or_else(|e| e.into_inner());
    match parser.addLocationInformation(name, &mut location) {
        // Picard ignores the boolean, so a parse miss still uses the default coordinates.
        Ok(_) => Ok(Some(location)),
        Err(e)
            if matches!(
                e.class,
                "java.lang.IllegalArgumentException"
                    | "java.lang.NumberFormatException"
                    | "java.util.regex.PatternSyntaxException"
            ) =>
        {
            Ok(None)
        }
        Err(e) => Err(e),
    }
}

fn flow_bin(coordinate: i32) -> JResult<i32> {
    let size = location_bin_size();
    if size == 0 {
        return Err(JavaException {
            class: "java.lang.ArithmeticException",
            message: Some("/ by zero".into()),
        });
    }
    Ok(coordinate.wrapping_div(size))
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FlowCellTileStratifier;
impl FlowCellTileStratifier {
    pub fn new() -> Self {
        Self
    }
}

impl PositionBasedStratifier for FlowCellTileStratifier {
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<Self::Stratum>> {
        Ok(flow_location(sam)?.map(|v| i32::from(v.tile)))
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for FlowCellTileStratifier {
    type Stratum = i32;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        PositionBasedStratifier::stratify_at(self, at, locus)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("tile".into())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FlowCellYStratifier;
impl FlowCellYStratifier {
    pub fn new() -> Self {
        Self
    }
}

impl PositionBasedStratifier for FlowCellYStratifier {
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<Self::Stratum>> {
        flow_location(sam)?.map(|v| flow_bin(v.y)).transpose()
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for FlowCellYStratifier {
    type Stratum = i32;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        PositionBasedStratifier::stratify_at(self, at, locus)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("y".into())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct FlowCellXStratifier;
impl FlowCellXStratifier {
    pub fn new() -> Self {
        Self
    }
}

impl PositionBasedStratifier for FlowCellXStratifier {
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<Self::Stratum>> {
        flow_location(sam)?.map(|v| flow_bin(v.x)).transpose()
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for FlowCellXStratifier {
    type Stratum = i32;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        PositionBasedStratifier::stratify_at(self, at, locus)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("x".into())
    }
}

#[derive(Clone, Copy, Debug)]
pub struct CigarOperatorsInReadStratifier {
    operator: Option<CigarOperator>,
}
impl CigarOperatorsInReadStratifier {
    pub fn new(operator: CigarOperator) -> Self {
        Self::new_nullable(Some(operator))
    }
    pub fn new_nullable(operator: Option<CigarOperator>) -> Self {
        Self { operator }
    }
}

impl RecordStratifier for CigarOperatorsInReadStratifier {
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<Self::Stratum>> {
        ReadBaseStratification::stratifyCigarOperatorsInRead(sam, self.operator)
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for CigarOperatorsInReadStratifier {
    type Stratum = i32;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        RecordStratifier::stratify_at(self, at, locus)
    }
    fn getSuffix(&self) -> JResult<String> {
        let op=self.operator.ok_or_else(||leaf_null(
    r#"Cannot invoke "htsjdk.samtools.CigarOperator.name()" because "this.operator" is null"#
))?;
        // EQ is the enum name, whereas Display renders its SAM spelling "=".
        Ok(format!("cigar_elements_{op:?}_in_read"))
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct IndelsInReadStratifier;
impl IndelsInReadStratifier {
    pub fn new() -> Self {
        Self
    }
}

impl RecordStratifier for IndelsInReadStratifier {
    fn stratify_record(&mut self, sam: &SAMRecord) -> JResult<Option<Self::Stratum>> {
        let inserted = ReadBaseStratification::stratifyCigarOperatorsInRead(sam, CigarOperator::I)?;
        let deleted = ReadBaseStratification::stratifyCigarOperatorsInRead(sam, CigarOperator::D)?;
        Ok(inserted.zip(deleted).map(|(a, b)| a.wrapping_add(b)))
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for IndelsInReadStratifier {
    type Stratum = i32;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        RecordStratifier::stratify_at(self, at, locus)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("indels_in_read".into())
    }
}

#[derive(Clone, Copy, Debug, Default)]
pub struct IndelLengthStratifier;
impl IndelLengthStratifier {
    pub fn new() -> Self {
        Self
    }
}

#[allow(non_snake_case)]
impl RecordAndOffsetStratifier for IndelLengthStratifier {
    type Stratum = i32;
    fn stratify(
        &mut self,
        at: &RecordAndOffset,
        locus: &SAMLocusAndReference,
    ) -> JResult<Option<Self::Stratum>> {
        ReadBaseStratification::stratifyIndelLength(at, locus)
    }
    fn getSuffix(&self) -> JResult<String> {
        Ok("indel_length".into())
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
#[allow(non_camel_case_types)]
pub enum Stratifier {
    ALL,
    GC_CONTENT,
    READ_ORDINALITY,
    READ_BASE,
    READ_DIRECTION,
    PAIR_ORIENTATION,
    PAIR_PROPERNESS,
    REFERENCE_BASE,
    PRE_DINUC,
    POST_DINUC,
    HOMOPOLYMER_LENGTH,
    HOMOPOLYMER,
    BINNED_HOMOPOLYMER,
    FLOWCELL_TILE,
    FLOWCELL_Y,
    FLOWCELL_X,
    READ_GROUP,
    CYCLE,
    BINNED_CYCLE,
    SOFT_CLIPS,
    INSERT_LENGTH,
    BASE_QUALITY,
    MAPPING_QUALITY,
    MISMATCHES_IN_READ,
    ONE_BASE_PADDED_CONTEXT,
    TWO_BASE_PADDED_CONTEXT,
    CONSENSUS,
    NS_IN_READ,
    INSERTIONS_IN_READ,
    DELETIONS_IN_READ,
    INDELS_IN_READ,
    INDEL_LENGTH,
}

#[allow(non_snake_case)]
impl Stratifier {
    const fn new_entry(
        supplier: fn() -> BoxedStratifier,
        doc: &'static str,
    ) -> (fn() -> BoxedStratifier, &'static str) {
        (supplier, doc)
    }
    pub fn values() -> [Self; 32] {
        [
            Self::ALL,
            Self::GC_CONTENT,
            Self::READ_ORDINALITY,
            Self::READ_BASE,
            Self::READ_DIRECTION,
            Self::PAIR_ORIENTATION,
            Self::PAIR_PROPERNESS,
            Self::REFERENCE_BASE,
            Self::PRE_DINUC,
            Self::POST_DINUC,
            Self::HOMOPOLYMER_LENGTH,
            Self::HOMOPOLYMER,
            Self::BINNED_HOMOPOLYMER,
            Self::FLOWCELL_TILE,
            Self::FLOWCELL_Y,
            Self::FLOWCELL_X,
            Self::READ_GROUP,
            Self::CYCLE,
            Self::BINNED_CYCLE,
            Self::SOFT_CLIPS,
            Self::INSERT_LENGTH,
            Self::BASE_QUALITY,
            Self::MAPPING_QUALITY,
            Self::MISMATCHES_IN_READ,
            Self::ONE_BASE_PADDED_CONTEXT,
            Self::TWO_BASE_PADDED_CONTEXT,
            Self::CONSENSUS,
            Self::NS_IN_READ,
            Self::INSERTIONS_IN_READ,
            Self::DELETIONS_IN_READ,
            Self::INDELS_IN_READ,
            Self::INDEL_LENGTH,
        ]
    }
    pub fn name(self) -> &'static str {
        match self {
            Self::ALL => "ALL",
            Self::GC_CONTENT => "GC_CONTENT",
            Self::READ_ORDINALITY => "READ_ORDINALITY",
            Self::READ_BASE => "READ_BASE",
            Self::READ_DIRECTION => "READ_DIRECTION",
            Self::PAIR_ORIENTATION => "PAIR_ORIENTATION",
            Self::PAIR_PROPERNESS => "PAIR_PROPERNESS",
            Self::REFERENCE_BASE => "REFERENCE_BASE",
            Self::PRE_DINUC => "PRE_DINUC",
            Self::POST_DINUC => "POST_DINUC",
            Self::HOMOPOLYMER_LENGTH => "HOMOPOLYMER_LENGTH",
            Self::HOMOPOLYMER => "HOMOPOLYMER",
            Self::BINNED_HOMOPOLYMER => "BINNED_HOMOPOLYMER",
            Self::FLOWCELL_TILE => "FLOWCELL_TILE",
            Self::FLOWCELL_Y => "FLOWCELL_Y",
            Self::FLOWCELL_X => "FLOWCELL_X",
            Self::READ_GROUP => "READ_GROUP",
            Self::CYCLE => "CYCLE",
            Self::BINNED_CYCLE => "BINNED_CYCLE",
            Self::SOFT_CLIPS => "SOFT_CLIPS",
            Self::INSERT_LENGTH => "INSERT_LENGTH",
            Self::BASE_QUALITY => "BASE_QUALITY",
            Self::MAPPING_QUALITY => "MAPPING_QUALITY",
            Self::MISMATCHES_IN_READ => "MISMATCHES_IN_READ",
            Self::ONE_BASE_PADDED_CONTEXT => "ONE_BASE_PADDED_CONTEXT",
            Self::TWO_BASE_PADDED_CONTEXT => "TWO_BASE_PADDED_CONTEXT",
            Self::CONSENSUS => "CONSENSUS",
            Self::NS_IN_READ => "NS_IN_READ",
            Self::INSERTIONS_IN_READ => "INSERTIONS_IN_READ",
            Self::DELETIONS_IN_READ => "DELETIONS_IN_READ",
            Self::INDELS_IN_READ => "INDELS_IN_READ",
            Self::INDEL_LENGTH => "INDEL_LENGTH",
        }
    }
    pub fn valueOf(name: &str) -> JResult<Self> {
        Self::values().into_iter().find(|v|v.name()==name).ok_or_else(||JavaException{
            class:"java.lang.IllegalArgumentException",
            message:Some(format!("No enum constant picard.sam.SamErrorMetric.ReadBaseStratification.Stratifier.{name}").into()),
        })
    }
    fn metadata(self) -> (fn() -> BoxedStratifier, &'static str) {
        use ReadBaseStratification as S;
        use StratumValue as V;
        match self {
            Self::ALL => Self::new_entry(
                || S::wrapStaticReadFunction(|_| Ok(Some(V::Text("all".into()))), "all"),
                "Puts all bases in the same stratum.",
            ),
            Self::GC_CONTENT => Self::new_entry(
                || {
                    S::wrapStaticReadFunction(
                        |sam| {
                            Ok(GC_STRATIFIER
                                .lock()
                                .unwrap_or_else(|p| p.into_inner())
                                .stratify_record(sam)?
                                .map(V::Gc))
                        },
                        "gc",
                    )
                },
                "The GC-content of the read.",
            ),
            Self::READ_ORDINALITY => Self::new_entry(
                || {
                    S::wrapStaticReadFunction(
                        |s| Ok(ReadOrdinality::of(s)?.map(V::Ordinal)),
                        "read_ordinality",
                    )
                },
                "The read ordinality (i.e. first or second).",
            ),
            Self::READ_BASE => Self::new_entry(
                || read_base_stratifier(0, "read_base"),
                "the base in the original reading direction.",
            ),
            Self::READ_DIRECTION => Self::new_entry(
                || {
                    S::wrapStaticReadFunction(
                        |s| Ok(Some(V::Direction(ReadDirection::of(s)?))),
                        "read_direction",
                    )
                },
                "The alignment direction of the read (encoded as + or -).",
            ),
            Self::PAIR_ORIENTATION => Self::new_entry(
                || {
                    S::wrapStaticReadFunction(
                        |s| Ok(PairOrientation::of(s)?.map(V::Orientation)),
                        "pair_orientation",
                    )
                },
                "The read-pair's orientation (encoded as '[FR]1[FR]2').",
            ),
            Self::PAIR_PROPERNESS => Self::new_entry(
                || {
                    S::wrapStaticReadFunction(
                        |s| Ok(Some(V::Proper(ProperPaired::of(s)?))),
                        "pair_proper",
                    )
                },
                "The properness of the read-pair's alignment. Looks for indications of chimerism.",
            ),
            Self::REFERENCE_BASE => Self::new_entry(
                || {
                    S::wrapStaticFunction(
                        |a, l| Ok(S::stratifyReferenceBase(a, l)?.map(V::Base)),
                        "ref_base",
                    )
                },
                "The reference base in the read's direction.",
            ),
            Self::PRE_DINUC => Self::new_entry(
                || {
                    pair_with_suffix(
                        read_base_stratifier(-1, "prev_base"),
                        Self::REFERENCE_BASE.makeStratifier(),
                        "pre_dinuc",
                    )
                },
                "The read base at the previous cycle, and the current reference base.",
            ),
            Self::POST_DINUC => Self::new_entry(
                || {
                    pair_with_suffix(
                        Self::REFERENCE_BASE.makeStratifier(),
                        read_base_stratifier(1, "next_base"),
                        "post_dinuc",
                    )
                },
                "The read base at the subsequent cycle, and the current reference base.",
            ),
            Self::HOMOPOLYMER_LENGTH => Self::new_entry(
                || {
                    S::wrapStaticFunction(
                        |a, l| Ok(S::stratifyHomopolymerLength(a, l)?.map(V::Integer)),
                        "homopolymer_length",
                    )
                },
                "The length of homopolymer the base is part of (only accounts for bases that were read prior to the current base).",
            ),
            Self::HOMOPOLYMER => Self::new_entry(
                || {
                    pair_with_suffix(
                        Self::HOMOPOLYMER_LENGTH.makeStratifier(),
                        Self::PRE_DINUC.makeStratifier(),
                        "homopolymer_and_following_ref_base",
                    )
                },
                "The length of homopolymer, the base that the homopolymer is comprised of, and the reference base.",
            ),
            Self::BINNED_HOMOPOLYMER => Self::new_entry(
                || {
                    pair_with_suffix(
                        boxed_value(
                            LongShortHomopolymerStratifier::new(
                                *BINNED_LIMIT
                                    .get_or_init(|| LONG_HOMOPOLYMER.load(Ordering::Relaxed)),
                            ),
                            V::Length,
                        ),
                        Self::PRE_DINUC.makeStratifier(),
                        "binned_length_homopolymer_and_following_ref_base",
                    )
                },
                "The scale of homopolymer (long or short), the base that the homopolymer is comprised of, and the reference base.",
            ),
            Self::FLOWCELL_TILE => Self::new_entry(
                || boxed_value(FlowCellTileStratifier::new(), V::Integer),
                "The flowcell and tile where the base was read (taken from the read name).",
            ),
            Self::FLOWCELL_Y => Self::new_entry(
                || boxed_value(FlowCellYStratifier::new(), V::Integer),
                "The y-coordinate of the read (taken from the read name)",
            ),
            Self::FLOWCELL_X => Self::new_entry(
                || boxed_value(FlowCellXStratifier::new(), V::Integer),
                "The x-coordinate of the read (taken from the read name)",
            ),
            Self::READ_GROUP => Self::new_entry(
                || {
                    S::wrapStaticReadFunction(
                        |s| Ok(S::stratifyReadGroup(s)?.map(|text| V::Text(text.into()))),
                        "read_group",
                    )
                },
                "The read-group id of the read.",
            ),
            Self::CYCLE => Self::new_entry(
                || S::wrapStaticFunctionAt(|a| Ok(Some(V::Integer(S::stratifyCycle(a)?))), "cycle"),
                "The machine cycle during which the base was read.",
            ),
            Self::BINNED_CYCLE => Self::new_entry(
                || boxed_value(BinnedReadCycleStratifier::new(), V::Cycle),
                "The binned machine cycle. Similar to CYCLE, but binned into 5 evenly spaced ranges across the size of the read.  This stratifier may produce confusing results when used on datasets with variable sized reads.",
            ),
            Self::SOFT_CLIPS => Self::new_entry(
                || {
                    S::wrapStaticReadFunction(
                        |s| Ok(Some(V::Integer(S::stratifySoftClippedBases(s)?))),
                        "softclipped_bases",
                    )
                },
                "The number of softclipped bases the read has.",
            ),
            Self::INSERT_LENGTH => Self::new_entry(
                || {
                    S::wrapStaticReadFunction(
                        |s| Ok(Some(V::Integer(S::stratifyInsertLength(s)?))),
                        "insert_length",
                    )
                },
                "The insert-size they came from (taken from the TLEN field.)",
            ),
            Self::BASE_QUALITY => Self::new_entry(
                || {
                    S::wrapStaticFunctionAt(
                        |a| Ok(Some(V::Quality(S::stratifyBaseQuality(a)?))),
                        "base_quality",
                    )
                },
                "The base quality.",
            ),
            Self::MAPPING_QUALITY => Self::new_entry(
                || {
                    S::wrapStaticReadFunction(
                        |s| Ok(Some(V::Integer(S::stratifyMappingQuality(s)?))),
                        "mapping_quality",
                    )
                },
                "The read's mapping quality.",
            ),
            Self::MISMATCHES_IN_READ => Self::new_entry(
                || boxed_value(MismatchesInReadStratifier::new(), V::Integer),
                "The number of bases in the read that mismatch the reference, excluding the current base.  This stratifier requires the NM tag.",
            ),
            Self::ONE_BASE_PADDED_CONTEXT => Self::new_entry(
                || {
                    S::wrapStaticFunction(
                        |a, l| {
                            Ok(S::stratifySurroundingContext(a, l, 1, 1)?
                                .map(|text| V::Text(text.into())))
                        },
                        "one_base_padded_context",
                    )
                },
                "The current reference base and a one base padded region from the read resulting in a 3-base context.",
            ),
            Self::TWO_BASE_PADDED_CONTEXT => Self::new_entry(
                || {
                    S::wrapStaticFunction(
                        |a, l| {
                            Ok(S::stratifySurroundingContext(a, l, 2, 2)?
                                .map(|text| V::Text(text.into())))
                        },
                        "two_base_padded_context",
                    )
                },
                "The current reference base and a two base padded region from the read resulting in a 5-base context.",
            ),
            Self::CONSENSUS => Self::new_entry(
                || boxed_value(ConsensusStratifier::new(), V::Consensus),
                "Whether or not duplicate reads were used to form a consensus read.  This stratifier makes use of the aD, bD, and cD tags for duplex consensus reads.  If the reads are single index consensus, only the cD tags are used.",
            ),
            Self::NS_IN_READ => Self::new_entry(
                || boxed_value(NsInReadStratifier::new(), V::Integer),
                "The number of Ns in the read.",
            ),
            Self::INSERTIONS_IN_READ => Self::new_entry(
                || {
                    boxed_value(
                        CigarOperatorsInReadStratifier::new(CigarOperator::I),
                        V::Integer,
                    )
                },
                "The number of Insertions in the read cigar.",
            ),
            Self::DELETIONS_IN_READ => Self::new_entry(
                || {
                    boxed_value(
                        CigarOperatorsInReadStratifier::new(CigarOperator::D),
                        V::Integer,
                    )
                },
                "The number of Deletions in the read cigar.",
            ),
            Self::INDELS_IN_READ => Self::new_entry(
                || boxed_value(IndelsInReadStratifier::new(), V::Integer),
                "The number of INDELs in the read cigar.",
            ),
            Self::INDEL_LENGTH => Self::new_entry(
                || boxed_value(IndelLengthStratifier::new(), V::Integer),
                "The number of bases in an indel",
            ),
        }
    }
    pub fn getHelpDoc(self) -> JResult<String> {
        let (make, doc) = self.metadata();
        Ok(format!("{doc} Suffix is '{}'.", make().getSuffix()?))
    }
    pub fn makeStratifier(self) -> BoxedStratifier {
        let (make, _) = self.metadata();
        make()
    }
}

#[cfg(test)]
mod tests {

    use super::*;
    use AlignmentType::{Deletion, Insertion, Match};
    use ReadBaseStratification as Stratifier;
    use ruhtsjdk::htsjdk::samtools::{SAMSequenceRecord, util::LocusInfo};

    fn at(cigar: &str, offset: i32, kind: AlignmentType) -> RecordAndOffset {
        let mut record = SAMRecord::new(None);
        record.setCigarString(cigar);
        RecordAndOffset::withAlignmentType(record, offset, kind)
    }

    #[test]
    fn soft_clips_consume_bases_and_deletion_can_precede_the_first_base() {
        let locus = SAMLocusAndReference::new(
            LocusInfo::new(SAMSequenceRecord::new("chr1", 20).unwrap(), 1),
            b'A',
        );
        for (cigar, offset, kind, result) in [
            ("", 0, Insertion, None),
            ("1M1I", 1, Insertion, Some(1)),
            ("1I", 0, Insertion, Some(1)),
            ("1I1M", 0, Insertion, Some(1)),
            ("1D1M", -1, Deletion, Some(1)),
            ("1S1I1D", 1, Insertion, Some(1)),
            ("1S1D1M1I", 0, Deletion, Some(1)),
            ("2D2I1M", 0, Insertion, Some(2)),
            ("2I2D1M", 1, Deletion, Some(2)),
            ("2M3D", i32::MAX, Deletion, None),
            ("invalid", i32::MIN, Match, Some(0)),
        ] {
            let read = at(cigar, offset, kind);
            assert_eq!(
                Stratifier::stratifyIndelLength(&read, &locus).unwrap(),
                result
            );
        }

        for read in [at("2M3D", 0, Insertion), at("1S2D", -1, Deletion)] {
            assert!(Stratifier::getIndelElement(&read).unwrap().is_some());
            let err = Stratifier::stratifyIndelLength(&read, &locus).unwrap_err();
            assert_eq!(err.class, "java.lang.IllegalStateException");
        }
    }

    #[test]
    fn null_record_precedes_offset_validation_and_offset_precedes_decoding() {
        let err = Stratifier::get_indel_element_for(None, -3, Deletion).unwrap_err();
        assert_eq!(
            err.to_string(),
            "java.lang.IllegalArgumentException: record must not be null."
        );
        let err = Stratifier::getIndelElement(&at("1", -1, Insertion)).unwrap_err();
        assert_eq!(
            err.to_string(),
            "java.lang.IllegalArgumentException: offset must greater than zero for an insertion."
        );
        let err = Stratifier::getIndelElement(&at("1", 0, Insertion)).unwrap_err();
        assert_eq!(err.class, "java.lang.ArrayIndexOutOfBoundsException");
        let mut record = SAMRecord::new(None);
        record.setCigar(None);
        let err = Stratifier::get_indel_element_for(Some(&record), 0, Insertion).unwrap_err();
        assert_eq!(
            err.to_string(),
            r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.Cigar.isEmpty()" because "cigar" is null"#
        );
    }

    use ReadBaseStratification as S;

    fn leaf_at(sequence: &[u8], negative: bool, offset: i32) -> RecordAndOffset {
        let mut record = SAMRecord::new(None);
        record.setReadBases(sequence.to_owned());
        record.setReadNegativeStrandFlag(negative);
        RecordAndOffset::new(record, offset)
    }

    fn locus(reference: u8) -> SAMLocusAndReference {
        SAMLocusAndReference::new(
            LocusInfo::new(SAMSequenceRecord::new("c", 10).unwrap(), 1),
            reference,
        )
    }

    #[test]
    fn quintiles_take_the_lower_bin_and_format_rejected_values() {
        use CycleBin::*;
        for (value, expected) in [
            (0.0, QUINTILE_1),
            (0.2, QUINTILE_1),
            (0.4, QUINTILE_2),
            (0.6, QUINTILE_3),
            (0.8, QUINTILE_4),
            (1.0, QUINTILE_5),
        ] {
            assert_eq!(CycleBin::valueOf(value).unwrap(), expected);
        }
        for (value, expected) in [
            (-1.0, "-1.00000"),
            (1.000001, "1.00000"),
            (-0.00001234565, "-1.23457e-05"),
            (-0.00009999995, "-0.000100000"),
            (999999.5, "1.00000e+06"),
            (f64::NAN, "NaN"),
            (f64::INFINITY, "Infinity"),
            (f64::NEG_INFINITY, "-Infinity"),
            (-f64::from_bits(1), "-4.90000e-324"),
            (-1.0e23, "-1.00000e+23"),
            (-1234565.0, "-1.23457e+06"),
        ] {
            let err = CycleBin::valueOf(value).unwrap_err();
            assert_eq!(err.class, "java.lang.IllegalArgumentException");
            assert_eq!(
                err.message.unwrap().to_string(),
                format!(
                    "Value for CycleBin must be between 0 and 1 (inclusive), found: {expected}"
                )
            );
        }
    }

    #[test]
    fn labels_keep_the_java_same_strand_orientation() {
        let mut record = SAMRecord::new(None);
        record.setCigarString("*");
        assert_eq!(ReadOrdinality::of(&record).unwrap(), None);
        assert_eq!(PairOrientation::of(&record).unwrap(), None);
        assert_eq!(
            ProperPaired::of(&record).unwrap_err().class,
            "java.lang.IllegalStateException"
        );
        record.setReadPairedFlag(true);
        assert_eq!(
            ReadOrdinality::of(&record).unwrap(),
            Some(ReadOrdinality::SECOND)
        );
        assert_eq!(
            PairOrientation::of(&record).unwrap(),
            Some(PairOrientation::R1R2)
        );
        record.setReadNegativeStrandFlag(true);
        record.setMateNegativeStrandFlag(true);
        assert_eq!(
            PairOrientation::of(&record).unwrap(),
            Some(PairOrientation::F1F2)
        );
        assert_eq!(ReadDirection::of(&record).unwrap().to_string(), "-");
        assert_eq!(ProperPaired::of(&record).unwrap(), ProperPaired::IMPROPER);
    }

    #[test]
    fn directional_context_distinguishes_a_missing_center_from_a_missing_neighbor() {
        let read = leaf_at(b"ATTCG", false, 2);
        assert_eq!(
            S::stratifySurroundingContext(&read, &locus(b'N'), 1, 1)
                .unwrap()
                .as_deref(),
            Some("TnullC")
        );
        assert_eq!(
            S::stratifySurroundingContext(&read, &locus(b'C'), 3, 2).unwrap(),
            None
        );
        let rev = leaf_at(b"ATTCG", true, 2);
        assert_eq!(
            S::stratifySurroundingContext(&rev, &locus(b'C'), 1, 1)
                .unwrap()
                .as_deref(),
            Some("GGA")
        );
        assert_eq!(
            S::stratifySurroundingContext(&rev, &locus(b'C'), -5, 1)
                .unwrap_err()
                .class,
            "java.lang.NegativeArraySizeException"
        );
        assert_eq!(S::stratifySequenceBase(-1, false).unwrap(), '\u{ffff}');
        assert_eq!(
            S::stratifySequenceBase(0, None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
    }

    #[test]
    fn homopolymers_compare_preceding_bytes_case_sensitively() {
        let read = leaf_at(b"TttAtTT", false, 3);
        let rev = leaf_at(b"TttAtTT", true, 3);
        assert_eq!(
            S::stratifyHomopolymerLength(&read, &locus(b'G')).unwrap(),
            Some(2)
        );
        assert_eq!(
            S::stratifyHomopolymerLength(&rev, &locus(b'G')).unwrap(),
            Some(1)
        );
        assert_eq!(
            S::stratifyHomopolymerLength(&rev, &locus(b'n')).unwrap(),
            None
        );
        let extreme = leaf_at(b"A", false, i32::MAX);
        assert_eq!(S::stratifyCycle(&extreme).unwrap(), i32::MIN);
        let mut record = SAMRecord::new(None);
        record.setInferredInsertSize(i32::MIN);
        assert_eq!(S::stratifyInsertLength(&record).unwrap(), i32::MIN);
    }

    #[test]
    fn cigar_and_read_group_failures_are_specific_to_each_stratifier() {
        let mut record = SAMRecord::new(None);
        record.setCigar(None);
        assert_eq!(S::stratifySoftClippedBases(&record).unwrap(), -1);
        assert_eq!(
            S::stratifyCigarOperatorsInRead(&record, CigarOperator::I).unwrap(),
            None
        );
        assert_eq!(
            S::stratifyReadGroup(&record).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        record.setCigarString("1");
        assert_eq!(
            S::stratifyCigarOperatorsInRead(&record, CigarOperator::D).unwrap(),
            None
        );
        assert_eq!(
            S::stratifySoftClippedBases(&record).unwrap_err().class,
            "java.lang.ArrayIndexOutOfBoundsException"
        );
        record.setCigarString("2S2M3I1D4S");
        assert_eq!(S::stratifySoftClippedBases(&record).unwrap(), 6);
        assert_eq!(
            S::stratifyCigarOperatorsInRead(&record, CigarOperator::I).unwrap(),
            Some(3)
        );
        assert_eq!(
            S::stratifyCigarOperatorsInRead(&record, None).unwrap(),
            Some(0)
        );
    }

    use ruhtsjdk::htsjdk::samtools::SAMTagValue as Value;

    fn mid_locus() -> SAMLocusAndReference {
        SAMLocusAndReference::new(
            LocusInfo::new(SAMSequenceRecord::new("chr", 100).unwrap(), 1),
            b'A',
        )
    }

    #[test]
    fn gc_cache_distinguishes_equal_hashes_and_retains_whole_percent_labels() {
        let mut gc = GCContentStratifier::new().unwrap();
        gc.limit = 2;
        let record = |bases: &[u8]| {
            let mut sam = SAMRecord::new(None);
            sam.setReadBases(bases.to_vec());
            sam
        };
        // Arrays.hashCode uses a factor of 31. The two reads have equal
        // hashes but different GC fractions, so equality must still be checked.
        let a = record(b"Ac");
        let b = record(b"BD");
        assert_eq!(a.hashCode().unwrap(), b.hashCode().unwrap());
        let c = record(b"CGC");
        let mut gc_of = |sam: &SAMRecord| gc.stratify_record(sam).unwrap().unwrap();
        assert_eq!(gc_of(&a).percent(), 50);
        assert_eq!(gc_of(&b).to_string(), "0.0");
        assert_eq!(gc_of(&a).as_double(), 0.5);
        assert_eq!(gc_of(&c).to_string(), "1.0");
        assert_eq!(gc_of(&record(b"GAA")).to_string(), "0.33");
        assert_eq!(gc.recency.len(), 2);
    }

    #[test]
    fn ns_cache_is_shared_by_stratifiers_via_the_read() {
        let mut sam = SAMRecord::new(None);
        sam.setReadBases(b"Nn.A".to_vec());
        assert_eq!(
            NsInReadStratifier::new().stratify_record(&sam).unwrap(),
            Some(3)
        );
        sam.setReadBases(b"AC".to_vec());
        assert_eq!(
            NsInReadStratifier::new().stratify_record(&sam).unwrap(),
            Some(3)
        );
        sam.setTransientAttribute("numberOfNs", Some(std::sync::Arc::new(2_i64)));
        assert_eq!(
            NsInReadStratifier::new()
                .stratify_record(&sam)
                .unwrap_err()
                .class,
            "java.lang.ClassCastException"
        );
    }

    #[test]
    fn consensus_requires_paired_strand_tags_and_gives_total_one_precedence() {
        let mut sam = SAMRecord::new(None);
        let mut by_consensus = ConsensusStratifier::new();
        sam.setAttribute("aD", Value::String("bad".into())).unwrap();
        assert_eq!(
            by_consensus.stratify_record(&sam).unwrap(),
            Some(Consensus::UNKNOWN)
        );
        sam.setAttribute("bD", Value::Integer(2)).unwrap();
        assert!(by_consensus.stratify_record(&sam).is_err());
        sam.setAttribute("aD", Value::Integer(3)).unwrap();
        assert_eq!(
            by_consensus.stratify_record(&sam).unwrap(),
            Some(Consensus::DUPLEX_CONSENSUS)
        );
        sam.setAttribute("cD", Value::Integer(1)).unwrap();
        assert_eq!(
            by_consensus.stratify_record(&sam).unwrap(),
            Some(Consensus::SIMPLEX_SINGLETON)
        );
    }

    #[test]
    fn missing_nm_precedes_base_access_and_case_sensitive_subtraction_wraps() {
        let mut sam = SAMRecord::new(None);
        let mut mismatch = MismatchesInReadStratifier::new();
        let loc = mid_locus();
        let invalid = RecordAndOffset::new(sam.clone(), -1);
        assert_eq!(mismatch.stratify(&invalid, &loc).unwrap(), None);
        sam.setReadBases(b"a".to_vec());
        sam.setAttribute("NM", Value::Integer(i32::MIN)).unwrap();
        assert_eq!(
            mismatch
                .stratify(&RecordAndOffset::new(sam, 0), &loc)
                .unwrap(),
            Some(i32::MAX)
        );
    }
}
