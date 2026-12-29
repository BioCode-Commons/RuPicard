//! Port of `picard/util/BaitDesigner.java` (owner: T06).
use super::sequence_dictionary_utils::SequenceDictionaryUtils;
use crate::helpers::{exceptions, strings::encoded};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    reference::{ReferenceSequence, ReferenceSequenceFileWalker},
    util::{
        CoordMath, IOUtil, IOUtilOutput, Interval, IntervalList, OverlapDetector, SequenceUtil,
        StringUtil,
    },
};
use rupicard_jdk::java::lang::throwable::JavaException;
use rupicard_jdk::java::{
    io::file::{absolute, file_name},
    lang::{double, j_str::JStr, math::round_f64},
};
use std::{
    fmt,
    io::{BufWriter, Write},
    path::Path,
};

const CLASS: &str = "picard.util.BaitDesigner";
fn out_of_memory() -> JavaException {
    exceptions::error("java.lang.OutOfMemoryError", "Java heap space")
}
fn null_strategy() -> JavaException {
    exceptions::error(
        "java.lang.NullPointerException",
        r#"Cannot invoke "picard.util.BaitDesigner$DesignStrategy.design(picard.util.BaitDesigner, htsjdk.samtools.util.Interval, htsjdk.samtools.reference.ReferenceSequence)" because "this.DESIGN_STRATEGY" is null"#,
    )
}

/// `new File(parent, child)`. The child stays below its parent even when it starts with a separator.
fn child_file(parent: &str, child: &str) -> String {
    file_name(&format!("{parent}/{child}"))
}

/// `NumberFormat.getIntegerInstance().format(int)` for the US and root locales.
fn format_integer(value: i32) -> String {
    let digits = value.unsigned_abs().to_string();
    let mut text = String::from(if value < 0 { "-" } else { "" });
    for (i, digit) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            text.push(',');
        }
        text.push(digit);
    }
    text
}

/// Subclass of Interval for representing baits, that caches the bait sequence.
struct Bait {
    interval: Interval,
    bases: Vec<u8>,
}
#[allow(non_snake_case)]
impl Bait {
    fn new(sequence: Option<&str>, start: i32, end: i32, negative: bool, name: &str) -> Self {
        Self {
            interval: Interval::withStrandAndName(sequence, start, end, negative, Some(name)),
            bases: Vec::new(),
        }
    }

    /// Cache the bases of this bait from the sequence it is on.
    fn addBases(
        &mut self,
        reference: &ReferenceSequence,
        use_strand_info: bool,
    ) -> NativeResult<()> {
        let length = self.interval.length();
        let bases = reference.getBases();
        let from = self.interval.getStart().wrapping_sub(1);
        let until = i64::from(from) + i64::from(length);
        if length < 0 {
            return Err(exceptions::error(
                "java.lang.NegativeArraySizeException",
                length.to_string(),
            )
            .into());
        }
        if from < 0 {
            return Err(exceptions::error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "arraycopy: source index {from} out of bounds for byte[{}]",
                    bases.len()
                ),
            )
            .into());
        }
        if until > bases.len() as i64 {
            return Err(exceptions::error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "arraycopy: last source index {until} out of bounds for byte[{}]",
                    bases.len()
                ),
            )
            .into());
        }
        let mut tmp = bases[from as usize..until as usize].to_vec();
        if use_strand_info && self.interval.isNegativeStrand() {
            SequenceUtil::reverseComplementInPlace(&mut tmp);
        }
        self.setBases(tmp);
        Ok(())
    }

    fn getMaskedBaseCount(&self) -> NativeResult<i32> {
        BaitDesigner::getMaskedBaseCount(&self.bases, 0, self.bases.len() as i32)
    }

    fn toString(&self) -> String {
        format!(
            "Bait{{name={}, bases={}}}",
            self.interval.getName().unwrap_or("null"),
            StringUtil::bytesToString(&self.bases)
        )
    }

    fn setBases(&mut self, bases: Vec<u8>) {
        self.bases = bases;
    }

    fn getBases(&self) -> &[u8] {
        &self.bases
    }
}

/// Implementation that "constrains" baits to be within the target region when possible.
struct CenteredConstrained;
impl CenteredConstrained {
    fn design(
        designer: &BaitDesigner,
        target: &Interval,
        reference: &ReferenceSequence,
    ) -> NativeResult<Vec<Bait>> {
        let mut baits = Vec::new();
        let bait_size = designer.BAIT_SIZE;
        let bait_offset = designer.BAIT_OFFSET;

        // Treat targets less than a bait length differently
        if target.length() <= bait_size {
            let midpoint = target.getStart().wrapping_add(target.length() / 2);
            let bait_start = midpoint.wrapping_sub(bait_size / 2);
            let mut bait = Bait::new(
                target.getContig(),
                bait_start,
                CoordMath::getEnd(bait_start, bait_size),
                target.isNegativeStrand(),
                &designer.makeBaitName(target.getName(), 1, 1),
            );
            bait.addBases(reference, designer.DESIGN_ON_TARGET_STRAND)?;
            baits.push(bait);
            return Ok(baits);
        }

        // Work out how many baits we need and how to space them
        let bait_count = 1i32.wrapping_add(
            (f64::from(target.length().wrapping_sub(bait_size)) / f64::from(bait_offset)).ceil()
                as i32,
        );
        let first_bait_start = target.getStart();
        let last_bait_start = CoordMath::getStart(target.getEnd(), bait_size);
        let actual_shift = f64::from(last_bait_start.wrapping_sub(first_bait_start))
            / f64::from(bait_count.wrapping_sub(1));

        // And then design them
        let mut bait_index = 1i32;
        let mut start = first_bait_start;
        while start <= last_bait_start {
            let mut bait = Bait::new(
                target.getContig(),
                start,
                CoordMath::getEnd(start, bait_size),
                target.isNegativeStrand(),
                &designer.makeBaitName(target.getName(), bait_index, bait_count),
            );
            bait.addBases(reference, designer.DESIGN_ON_TARGET_STRAND)?;
            baits.push(bait);

            // Recalculate from actual_shift to avoid compounding rounding errors
            start = first_bait_start
                .wrapping_add(round_f64(actual_shift * f64::from(bait_index)) as i32);
            // An offset of zero, or a negative one beyond the target, repeats the same start.
            // Java then collects baits until the heap is exhausted.
            if bait_offset == 0 || (bait_count == 1 && start >= 1) {
                return Err(out_of_memory().into());
            }
            bait_index += 1;
        }
        Ok(baits)
    }
}

/// Design that places baits at fixed offsets over targets, allowing them to hang off the ends
/// as dictated by the target size and offset.
struct FixedOffset;
impl FixedOffset {
    fn design(
        designer: &BaitDesigner,
        target: &Interval,
        reference: &ReferenceSequence,
    ) -> NativeResult<Vec<Bait>> {
        let mut baits = Vec::new();
        let bait_size = designer.BAIT_SIZE;
        let bait_offset = designer.BAIT_OFFSET;
        let min_target_size = bait_size.wrapping_add(
            bait_offset.wrapping_mul(designer.MINIMUM_BAITS_PER_TARGET.wrapping_sub(1)),
        );

        // Redefine the target to be the size of a bait, or the size that a number of baits
        // tiled across the target at the fixed offset
        let t2 = if target.length() < min_target_size {
            let addon = min_target_size.wrapping_sub(target.length());
            let left = addon / 2;
            let right = addon.wrapping_sub(left);
            Interval::withStrandAndName(
                target.getContig(),
                target.getStart().wrapping_sub(left).max(1),
                target.getEnd().wrapping_add(right).min(reference.length()),
                target.isNegativeStrand(),
                target.getName(),
            )
        } else {
            target.clone()
        };

        // Work out how many baits we need and how to space them
        let bait_count = 1i32.wrapping_add(
            (f64::from(t2.length().wrapping_sub(bait_size)) / f64::from(bait_offset)).ceil() as i32,
        );
        let baited_bases =
            bait_size.wrapping_add(bait_offset.wrapping_mul(bait_count.wrapping_sub(1)));
        let first_bait_start = t2
            .getStart()
            .wrapping_sub(baited_bases.wrapping_sub(t2.length()) / 2)
            .max(1);

        // And then design them
        let bases = reference.getBases();
        let max_masked = designer.REPEAT_TOLERANCE;
        let masked = BaitDesigner::getMaskedBaseCount;
        for i in 1..=bait_count {
            let mut start = first_bait_start.wrapping_add(bait_offset.wrapping_mul(i - 1));
            let mut end = CoordMath::getEnd(start, bait_size);
            if end > reference.length() {
                break;
            }

            // If there are too many soft masked bases try shifting it around
            if masked(bases, start.wrapping_sub(1), end)? > max_masked {
                let max_move = bait_offset.wrapping_mul(3) / 4;
                for shift in 1..=max_move {
                    // Move it "backwards?"
                    if start - shift >= 1
                        && masked(bases, start - shift - 1, end - shift)? <= max_masked
                    {
                        start -= shift;
                        end -= shift;
                        break;
                    }
                    // Move it "forwards"?
                    if end.wrapping_add(shift) <= reference.length()
                        && masked(bases, start + shift - 1, end + shift)? <= max_masked
                    {
                        start += shift;
                        end += shift;
                        break;
                    }
                }
            }

            let mut bait = Bait::new(
                t2.getContig(),
                start,
                end,
                t2.isNegativeStrand(),
                &designer.makeBaitName(t2.getName(), i, bait_count),
            );
            bait.addBases(reference, designer.DESIGN_ON_TARGET_STRAND)?;
            baits.push(bait);
        }
        Ok(baits)
    }
}

/// Ultra simple bait design algorithm that just lays down baits starting at the target start position
/// until either the bait start runs off the end of the target or the bait would run off the sequence
struct Simple;
impl Simple {
    fn design(
        designer: &BaitDesigner,
        target: &Interval,
        reference: &ReferenceSequence,
    ) -> NativeResult<Vec<Bait>> {
        let mut baits = Vec::new();
        let bait_size = designer.BAIT_SIZE;
        let bait_offset = designer.BAIT_OFFSET;
        let last_possible_bait_start = target
            .getEnd()
            .min(reference.length().wrapping_sub(bait_size));
        let bait_count = 1i32.wrapping_add(
            (f64::from(last_possible_bait_start.wrapping_sub(target.getStart()))
                / f64::from(bait_offset))
            .floor() as i32,
        );

        let mut i = 0;
        let mut start = target.getStart();
        while start < last_possible_bait_start {
            i += 1;
            let mut bait = Bait::new(
                target.getContig(),
                start,
                CoordMath::getEnd(start, bait_size),
                target.isNegativeStrand(),
                &designer.makeBaitName(target.getName(), i, bait_count),
            );
            bait.addBases(reference, designer.DESIGN_ON_TARGET_STRAND)?;
            baits.push(bait);
            // Java repeats this start until the heap is exhausted.
            if bait_offset == 0 {
                return Err(out_of_memory().into());
            }
            start = start.wrapping_add(bait_offset);
        }
        Ok(baits)
    }
}

/// Set of possible design strategies for bait design.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DesignStrategy {
    CenteredConstrained,
    FixedOffset,
    Simple,
}
impl DesignStrategy {
    pub const VALUES: [Self; 3] = [Self::CenteredConstrained, Self::FixedOffset, Self::Simple];

    /// The enum constant with this name.
    pub fn parse(name: &str) -> Option<Self> {
        Self::VALUES.into_iter().find(|s| s.to_string() == name)
    }

    fn design(
        self,
        designer: &BaitDesigner,
        target: &Interval,
        reference: &ReferenceSequence,
    ) -> NativeResult<Vec<Bait>> {
        match self {
            Self::CenteredConstrained => CenteredConstrained::design(designer, target, reference),
            Self::FixedOffset => FixedOffset::design(designer, target, reference),
            Self::Simple => Simple::design(designer, target, reference),
        }
    }
}
impl fmt::Display for DesignStrategy {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(self, f)
    }
}

/// Designs baits for hybrid selection. The arguments and the output members carry their Java
/// names, which `writeParametersFile` prints. `None` stands for a Java null.
#[allow(non_snake_case)]
pub struct BaitDesigner {
    pub REFERENCE_SEQUENCE: Option<String>,
    pub TARGETS: Option<String>,
    pub DESIGN_NAME: Option<String>,
    pub LEFT_PRIMER: Option<String>,
    pub RIGHT_PRIMER: Option<String>,
    pub DESIGN_STRATEGY: Option<DesignStrategy>,
    pub BAIT_SIZE: i32,
    pub MINIMUM_BAITS_PER_TARGET: i32,
    pub BAIT_OFFSET: i32,
    pub PADDING: i32,
    pub REPEAT_TOLERANCE: i32,
    pub POOL_SIZE: i32,
    pub FILL_POOLS: bool,
    pub DESIGN_ON_TARGET_STRAND: bool,
    pub MERGE_NEARBY_TARGETS: bool,
    pub OUTPUT_AGILENT_FILES: bool,
    pub OUTPUT_DIRECTORY: Option<String>,

    // "Output" members that are also picked up by writeParametersFile
    TARGET_TERRITORY: i32,
    TARGET_COUNT: i32,
    BAIT_TERRITORY: i32,
    BAIT_COUNT: i32,
    BAIT_TARGET_TERRITORY_INTERSECTION: i32,
    ZERO_BAIT_TARGETS: i32,
    DESIGN_EFFICIENCY: f64,
}
impl Default for BaitDesigner {
    fn default() -> Self {
        Self {
            REFERENCE_SEQUENCE: None,
            TARGETS: None,
            DESIGN_NAME: None,
            LEFT_PRIMER: Some("ATCGCACCAGCGTGT".into()),
            RIGHT_PRIMER: Some("CACTGCGGCTCCTCA".into()),
            DESIGN_STRATEGY: Some(DesignStrategy::FixedOffset),
            BAIT_SIZE: 120,
            MINIMUM_BAITS_PER_TARGET: 2,
            BAIT_OFFSET: 80,
            PADDING: 0,
            REPEAT_TOLERANCE: 50,
            POOL_SIZE: 55000,
            FILL_POOLS: true,
            DESIGN_ON_TARGET_STRAND: false,
            MERGE_NEARBY_TARGETS: true,
            OUTPUT_AGILENT_FILES: true,
            OUTPUT_DIRECTORY: None,
            TARGET_TERRITORY: 0,
            TARGET_COUNT: 0,
            BAIT_TERRITORY: 0,
            BAIT_COUNT: 0,
            BAIT_TARGET_TERRITORY_INTERSECTION: 0,
            ZERO_BAIT_TARGETS: 0,
            DESIGN_EFFICIENCY: 0.0,
        }
    }
}
#[allow(non_snake_case)]
impl BaitDesigner {
    pub const USAGE_SUMMARY: &str = "Designs oligonucleotide baits for hybrid selection reactions.";
    pub const USAGE_DETAILS: &str = concat!(
        "<p>This tool is used to design custom bait sets for hybrid selection experiments. The following ",
        "files are input into BaitDesigner: a (TARGET) interval list indicating the sequences of interest, e.g. exons with their ",
        "respective coordinates, a reference sequence, and a unique identifier string (DESIGN_NAME). </p>",
        "<p>The tool will output interval_list files of both bait and target sequences as well as the actual bait sequences in ",
        "FastA format. At least two baits are output for each target sequence, with greater numbers for larger intervals. Although ",
        "the default values for both bait size  (120 bases) nd offsets (80 bases) are suitable for most applications, these values can ",
        "be customized. Offsets represent the distance between sequential baits on a contiguous stretch of target DNA sequence. </p>",
        "<p>The tool will also output a pooled set of 55,000 (default) oligonucleotides representing all of the baits redundantly. ",
        "This redundancy achieves a uniform concentration of oligonucleotides for synthesis by a vendor as well as equal numbers",
        "of each bait to prevent bias during the hybrid selection reaction. </p>",
        "<h4>Usage example:</h4>",
        "<pre>",
        "java -jar picard.jar BaitDesigner \\<br /> ",
        "     TARGET=targets.interval_list \\<br /> ",
        "     DESIGN_NAME=new_baits \\<br /> ",
        "     R=reference_sequence.fasta ",
        "</pre> ",
        "<hr />",
    );

    pub fn requiresReference() -> bool {
        true
    }

    /// Takes a target name and a bait index and creates a uniform bait name.
    fn makeBaitName(&self, target_name: Option<&str>, bait_index: i32, total_baits: i32) -> String {
        let total = format_integer(total_baits);
        let bait = format_integer(bait_index);
        // Pad out the bait number to match the longest one for this target
        let padding = "0".repeat(total.len().saturating_sub(bait.len()));
        format!("{}_bait#{padding}{bait}", target_name.unwrap_or("null"))
    }

    /// Returns the total of soft or hard masked bases in the interval of bases.
    pub fn getMaskedBaseCount(bases: &[u8], from: i32, until: i32) -> NativeResult<i32> {
        if from >= until {
            return Ok(0);
        }
        if from < 0 || until as usize > bases.len() {
            let index = if from < 0 {
                from
            } else {
                from.max(bases.len() as i32)
            };
            return Err(exceptions::error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!("Index {index} out of bounds for length {}", bases.len()),
            )
            .into());
        }
        let count = bases[from as usize..until as usize]
            .iter()
            .filter(|b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
            .count();
        Ok(count as i32)
    }

    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let valid = |primer: &str| primer.bytes().all(SequenceUtil::isValidBase);
        let mut errors = Vec::new();
        if let Some(primer) = self.LEFT_PRIMER.as_deref().filter(|p| !valid(p)) {
            errors.push(format!(
                "Left primer {primer} is not a valid primer sequence."
            ));
        }
        if let Some(primer) = self.RIGHT_PRIMER.as_deref().filter(|p| !valid(p)) {
            errors.push(format!(
                "Right primer {primer} is not a valid primer sequence."
            ));
        }
        (!errors.is_empty()).then_some(errors)
    }

    fn estimateBaits(&self, start: i32, end: i32) -> i32 {
        let length = end.wrapping_sub(start).wrapping_add(1);
        // The original rounds up before the division, which has no effect on whole numbers.
        // The cast then truncates the quotient towards zero.
        let quotient = f64::from(length.wrapping_sub(self.BAIT_SIZE)) / f64::from(self.BAIT_OFFSET);
        self.MINIMUM_BAITS_PER_TARGET
            .max((quotient as i32).wrapping_add(1))
    }

    pub fn doWork(&mut self) -> NativeResult<i32> {
        let log = crate::helpers::lifecycle::log(CLASS);

        // Input parameter munging and checking
        let output_directory = match &self.OUTPUT_DIRECTORY {
            Some(directory) => file_name(directory),
            None => file_name(
                self.DESIGN_NAME
                    .as_deref()
                    .ok_or("java.lang.NullPointerException")?,
            ),
        };
        self.OUTPUT_DIRECTORY = Some(output_directory.clone());
        IOUtil::assertFileIsReadableNullable(self.TARGETS.as_deref().map(Path::new))?;
        IOUtil::assertFileIsReadableNullable(self.REFERENCE_SEQUENCE.as_deref().map(Path::new))?;
        let targets_file = Path::new(self.TARGETS.as_deref().unwrap_or_default());
        let reference_file = Path::new(self.REFERENCE_SEQUENCE.as_deref().unwrap_or_default());

        // The empty path names the working directory.
        let directory = Path::new(if output_directory.is_empty() {
            "."
        } else {
            &output_directory
        });
        if !directory.exists() {
            // As with File.mkdirs, the next check reports any failure.
            let _ = std::fs::create_dir_all(directory);
        }
        IOUtil::assertDirectoryIsWritable(directory)?;

        // Load up the targets and the reference
        let original_targets = IntervalList::fromFile(targets_file)?;
        let mut padded = IntervalList::new(original_targets.getHeader().tryClone()?);
        // Apply padding
        for i in original_targets.getIntervals() {
            let length = padded
                .getHeader()
                .getSequence(i.getContig())
                .ok_or_else(|| format!("Cannot add interval {i}, contig not in header"))?
                .getSequenceLength();
            padded.add(Interval::withStrandAndName(
                i.getContig(),
                i.getStart().wrapping_sub(self.PADDING).max(1),
                i.getEnd().wrapping_add(self.PADDING).min(length),
                i.isNegativeStrand(),
                i.getName(),
            ))?;
        }
        log.infoLazy(|| format!("Starting with {} targets.", padded.size()));
        // Picard calls uniqued() and discards its result, so the targets stay as they are.
        log.infoLazy(|| format!("After uniquing {} targets remain.", padded.size()));

        let targets = if self.MERGE_NEARBY_TARGETS {
            let mut iterator = padded.iterator();
            let mut previous = iterator
                .next()
                .ok_or("java.util.NoSuchElementException")?
                .clone();
            let mut targets = IntervalList::new(padded.getHeader().tryClone()?);
            for next in iterator {
                if previous.getContig() == next.getContig()
                    && self
                        .estimateBaits(previous.getStart(), previous.getEnd())
                        .wrapping_add(self.estimateBaits(next.getStart(), next.getEnd()))
                        >= self.estimateBaits(previous.getStart(), next.getEnd())
                {
                    previous = Interval::withStrandAndName(
                        previous.getContig(),
                        previous.getStart(),
                        previous.getEnd().max(next.getEnd()),
                        previous.isNegativeStrand(),
                        previous.getName(),
                    );
                } else {
                    targets.add(std::mem::replace(&mut previous, next.clone()))?;
                }
            }
            targets.add(previous)?;
            log.infoLazy(|| {
                format!(
                    "After collapsing nearby targets {} targets remain.",
                    targets.size()
                )
            });
            targets
        } else {
            padded
        };

        let mut reference_walker = ReferenceSequenceFileWalker::fromFile(reference_file)?;
        // Check that the reference and the target list have matching headers
        SequenceDictionaryUtils::assertSequenceDictionariesEqual(
            reference_walker.getSequenceDictionary()?,
            &absolute(reference_file)?,
            Some(targets.getHeader().getSequenceDictionary()),
            &absolute(targets_file)?,
        )?;

        // Design the baits!
        let mut discarded_baits = 0;
        let mut baits = Vec::new();
        for target in targets.iterator() {
            let sequence_index = targets.getHeader().getSequenceIndex(target.getContig());
            let reference = reference_walker.get(sequence_index)?;
            let strategy = self.DESIGN_STRATEGY.ok_or_else(null_strategy)?;
            for bait in strategy.design(self, target, reference)? {
                if bait.interval.length() != self.BAIT_SIZE {
                    return Err(exceptions::picard_error(format!(
                        "Bait designed at wrong length: {}",
                        bait.toString()
                    ))
                    .into());
                }
                if bait.getMaskedBaseCount()? <= self.REPEAT_TOLERANCE {
                    for _ in bait
                        .getBases()
                        .iter()
                        .filter(|&&b| !SequenceUtil::isValidBase(b))
                    {
                        log.warnLazy(|| {
                            format!("Bait contains non-synthesizable bases: {}", bait.toString())
                        });
                    }
                    baits.push(bait);
                } else {
                    log.debugLazy(|| format!("Discarding bait: {}", bait.toString()));
                    discarded_baits += 1;
                }
            }
        }
        // The Java list holds the baits themselves. Here it holds their coordinates and names.
        let mut bait_list = IntervalList::new(targets.getHeader().tryClone()?);
        bait_list.addall(baits.iter().map(|bait| bait.interval.clone()))?;

        self.calculateStatistics(&targets, &bait_list)?;
        log.infoLazy(|| {
            format!(
                "Designed and kept {} baits, discarded {discarded_baits}",
                baits.len()
            )
        });

        // Write out some files!
        let design_name = self.DESIGN_NAME.as_deref().unwrap_or("null");
        let output =
            |suffix: &str| child_file(&output_directory, &format!("{design_name}{suffix}"));
        original_targets.write(output(".targets.interval_list"))?;
        bait_list.write(output(".baits.interval_list"))?;
        self.writeParametersFile(&output(".design_parameters.txt"))?;
        self.writeDesignFastaFile(&output(".design.fasta"), &baits)?;
        if self.POOL_SIZE > 0 {
            self.writePoolFiles(&output_directory, design_name, &baits)?;
        }
        Ok(0)
    }

    /// Calculates a few statistics about the bait design that can then be output.
    fn calculateStatistics(
        &mut self,
        targets: &IntervalList,
        baits: &IntervalList,
    ) -> NativeResult<()> {
        self.TARGET_TERRITORY = targets.getUniqueBaseCount()? as i32;
        self.TARGET_COUNT = targets.size();
        self.BAIT_TERRITORY = baits.getUniqueBaseCount()? as i32;
        self.BAIT_COUNT = baits.size();
        self.DESIGN_EFFICIENCY = f64::from(self.TARGET_TERRITORY) / f64::from(self.BAIT_TERRITORY);

        // Figure out the intersection between all targets and all baits. Picard collects the
        // intersections in a list and discards the result of uniqued(), so that bases below
        // several baits count several times.
        let detector = OverlapDetector::create(baits.getIntervals())?;
        let mut intersection = 0i64;
        for target in targets {
            let overlaps = detector.getOverlaps(target);
            if overlaps.is_empty() {
                self.ZERO_BAIT_TARGETS += 1;
            }
            for i in &overlaps {
                intersection += i64::from(target.getIntersectionLength(i)?);
            }
        }
        self.BAIT_TARGET_TERRITORY_INTERSECTION = intersection as i32;
        Ok(())
    }

    /// Writes out all the parameter values that were used in the design. The original finds them
    /// by reflection: every field that is not private and has an upper case name, in declaration order.
    fn writeParametersFile(&self, file: &str) -> NativeResult<()> {
        let text = |value: &dyn fmt::Display| Some(value.to_string());
        let fields = [
            ("USAGE_SUMMARY", text(&Self::USAGE_SUMMARY)),
            ("USAGE_DETAILS", text(&Self::USAGE_DETAILS)),
            ("TARGETS", self.TARGETS.as_deref().map(file_name)),
            ("DESIGN_NAME", self.DESIGN_NAME.clone()),
            ("LEFT_PRIMER", self.LEFT_PRIMER.clone()),
            ("RIGHT_PRIMER", self.RIGHT_PRIMER.clone()),
            (
                "DESIGN_STRATEGY",
                self.DESIGN_STRATEGY.map(|s| s.to_string()),
            ),
            ("BAIT_SIZE", text(&self.BAIT_SIZE)),
            (
                "MINIMUM_BAITS_PER_TARGET",
                text(&self.MINIMUM_BAITS_PER_TARGET),
            ),
            ("BAIT_OFFSET", text(&self.BAIT_OFFSET)),
            ("PADDING", text(&self.PADDING)),
            ("REPEAT_TOLERANCE", text(&self.REPEAT_TOLERANCE)),
            ("POOL_SIZE", text(&self.POOL_SIZE)),
            ("FILL_POOLS", text(&self.FILL_POOLS)),
            (
                "DESIGN_ON_TARGET_STRAND",
                text(&self.DESIGN_ON_TARGET_STRAND),
            ),
            ("MERGE_NEARBY_TARGETS", text(&self.MERGE_NEARBY_TARGETS)),
            ("OUTPUT_AGILENT_FILES", text(&self.OUTPUT_AGILENT_FILES)),
            ("OUTPUT_DIRECTORY", self.OUTPUT_DIRECTORY.clone()),
            ("TARGET_TERRITORY", text(&self.TARGET_TERRITORY)),
            ("TARGET_COUNT", text(&self.TARGET_COUNT)),
            ("BAIT_TERRITORY", text(&self.BAIT_TERRITORY)),
            ("BAIT_COUNT", text(&self.BAIT_COUNT)),
            (
                "BAIT_TARGET_TERRITORY_INTERSECTION",
                text(&self.BAIT_TARGET_TERRITORY_INTERSECTION),
            ),
            ("ZERO_BAIT_TARGETS", text(&self.ZERO_BAIT_TARGETS)),
            (
                "DESIGN_EFFICIENCY",
                Some(double::toString(self.DESIGN_EFFICIENCY)),
            ),
        ];
        let write = || -> NativeResult<()> {
            let mut out = IOUtil::openFileForBufferedWriting(file)?;
            for (name, value) in &fields {
                if let Some(value) = value {
                    writeln!(out, "{name}={value}")?;
                }
            }
            out.flush()?;
            Ok(())
        };
        write().map_err(|e| format!("Error writing out parameters file.: {e}").into())
    }

    fn writeDesignFastaFile(&self, file: &str, baits: &[Bait]) -> NativeResult<()> {
        let mut out = IOUtil::openFileForBufferedWriting(file)?;
        for i in baits {
            self.writeBaitFasta(&mut out, i, false)?;
        }
        // CloserUtil.close ignores a failure of this last write.
        let _ = out.flush();
        Ok(())
    }

    /// Writes a Bait out in fasta format to an output writer.
    fn writeBaitFasta(
        &self,
        out: &mut BufWriter<IOUtilOutput>,
        bait: &Bait,
        rc: bool,
    ) -> NativeResult<()> {
        let name = bait.interval.getName().unwrap_or("null");
        let sequence = self.getBaitSequence(bait, rc);
        writeln!(out, ">{name}\n{sequence}")
            .map_err(|e| format!("Error writing out bait information.: {e}").into())
    }

    /// Gets the bait sequence, with primers, as a String, RC'd as appropriate.
    fn getBaitSequence(&self, bait: &Bait, rc: bool) -> String {
        let sequence = format!(
            "{}{}{}",
            self.LEFT_PRIMER.as_deref().unwrap_or(""),
            StringUtil::bytesToString(bait.getBases()),
            self.RIGHT_PRIMER.as_deref().unwrap_or("")
        );
        if rc {
            SequenceUtil::reverseComplement(&sequence)
        } else {
            sequence
        }
    }

    /// Writes out fasta files for each pool and also agilent format files if requested.
    fn writePoolFiles(&self, dir: &str, basename: &str, baits: &[Bait]) -> NativeResult<()> {
        let copies = if self.FILL_POOLS && (baits.len() as i32) < self.POOL_SIZE {
            (f64::from(self.POOL_SIZE) / baits.len() as f64).floor() as i32
        } else {
            1
        };
        let design_name = self.DESIGN_NAME.as_deref().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                r#"Cannot invoke "String.length()" because "this.DESIGN_NAME" is null"#,
            )
        })?;
        // prefix for 15 digit bait id
        let prefix = encoded(&JStr::from_units(
            design_name.encode_utf16().take(8).collect(),
        ));
        // Java makes 2^31 - 1 passes over an empty list of baits. None of them opens a file.
        if baits.is_empty() {
            return Ok(());
        }

        let write = || -> NativeResult<()> {
            let mut written = 0i32;
            let mut next_pool = 0;
            let mut files: Option<(BufWriter<IOUtilOutput>, Option<BufWriter<IOUtilOutput>>)> =
                None;
            for i in 0..copies {
                let rc = i % 2 == 1;
                for (bait_id, bait) in (1..).zip(baits) {
                    if written % self.POOL_SIZE == 0 {
                        if let Some((mut out, agilent_out)) = files.take() {
                            out.flush()?;
                            if let Some(mut agilent_out) = agilent_out {
                                agilent_out.flush()?;
                            }
                        }
                        let filename = format!("{basename}.pool{next_pool}.design.");
                        next_pool += 1;
                        let open = |extension: &str| {
                            IOUtil::openFileForBufferedWriting(child_file(
                                dir,
                                &format!("{filename}{extension}"),
                            ))
                        };
                        let out = open("fasta")?;
                        let agilent_out =
                            self.OUTPUT_AGILENT_FILES.then(|| open("txt")).transpose()?;
                        files = Some((out, agilent_out));
                    }
                    written = written.wrapping_add(1);

                    if let Some((out, agilent_out)) = &mut files {
                        self.writeBaitFasta(out, bait, rc)?;
                        if let Some(agilent_out) = agilent_out {
                            let sequence = self.getBaitSequence(bait, rc).to_uppercase();
                            writeln!(agilent_out, "{prefix}_{bait_id:06}\t{sequence}")?;
                        }
                    }
                }
            }
            // Dropping the last files writes the rest and, as CloserUtil.close, ignores a failure.
            Ok(())
        };
        write().map_err(|e| format!("Error while writing pool files.: {e}").into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const CONTIG: Option<&str> = Some("chr1");

    fn starts(designer: &BaitDesigner, start: i32, end: i32, reference: &str) -> Vec<i32> {
        let target = Interval::withStrandAndName(CONTIG, start, end, false, Some("t"));
        let reference = ReferenceSequence::new("chr1", 0, reference);
        let strategy = designer.DESIGN_STRATEGY.unwrap();
        let baits = strategy.design(designer, &target, &reference).unwrap();
        baits.iter().map(|b| b.interval.getStart()).collect()
    }

    fn designer(strategy: DesignStrategy) -> BaitDesigner {
        BaitDesigner {
            DESIGN_STRATEGY: Some(strategy),
            BAIT_SIZE: 10,
            BAIT_OFFSET: 8,
            REPEAT_TOLERANCE: 2,
            ..Default::default()
        }
    }

    #[test]
    fn bait_numbers_are_grouped_and_padded_to_the_width_of_the_total() {
        for (value, text) in [
            (0, "0"),
            (999, "999"),
            (1000, "1,000"),
            (1234567, "1,234,567"),
            (i32::MIN, "-2,147,483,648"),
        ] {
            assert_eq!(format_integer(value), text);
        }
        let d = BaitDesigner::default();
        assert_eq!(d.makeBaitName(Some("t"), 7, 12), "t_bait#07");
        assert_eq!(d.makeBaitName(None, 1, 1539), "null_bait#00001");
    }

    // The expected starts in this test and the next are those of Picard 3.5.0.
    #[test]
    fn strategies_place_baits_as_described() {
        let reference = "ACGT".repeat(25);
        let centered = designer(DesignStrategy::CenteredConstrained);
        // 11 / 8 rounds up to two steps of 5.5 bases. Math.round rounds halves up.
        assert_eq!(starts(&centered, 21, 41, &reference), [21, 27, 32]);
        assert_eq!(starts(&centered, 21, 24, &reference), [18]);
        let fixed = designer(DesignStrategy::FixedOffset);
        assert_eq!(starts(&fixed, 21, 24, &reference), [14, 22]);
        // The widened target is cut at the end of the contig and the second bait does not fit.
        assert_eq!(starts(&fixed, 96, 100, &reference), [87]);
        let simple = designer(DesignStrategy::Simple);
        assert_eq!(starts(&simple, 21, 41, &reference), [21, 29, 37]);
        assert_eq!(starts(&simple, 85, 100, &reference), [85]);
    }

    #[test]
    fn masked_baits_move_to_the_nearest_start_within_the_tolerance() {
        let mut reference = "ACGT".repeat(25).into_bytes();
        reference[25..29].make_ascii_lowercase();
        let reference = String::from_utf8(reference).unwrap();
        let fixed = designer(DesignStrategy::FixedOffset);
        assert_eq!(starts(&fixed, 16, 33, &reference), [16, 28]);
        // Both baits exceed the tolerance. One moves backwards and the other forwards.
        assert_eq!(starts(&fixed, 19, 36, &reference), [18, 28]);
    }

    #[test]
    fn baits_beyond_the_contig_fail_like_java_arrays() {
        let reference = ReferenceSequence::new("chr1", 0, "ACGTACGTAC");
        let bait = |start, end| {
            let mut bait = Bait::new(CONTIG, start, end, false, "b");
            bait.addBases(&reference, false).map(|()| bait.bases)
        };
        assert_eq!(bait(2, 4).unwrap(), b"CGT");
        for (start, end, message) in [
            (
                -1,
                3,
                "arraycopy: source index -2 out of bounds for byte[10]",
            ),
            (
                8,
                12,
                "arraycopy: last source index 12 out of bounds for byte[10]",
            ),
            (8, 5, "NegativeArraySizeException: -2"),
        ] {
            let error = bait(start, end).unwrap_err().to_string();
            assert!(error.ends_with(message), "{error}");
        }
    }

    #[test]
    fn child_files_stay_below_the_directory() {
        assert_eq!(child_file("a", "b/c"), "a/b/c");
        assert_eq!(child_file("a", "/b"), "a/b");
        assert_eq!(child_file("/", "b"), "/b");
        assert_eq!(child_file("", "b"), "/b");
    }
}
