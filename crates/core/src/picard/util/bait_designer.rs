//! Port of `picard/util/BaitDesigner.java` (owner: T06).
use crate::helpers::{
    hts_intervals::{io_exception, log, unmapped, write_intervals},
    hts_records::{self as hts, field, file},
    hts_records2::{flag, sam_error},
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    picard_exception::picard_exception_from,
};
use ruhtsjdk::htsjdk::samtools::{
    reference::ReferenceSequenceFileWalker,
    util::{Interval, IntervalList, OverlapDetector, SequenceUtil},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    arguments::{self, Target},
    bytes,
    functions::integer_text,
    runtime::{self, Level},
};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

mod native {
    //! Native BaitDesigner entry point. The layout strategies are shared with
    //! the retained migration adapter; no transport or JVM is used by this path.
    use super::{Bait, BaitDesigner, Design, Position};
    use crate::picard::cmdline::command_line_program::{NativeResult, native_double_text};
    use ruhtsjdk::htsjdk::{
        io::{HtsPath, IOPath},
        samtools::{
            reference::ReferenceSequenceFileWalker,
            util::{IOUtil, Interval, IntervalList, SequenceUtil},
        },
    };
    use std::{
        fs::{self, File},
        io::{BufWriter, Write},
        path::Path,
    };

    // Text constants from pinned picard/util/BaitDesigner.java (MIT).
    const USAGE_SUMMARY: &str = "Designs oligonucleotide baits for hybrid selection reactions.";
    const USAGE_DETAILS: &str = "<p>This tool is used to design custom bait sets for hybrid selection experiments. The following files are input into BaitDesigner: a (TARGET) interval list indicating the sequences of interest, e.g. exons with their respective coordinates, a reference sequence, and a unique identifier string (DESIGN_NAME). </p><p>The tool will output interval_list files of both bait and target sequences as well as the actual bait sequences in FastA format. At least two baits are output for each target sequence, with greater numbers for larger intervals. Although the default values for both bait size  (120 bases) nd offsets (80 bases) are suitable for most applications, these values can be customized. Offsets represent the distance between sequential baits on a contiguous stretch of target DNA sequence. </p><p>The tool will also output a pooled set of 55,000 (default) oligonucleotides representing all of the baits redundantly. This redundancy achieves a uniform concentration of oligonucleotides for synthesis by a vendor as well as equal numbersof each bait to prevent bias during the hybrid selection reaction. </p><h4>Usage example:</h4><pre>java -jar picard.jar BaitDesigner \\<br />      TARGET=targets.interval_list \\<br />      DESIGN_NAME=new_baits \\<br />      R=reference_sequence.fasta </pre> <hr />";

    #[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
    pub enum DesignStrategy {
        CenteredConstrained,
        #[default]
        FixedOffset,
        Simple,
    }
    impl DesignStrategy {
        pub fn parse(value: &str) -> Result<Self, String> {
            match value {
                "CenteredConstrained" => Ok(Self::CenteredConstrained),
                "FixedOffset" => Ok(Self::FixedOffset),
                "Simple" => Ok(Self::Simple),
                _ => Err(format!(
                    "'{value}' is not a valid value for DesignStrategy."
                )),
            }
        }
        pub fn name(self) -> &'static str {
            match self {
                Self::CenteredConstrained => "CenteredConstrained",
                Self::FixedOffset => "FixedOffset",
                Self::Simple => "Simple",
            }
        }
    }

    /// Values from the fixed Picard BaitDesigner command, independent of CLI syntax.
    pub struct BaitDesignerOptions {
        pub targets: String,
        pub reference: String,
        pub design_name: Option<String>,
        pub output_directory: Option<String>,
        pub left_primer: Option<String>,
        pub right_primer: Option<String>,
        pub strategy: DesignStrategy,
        pub bait_size: i32,
        pub minimum_baits: i32,
        pub bait_offset: i32,
        pub padding: i32,
        pub repeat_tolerance: i32,
        pub pool_size: i32,
        pub fill_pools: bool,
        pub design_on_target_strand: bool,
        pub merge_nearby_targets: bool,
        pub output_agilent_files: bool,
    }
    impl Default for BaitDesignerOptions {
        fn default() -> Self {
            Self {
                targets: String::new(),
                reference: String::new(),
                design_name: None,
                output_directory: None,
                left_primer: Some("ATCGCACCAGCGTGT".into()),
                right_primer: Some("CACTGCGGCTCCTCA".into()),
                strategy: DesignStrategy::FixedOffset,
                bait_size: 120,
                minimum_baits: 2,
                bait_offset: 80,
                padding: 0,
                repeat_tolerance: 50,
                pool_size: 55000,
                fill_pools: true,
                design_on_target_strand: false,
                merge_nearby_targets: true,
                output_agilent_files: true,
            }
        }
    }

    impl BaitDesignerOptions {
        /// Picard permits null and empty primers, but not ambiguous bases.
        pub fn custom_command_line_validation(&self) -> Option<Vec<String>> {
            let mut errors = Vec::new();
            for (side, primer) in [("Left", &self.left_primer), ("Right", &self.right_primer)] {
                if let Some(primer) = primer {
                    if !primer
                        .bytes()
                        .all(|b| matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't'))
                    {
                        errors.push(format!(
                            "{side} primer {primer} is not a valid primer sequence."
                        ));
                    }
                }
            }
            (!errors.is_empty()).then_some(errors)
        }
        fn design(&self, directory: &str) -> Design {
            Design {
                size: self.bait_size,
                offset: self.bait_offset,
                min: self.minimum_baits,
                repeat: self.repeat_tolerance,
                pool: self.pool_size,
                merge: self.merge_nearby_targets,
                strand: self.design_on_target_strand,
                strategy: self.strategy,
                fill: self.fill_pools,
                agilent: self.output_agilent_files,
                name: self.design_name.as_deref().unwrap_or("null").to_owned(),
                base: Path::new(directory)
                    .join(self.design_name.as_deref().unwrap_or("null"))
                    .to_string_lossy()
                    .into_owned(),
                left: self.left_primer.clone().unwrap_or_default(),
                right: self.right_primer.clone().unwrap_or_default(),
            }
        }
    }

    // NumberFormat.getIntegerInstance() uses grouped decimal labels. Padding is
    // based on the formatted total, so the comma is significant at 1,000 baits.
    fn integer_label(value: i32) -> String {
        let digits = value.to_string();
        let mut text = String::new();
        for (i, ch) in digits.chars().enumerate() {
            if i > 0 && (digits.len() - i) % 3 == 0 {
                text.push(',');
            }
            text.push(ch);
        }
        text
    }
    fn bait_name(target: Option<&str>, index: i32, count: i32) -> String {
        let index = integer_label(index);
        let padding = "0".repeat(integer_label(count).len().saturating_sub(index.len()));
        format!("{}_bait#{padding}{index}", target.unwrap_or("null"))
    }

    // Picard truncates the name to eight UTF-16 code units. If that splits a
    // surrogate pair, its UTF-8 writer replaces the unpaired unit with ASCII '?'.
    fn pool_prefix(name: &str) -> String {
        char::decode_utf16(name.encode_utf16().take(8))
            .map(|character| character.unwrap_or('?'))
            .collect()
    }

    impl Design {
        fn native_baits(
            &self,
            walker: &mut ReferenceSequenceFileWalker<'_>,
            targets: &IntervalList,
        ) -> NativeResult<(Vec<Bait>, i32)> {
            let mut result = Vec::new();
            let mut discarded = 0;
            for target in targets.iterator() {
                let sequence = walker
                    .get(targets.getHeader().getSequenceIndex(target.getContig()))?
                    .getBases();
                for Position {
                    start,
                    index,
                    count,
                } in self.positions(target, sequence)
                {
                    let end = start
                        .checked_add(self.size - 1)
                        .ok_or("Bait coordinate overflow")?;
                    let bases = usize::try_from(start - 1).ok()
                    .zip(usize::try_from(end).ok())
                    .and_then(|(from, until)| sequence.get(from..until))
                    .ok_or_else(|| format!("java.lang.ArrayIndexOutOfBoundsException: Bait interval {start}-{end} is outside reference of length {}", sequence.len()))?;
                    let mut bases = bases.to_vec();
                    if self.strand && target.isNegativeStrand() {
                        SequenceUtil::reverseComplementInPlace(&mut bases);
                    }
                    if super::masked(&bases) > self.repeat {
                        discarded += 1;
                        continue;
                    }
                    let name = bait_name(target.getName(), index, count);
                    let bases = String::from_utf8(bases)?;
                    for _ in bases
                        .bytes()
                        .filter(|b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
                    {
                        eprintln!(
                            "WARNING\tBaitDesigner\tBait contains non-synthesizable bases: Bait{{name={name}, bases={bases}}}"
                        );
                    }
                    result.push(Bait {
                        interval: Interval::withStrandAndName(
                            target.getContig(),
                            start,
                            end,
                            target.isNegativeStrand(),
                            Some(&name),
                        ),
                        sequence: format!("{}{bases}{}", self.left, self.right),
                    });
                }
            }
            Ok((result, discarded))
        }
        fn native_pools(&self, baits: &[Bait]) -> NativeResult<()> {
            if self.pool <= 0 || baits.is_empty() {
                return Ok(());
            }
            let copies = if self.fill && baits.len() < self.pool as usize {
                self.pool as usize / baits.len()
            } else {
                1
            };
            let prefix = pool_prefix(&self.name);
            let mut written = 0usize;
            let mut files: Option<(BufWriter<File>, Option<BufWriter<File>>)> = None;
            for copy in 0..copies {
                for (id, bait) in baits.iter().enumerate() {
                    if written % self.pool as usize == 0 {
                        if let Some((mut fasta, txt)) = files.take() {
                            fasta.flush()?;
                            if let Some(mut txt) = txt {
                                txt.flush()?;
                            }
                        }
                        let base =
                            format!("{}.pool{}.design", self.base, written / self.pool as usize);
                        files = Some((
                            BufWriter::new(File::create(format!("{base}.fasta"))?),
                            self.agilent
                                .then(|| File::create(format!("{base}.txt")).map(BufWriter::new))
                                .transpose()?,
                        ));
                    }
                    written += 1;
                    let sequence = if copy % 2 == 1 {
                        SequenceUtil::reverseComplement(&bait.sequence)
                    } else {
                        bait.sequence.clone()
                    };
                    let (fasta, agilent) = files.as_mut().ok_or("Missing pool output")?;
                    writeln!(
                        fasta,
                        ">{}\n{sequence}",
                        bait.interval.getName().unwrap_or("null")
                    )?;
                    if let Some(out) = agilent {
                        writeln!(out, "{prefix}_{:06}\t{}", id + 1, sequence.to_uppercase())?;
                    }
                }
            }
            // CloserUtil.close in the original ignores the final close exception.
            drop(files);
            Ok(())
        }
    }

    fn write_parameters(
        path: &str,
        args: &BaitDesignerOptions,
        directory: &str,
        targets: &IntervalList,
        baits: &IntervalList,
    ) -> NativeResult<()> {
        let stats = super::statistics(targets, baits).map_err(|e| format!("{e:?}"))?;
        let mut out = BufWriter::new(File::create(path)?);
        writeln!(
            out,
            "USAGE_SUMMARY={USAGE_SUMMARY}\nUSAGE_DETAILS={USAGE_DETAILS}"
        )?;
        writeln!(out, "TARGETS={}", args.targets)?;
        if let Some(name) = &args.design_name {
            writeln!(out, "DESIGN_NAME={name}")?;
        }
        if let Some(primer) = &args.left_primer {
            writeln!(out, "LEFT_PRIMER={primer}")?;
        }
        if let Some(primer) = &args.right_primer {
            writeln!(out, "RIGHT_PRIMER={primer}")?;
        }
        writeln!(out, "DESIGN_STRATEGY={}", args.strategy.name())?;
        for (name, value) in [
            ("BAIT_SIZE", args.bait_size),
            ("MINIMUM_BAITS_PER_TARGET", args.minimum_baits),
            ("BAIT_OFFSET", args.bait_offset),
            ("PADDING", args.padding),
            ("REPEAT_TOLERANCE", args.repeat_tolerance),
            ("POOL_SIZE", args.pool_size),
        ] {
            writeln!(out, "{name}={value}")?;
        }
        for (name, value) in [
            ("FILL_POOLS", args.fill_pools),
            ("DESIGN_ON_TARGET_STRAND", args.design_on_target_strand),
            ("MERGE_NEARBY_TARGETS", args.merge_nearby_targets),
            ("OUTPUT_AGILENT_FILES", args.output_agilent_files),
        ] {
            writeln!(out, "{name}={value}")?;
        }
        writeln!(out, "OUTPUT_DIRECTORY={directory}")?;
        for (name, value) in [
            ("TARGET_TERRITORY", stats.target),
            ("TARGET_COUNT", targets.size()),
            ("BAIT_TERRITORY", stats.territory),
            ("BAIT_COUNT", baits.size()),
            ("BAIT_TARGET_TERRITORY_INTERSECTION", stats.intersection),
            ("ZERO_BAIT_TARGETS", stats.zero),
        ] {
            writeln!(out, "{name}={value}")?;
        }
        writeln!(
            out,
            "DESIGN_EFFICIENCY={}",
            native_double_text(stats.target as f64 / stats.territory as f64)
        )?;
        out.flush()?;
        Ok(())
    }

    impl BaitDesigner {
        pub const DEFAULTS: &'static [(&'static str, &'static str)] = &[
            ("LEFT_PRIMER", "ATCGCACCAGCGTGT"),
            ("RIGHT_PRIMER", "CACTGCGGCTCCTCA"),
            ("DESIGN_STRATEGY", "FixedOffset"),
            ("BAIT_SIZE", "120"),
            ("MINIMUM_BAITS_PER_TARGET", "2"),
            ("BAIT_OFFSET", "80"),
            ("PADDING", "0"),
            ("REPEAT_TOLERANCE", "50"),
            ("POOL_SIZE", "55000"),
            ("FILL_POOLS", "true"),
            ("DESIGN_ON_TARGET_STRAND", "false"),
            ("MERGE_NEARBY_TARGETS", "true"),
            ("OUTPUT_AGILENT_FILES", "true"),
        ];
        #[allow(non_snake_case)]
        pub fn doWork(args: &BaitDesignerOptions) -> NativeResult<i32> {
            let directory = args
                .output_directory
                .as_deref()
                .or(args.design_name.as_deref())
                .ok_or("java.lang.NullPointerException")?;
            let reference = HtsPath::new(&args.reference)?;
            let reference = reference.toPath()?;
            IOUtil::assertFileIsReadable(&args.targets)?;
            IOUtil::assertFileIsReadable(reference)?;
            if !Path::new(directory).exists() {
                let _ = fs::create_dir_all(directory);
            }
            IOUtil::assertDirectoryIsWritable(directory)?;
            // Invalid spacing must fail rather than creating an unbounded iterator.
            if args.bait_size <= 0 || args.bait_offset <= 0 {
                return Err("BAIT_SIZE and BAIT_OFFSET must be greater than zero".into());
            }
            let original = IntervalList::fromFile(&args.targets)?;
            let mut padded = IntervalList::new(original.getHeader().tryClone()?);
            for target in original.iterator() {
                let sequence = original
                    .getHeader()
                    .getSequenceDictionary()
                    .getSequence(target.getContig())
                    .ok_or("Target contig absent from dictionary")?;
                padded.add(Interval::withStrandAndName(
                    target.getContig(),
                    target.getStart().wrapping_sub(args.padding).max(1),
                    target
                        .getEnd()
                        .wrapping_add(args.padding)
                        .min(sequence.getSequenceLength()),
                    target.isNegativeStrand(),
                    target.getName(),
                ))?;
            }
            eprintln!(
                "INFO\tBaitDesigner\tStarting with {} targets.",
                padded.size()
            );
            // Both original calls discard the returned uniqued list; do not mutate
            // the targets or collapse the intersection sum into a union here.
            let _ = padded.uniqued()?;
            eprintln!(
                "INFO\tBaitDesigner\tAfter uniquing {} targets remain.",
                padded.size()
            );
            let design = args.design(directory);
            if args.merge_nearby_targets && padded.size() == 0 {
                return Err("java.util.NoSuchElementException".into());
            }
            let mut targets = IntervalList::new(original.getHeader().tryClone()?);
            for target in design.targets(&padded).map_err(|e| format!("{e:?}"))? {
                targets.add(target)?;
            }
            if args.merge_nearby_targets {
                eprintln!(
                    "INFO\tBaitDesigner\tAfter collapsing nearby targets {} targets remain.",
                    targets.size()
                );
            }
            let mut walker = ReferenceSequenceFileWalker::fromFile(reference)?;
            if let Err(error) = SequenceUtil::assertSequenceDictionariesEqual(
                walker.getSequenceDictionary(),
                targets.getHeader().getSequenceDictionary(),
            ) {
                return Err(format!("picard.PicardException: Sequence dictionary for ({}) does not match sequence dictionary for ({})\nCaused by: {}: {}",
                std::path::absolute(reference)?.display(), std::path::absolute(&args.targets)?.display(), error.className(), error.getMessage()).into());
            }
            let (baits, discarded) = design.native_baits(&mut walker, &targets)?;
            let mut list = IntervalList::new(targets.getHeader().tryClone()?);
            for bait in &baits {
                list.add(bait.interval.clone())?;
            }
            eprintln!(
                "INFO\tBaitDesigner\tDesigned and kept {} baits, discarded {discarded}",
                baits.len()
            );
            original.write(format!("{}.targets.interval_list", design.base))?;
            list.write(format!("{}.baits.interval_list", design.base))?;
            write_parameters(
                &format!("{}.design_parameters.txt", design.base),
                args,
                directory,
                &targets,
                &list,
            )
            .map_err(|e| format!("Error writing out parameters file.\n{e}"))?;
            let mut fasta = BufWriter::new(File::create(format!("{}.design.fasta", design.base))?);
            for bait in &baits {
                writeln!(
                    fasta,
                    ">{}\n{}",
                    bait.interval.getName().unwrap_or("null"),
                    bait.sequence
                )?;
            }
            drop(fasta);
            if args.pool_size > 0 && args.design_name.is_none() {
                return Err("java.lang.NullPointerException".into());
            }
            design
                .native_pools(&baits)
                .map_err(|e| format!("Error while writing pool files.\n{e}"))?;
            Ok(0)
        }
    }

    #[cfg(test)]
    mod tests {
        use super::*;
        fn positions(strategy: DesignStrategy, start: i32, end: i32, seq: &[u8]) -> Vec<i32> {
            let opts = BaitDesignerOptions {
                strategy,
                bait_size: 20,
                bait_offset: 13,
                ..Default::default()
            };
            opts.design(".")
                .positions(
                    &Interval::withStrandAndName("chrA", start, end, false, Some("target")),
                    seq,
                )
                .into_iter()
                .map(|p| p.start)
                .collect()
        }
        #[test]
        fn pool_prefix_uses_java_utf16_cutoff_and_encoder_replacement() {
            assert_eq!(pool_prefix("ABCDEFG😀Z"), "ABCDEFG?");
            assert_eq!(pool_prefix("ABCDEF😀Z"), "ABCDEF😀");
            assert_eq!(pool_prefix("ÅngströmZ"), "Ångström");
            assert_eq!(pool_prefix("abc"), "abc");
        }
        #[test]
        fn centered_short_equal_and_nonintegral_shift() {
            let sequence = vec![b'A'; 2500];
            assert_eq!(
                positions(DesignStrategy::CenteredConstrained, 100, 109, &sequence),
                [95]
            );
            assert_eq!(
                positions(DesignStrategy::CenteredConstrained, 200, 219, &sequence),
                [200]
            );
            assert_eq!(
                positions(DesignStrategy::CenteredConstrained, 300, 346, &sequence),
                [300, 309, 318, 327]
            );
            assert_eq!(
                positions(DesignStrategy::CenteredConstrained, 100, 153, &sequence),
                [100, 111, 123, 134]
            );
        }
        #[test]
        fn strategies_keep_distinct_minimum_and_endpoint_rules() {
            let sequence = vec![b'A'; 2500];
            assert_eq!(
                positions(DesignStrategy::FixedOffset, 100, 109, &sequence),
                [89, 102]
            );
            assert_eq!(
                positions(DesignStrategy::Simple, 100, 126, &sequence),
                [100, 113]
            );
            assert_eq!(
                positions(DesignStrategy::Simple, 2480, 2499, &sequence),
                Vec::<i32>::new()
            );
        }
        #[test]
        fn nullable_primers_and_number_format_names() {
            let mut options = BaitDesignerOptions::default();
            options.left_primer = None;
            options.right_primer = Some(String::new());
            assert_eq!(options.custom_command_line_validation(), None);
            options.left_primer = Some("AX".into());
            assert_eq!(
                options.custom_command_line_validation().unwrap(),
                ["Left primer AX is not a valid primer sequence."]
            );
            assert_eq!(bait_name(Some("target"), 1, 1000), "target_bait#00001");
            assert_eq!(bait_name(None, 1000, 1000), "null_bait#1,000");
        }
        #[test]
        fn fixed_masked_shift_and_discard_keep_attempt_indices() {
            let options = BaitDesignerOptions {
                bait_size: 20,
                bait_offset: 13,
                repeat_tolerance: 2,
                ..Default::default()
            };
            let design = options.design(".");
            let mut sequence = vec![b'A'; 2500];
            sequence[499..518].fill(b'a');
            sequence[899..905].fill(b'N');
            let soft = Interval::withStrandAndName("chrA", 495, 535, false, Some("soft"));
            let survivors = design
                .positions(&soft, &sequence)
                .into_iter()
                .filter(|p| {
                    super::super::masked(&sequence[(p.start - 1) as usize..(p.start + 19) as usize])
                        <= 2
                })
                .map(|p| (p.index, p.start))
                .collect::<Vec<_>>();
            assert_eq!(survivors, [(3, 519)]);
            let hard = Interval::withStrandAndName("chrA", 895, 910, false, Some("hard"));
            assert_eq!(
                design
                    .positions(&hard, &sequence)
                    .into_iter()
                    .map(|p| p.start)
                    .collect::<Vec<_>>(),
                [882, 904]
            );
        }
    }
}

pub use native::{BaitDesignerOptions, DesignStrategy};

const CLASS: &str = "picard.util.BaitDesigner";
#[derive(Default)]
pub struct BaitDesigner;
struct Design {
    size: i32,
    offset: i32,
    min: i32,
    repeat: i32,
    pool: i32,
    merge: bool,
    strand: bool,
    strategy: DesignStrategy,
    fill: bool,
    agilent: bool,
    name: String,
    base: String,
    left: String,
    right: String,
}
struct Bait {
    interval: Interval,
    sequence: String,
}
struct Position {
    start: i32,
    index: i32,
    count: i32,
}
fn masked(seq: &[u8]) -> i32 {
    seq.iter()
        .filter(|&&b| !matches!(b, b'A' | b'C' | b'G' | b'T'))
        .count() as i32
}
fn output<T: Transport>(ch: &mut Channel<T>, file: &str) -> Result<BufWriter<File>, Fault> {
    File::create(file)
        .map(BufWriter::new)
        .map_err(|_| bytes::failed_io_util_open(ch, &JavaString::of(file), true))
}
fn wrap<T: Transport>(ch: &mut Channel<T>, err: Fault, message: &str) -> Fault {
    match err {
        Fault::Thrown(t) => picard_exception_from(ch, &JavaString::of(message), &t),
        other => other,
    }
}
fn string<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<String, Fault> {
    match field(clp, CLASS, key)? {
        Value::Str(s) => Ok(s.to_string_lossy()),
        _ => Err(Fault::Internal(format!("missing {key}"))),
    }
}
fn number<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<i32, Fault> {
    match field(clp, CLASS, key)? {
        Value::Int(i) => Ok(i),
        _ => Err(Fault::Internal(format!("missing {key}"))),
    }
}

impl Design {
    fn targets(&self, padded: &IntervalList) -> Result<Vec<Interval>, Fault> {
        // Picard discards the return value of uniqued(). Keep input order here.
        let estimate = |start: i32, end: i32| {
            self.min
                .max((end - start + 1 - self.size) / self.offset + 1)
        };
        let mut targets: Vec<Interval> = Vec::new();
        for next in padded.iterator() {
            if self.merge
                && let Some(prev) = targets.last_mut()
                && prev.getContig() == next.getContig()
                && estimate(prev.getStart(), prev.getEnd())
                    + estimate(next.getStart(), next.getEnd())
                    >= estimate(prev.getStart(), next.getEnd())
            {
                *prev = Interval::withStrandAndName(
                    prev.getContig(),
                    prev.getStart(),
                    prev.getEnd().max(next.getEnd()),
                    prev.isNegativeStrand(),
                    prev.getName(),
                );
            } else {
                targets.push(next.clone());
            }
        }
        Ok(targets)
    }
    fn positions(&self, t: &Interval, seq: &[u8]) -> Vec<Position> {
        let length = seq.len() as i32;
        if self.strategy == DesignStrategy::CenteredConstrained {
            if t.length() <= self.size {
                return vec![Position {
                    start: t.getStart() + t.length() / 2 - self.size / 2,
                    index: 1,
                    count: 1,
                }];
            }
            let count = 1 + ((t.length() - self.size) as f64 / self.offset as f64).ceil() as i32;
            let last = t.getEnd() - self.size + 1;
            let shift = (last - t.getStart()) as f64 / (count - 1) as f64;
            return (0..count)
                .map(|i| Position {
                    start: t.getStart() + (shift * i as f64 + 0.5).floor() as i32,
                    index: i + 1,
                    count,
                })
                .collect();
        }
        if self.strategy == DesignStrategy::Simple {
            let last = t.getEnd().min(length - self.size);
            let count = 1 + (last - t.getStart()).div_euclid(self.offset);
            return (t.getStart()..last)
                .step_by(self.offset as usize)
                .enumerate()
                .map(|(i, start)| Position {
                    start,
                    index: i as i32 + 1,
                    count,
                })
                .collect();
        }
        let extra = (self.size + self.offset * (self.min - 1) - t.length()).max(0);
        let left = (t.getStart() - extra / 2).max(1);
        let right = (t.getEnd() + extra - extra / 2).min(length);
        let span = right - left + 1;
        let count = 1 + ((span - self.size) as f64 / self.offset as f64).ceil() as i32;
        let first = (left - (self.size + self.offset * (count - 1) - span) / 2).max(1);
        let mut result = Vec::new();
        let fits = |s: i32| {
            s >= 1
                && s <= length - self.size + 1
                && masked(&seq[(s - 1) as usize..(s - 1 + self.size) as usize]) <= self.repeat
        };
        for index in 1..=count {
            let mut start = first + (index - 1) * self.offset;
            if start > length - self.size + 1 {
                break;
            }
            if !fits(start) {
                for delta in 1..=self.offset * 3 / 4 {
                    if fits(start - delta) {
                        start -= delta;
                        break;
                    }
                    if fits(start + delta) {
                        start += delta;
                        break;
                    }
                }
            }
            result.push(Position {
                start,
                index,
                count,
            });
        }
        result
    }
    fn design<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        walker: &mut ReferenceSequenceFileWalker<'_>,
        targets: &IntervalList,
    ) -> Result<(Vec<Bait>, i32), Fault> {
        let mut baits = Vec::new();
        let mut discarded = 0;
        let caps = hts::order_caps(ch)?;
        // Indices restart at each target. Cache the formatted integer column.
        let mut labels = vec![String::new()];
        for t in targets.iterator() {
            let seq = walker
                .get(targets.getHeader().getSequenceIndex(t.getContig()))
                .map_err(|e| sam_error(ch, &e))?
                .getBases();
            let positions = self.positions(t, seq);
            if let Some(p) = positions.first()
                && p.count >= labels.len() as i32
            {
                let indices = (labels.len() as i32..=p.count).collect::<Vec<_>>();
                labels.extend(integer_text(ch, &caps, None, &indices)?);
            }
            for Position {
                start,
                index,
                count,
            } in positions
            {
                let end = start + self.size - 1;
                let mut bases = seq[(start - 1) as usize..end as usize].to_vec();
                if self.strand && t.isNegativeStrand() {
                    SequenceUtil::reverseComplementInPlace(&mut bases);
                }
                if masked(&bases) > self.repeat {
                    discarded += 1;
                    continue;
                }
                let id = &labels[index as usize];
                let zeros = "0".repeat(labels[count as usize].len().saturating_sub(id.len()));
                let name = format!("{}_bait#{zeros}{id}", t.getName().unwrap_or("null"));
                let interval = Interval::withStrandAndName(
                    t.getContig(),
                    start,
                    end,
                    t.isNegativeStrand(),
                    Some(&name),
                );
                let sequence = String::from_utf8(bases).map_err(unmapped)?;
                for _ in sequence
                    .bytes()
                    .filter(|b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T'))
                {
                    log(
                        ch,
                        CLASS,
                        Level::Warning,
                        &format!(
                            "Bait contains non-synthesizable bases: Bait{{name={name}, bases={sequence}}}"
                        ),
                    )?;
                }
                baits.push(Bait {
                    interval,
                    sequence: format!("{}{sequence}{}", self.left, self.right),
                });
            }
        }
        Ok((baits, discarded))
    }
    fn pools<T: Transport>(&self, ch: &mut Channel<T>, baits: &[Bait]) -> Result<(), Fault> {
        if self.pool == 0 || baits.is_empty() {
            return Ok(());
        }
        let copies = if self.fill {
            (self.pool as usize / baits.len()).max(1)
        } else {
            1
        };
        let prefix = self.name.chars().take(8).collect::<String>();
        let caps = hts::order_caps(ch)?;
        let ids = if self.agilent {
            integer_text(
                ch,
                &caps,
                Some("000000"),
                &(1..=baits.len() as i32).collect::<Vec<_>>(),
            )?
        } else {
            Vec::new()
        };
        let mut written = 0;
        let mut files: Option<(BufWriter<File>, Option<BufWriter<File>>)> = None;
        for copy in 0..copies {
            for (j, bait) in baits.iter().enumerate() {
                if written % self.pool == 0 {
                    if let Some((mut fa, txt)) = files.take() {
                        fa.flush().map_err(|e| io_exception(ch, e))?;
                        if let Some(mut txt) = txt {
                            txt.flush().map_err(|e| io_exception(ch, e))?;
                        }
                    }
                    let path = format!("{}.pool{}.design", self.base, written / self.pool);
                    let fa = output(ch, &format!("{path}.fasta"))?;
                    let txt = if self.agilent {
                        Some(output(ch, &format!("{path}.txt"))?)
                    } else {
                        None
                    };
                    files = Some((fa, txt));
                }
                written += 1;
                let (fa, txt) = files
                    .as_mut()
                    .ok_or_else(|| Fault::Internal("missing pool".into()))?;
                let rc;
                let seq = if copy % 2 == 1 {
                    rc = SequenceUtil::reverseComplement(&bait.sequence);
                    &rc
                } else {
                    &bait.sequence
                };
                write_bait(ch, fa, bait, seq)?;
                if let Some(txt) = txt {
                    writeln!(txt, "{prefix}_{}\t{}", ids[j], seq.to_ascii_uppercase())
                        .map_err(|e| io_exception(ch, e))?;
                }
            }
        }
        // The final CloserUtil.close ignores IOException.
        drop(files);
        Ok(())
    }
}

fn write_bait<T: Transport>(
    ch: &mut Channel<T>,
    out: &mut BufWriter<File>,
    bait: &Bait,
    seq: &str,
) -> Result<(), Fault> {
    writeln!(out, ">{}\n{seq}", bait.interval.getName().unwrap_or("null")).map_err(|e| {
        let cause = io_exception(ch, e);
        wrap(ch, cause, "Error writing out bait information.")
    })
}

struct Statistics {
    target: i32,
    territory: i32,
    intersection: i32,
    zero: i32,
}
fn statistics(targets: &IntervalList, baits: &IntervalList) -> Result<Statistics, Fault> {
    let target = targets.getUniqueBaseCount().map_err(unmapped)? as i32;
    let territory = baits.getUniqueBaseCount().map_err(unmapped)? as i32;
    let detector = OverlapDetector::create(baits.getIntervals()).map_err(unmapped)?;
    let mut intersection = 0i32;
    let mut zero = 0;
    for t in targets.iterator() {
        let hits = detector.getOverlaps(t);
        if hits.is_empty() {
            zero += 1;
        }
        // Only the sum is used, so the order of the overlaps is immaterial.
        for b in hits {
            intersection =
                intersection.wrapping_add(t.getIntersectionLength(&b).map_err(unmapped)?);
        }
    }
    Ok(Statistics {
        target,
        territory,
        intersection,
        zero,
    })
}

fn parameters<T: Transport>(
    clp: &mut Clp<'_, T>,
    path: &str,
    stats: Statistics,
    targets: &IntervalList,
    baits: &IntervalList,
) -> Result<(), Fault> {
    let Statistics {
        target,
        territory,
        intersection,
        zero,
    } = stats;
    let mut out = output(clp.ch, path)?;
    for key in [
        "USAGE_SUMMARY",
        "USAGE_DETAILS",
        "TARGETS",
        "DESIGN_NAME",
        "LEFT_PRIMER",
        "RIGHT_PRIMER",
        "DESIGN_STRATEGY",
        "BAIT_SIZE",
        "MINIMUM_BAITS_PER_TARGET",
        "BAIT_OFFSET",
        "PADDING",
        "REPEAT_TOLERANCE",
        "POOL_SIZE",
        "FILL_POOLS",
        "DESIGN_ON_TARGET_STRAND",
        "MERGE_NEARBY_TARGETS",
        "OUTPUT_AGILENT_FILES",
        "OUTPUT_DIRECTORY",
    ] {
        let target = if key.starts_with("USAGE_") {
            Target::Static
        } else {
            Target::Object(clp.carrier)
        };
        let v = arguments::field_get(clp.ch, target, CLASS, key)?;
        let s = match v {
            Value::File(s) | Value::Str(s) | Value::Enum { name: s, .. } => s,
            Value::Null => continue,
            _ => runtime::to_string(clp.ch, &v)?,
        };
        writeln!(out, "{key}={s}").map_err(|e| io_exception(clp.ch, e))?;
    }
    for (key, n) in [
        ("TARGET_TERRITORY", target),
        ("TARGET_COUNT", targets.size()),
        ("BAIT_TERRITORY", territory),
        ("BAIT_COUNT", baits.size()),
        ("BAIT_TARGET_TERRITORY_INTERSECTION", intersection),
        ("ZERO_BAIT_TARGETS", zero),
    ] {
        writeln!(out, "{key}={n}").map_err(|e| io_exception(clp.ch, e))?;
    }
    let efficiency = runtime::to_string(
        clp.ch,
        &Value::Double((target as f64 / territory as f64).to_bits()),
    )?;
    writeln!(out, "DESIGN_EFFICIENCY={efficiency}")
        .and_then(|_| out.flush())
        .map_err(|e| io_exception(clp.ch, e))
}

impl<T: Transport> Program<T> for BaitDesigner {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "TARGETS")?;
        let dir = file(clp, CLASS, "OUTPUT_DIRECTORY")?;
        let reference = clp
            .reference_sequence
            .clone()
            .ok_or_else(|| Fault::Internal("missing reference".into()))?;
        let name = string(clp, "DESIGN_NAME")?;
        let padding = number(clp, "PADDING")?;
        let Value::Enum { name: strategy, .. } = field(clp, CLASS, "DESIGN_STRATEGY")? else {
            return Err(Fault::Internal("missing design strategy".into()));
        };
        let opts = Design {
            base: format!("{dir}/{name}"),
            name,
            left: string(clp, "LEFT_PRIMER")?,
            right: string(clp, "RIGHT_PRIMER")?,
            size: number(clp, "BAIT_SIZE")?,
            min: number(clp, "MINIMUM_BAITS_PER_TARGET")?,
            offset: number(clp, "BAIT_OFFSET")?,
            pool: number(clp, "POOL_SIZE")?,
            repeat: number(clp, "REPEAT_TOLERANCE")?,
            merge: flag(clp, CLASS, "MERGE_NEARBY_TARGETS")?,
            strand: flag(clp, CLASS, "DESIGN_ON_TARGET_STRAND")?,
            fill: flag(clp, CLASS, "FILL_POOLS")?,
            agilent: flag(clp, CLASS, "OUTPUT_AGILENT_FILES")?,
            strategy: DesignStrategy::parse(&strategy.to_string_lossy())
                .map_err(Fault::Internal)?,
        };
        let ch = &mut *clp.ch;
        bytes::assert_file_is_readable(ch, &JavaString::of(&input))?;
        bytes::assert_file_is_readable(ch, &reference)?;
        bytes::assert_directory_is_writable(ch, &JavaString::of(&dir))?;
        let original = IntervalList::fromFile(&input)
            .map_err(|e| crate::helpers::hts_intervals::input_error(ch, e))?;
        let padded = original.padded(padding).map_err(unmapped)?;
        log(
            ch,
            CLASS,
            Level::Info,
            &format!("Starting with {} targets.", padded.size()),
        )?;
        padded.uniqued().map_err(unmapped)?;
        log(
            ch,
            CLASS,
            Level::Info,
            &format!("After uniquing {} targets remain.", padded.size()),
        )?;
        let rows = opts.targets(&padded)?;
        if opts.merge {
            if rows.is_empty() {
                return Err(hts::exception(ch, "java.util.NoSuchElementException", None));
            }
            log(
                ch,
                CLASS,
                Level::Info,
                &format!(
                    "After collapsing nearby targets {} targets remain.",
                    rows.len()
                ),
            )?;
        }
        let mut targets = IntervalList::new(original.getHeader().tryClone().map_err(unmapped)?);
        for row in rows {
            targets.add(row).map_err(unmapped)?;
        }
        let mut walker = ReferenceSequenceFileWalker::fromFile(reference.to_string_lossy())
            .map_err(|e| sam_error(ch, &e))?;
        if let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(
            walker.getSequenceDictionary(),
            targets.getHeader().getSequenceDictionary(),
        ) {
            let cause = hts::exception(ch, e.className(), Some(e.getMessage()));
            let a = runtime::file_absolute_path(ch, &reference)?;
            let b = runtime::file_absolute_path(ch, &JavaString::of(&input))?;
            return Err(wrap(
                ch,
                cause,
                &format!(
                    "Sequence dictionary for ({a}) does not match sequence dictionary for ({b})"
                ),
            ));
        }
        let (baits, discarded) = opts.design(ch, &mut walker, &targets)?;
        let mut list = IntervalList::new(targets.getHeader().tryClone().map_err(unmapped)?);
        for bait in &baits {
            list.add(bait.interval.clone()).map_err(unmapped)?;
        }
        let stats = statistics(&targets, &list)?;
        log(
            ch,
            CLASS,
            Level::Info,
            &format!(
                "Designed and kept {} baits, discarded {discarded}",
                baits.len()
            ),
        )?;
        let base = &opts.base;
        write_intervals(ch, &original, &format!("{base}.targets.interval_list"))?;
        write_intervals(ch, &list, &format!("{base}.baits.interval_list"))?;
        parameters(
            clp,
            &format!("{base}.design_parameters.txt"),
            stats,
            &targets,
            &list,
        )
        .map_err(|e| wrap(clp.ch, e, "Error writing out parameters file."))?;
        let mut fa = output(clp.ch, &format!("{base}.design.fasta"))?;
        for bait in &baits {
            write_bait(clp.ch, &mut fa, bait, &bait.sequence)?;
        }
        drop(fa);
        opts.pools(clp.ch, &baits)
            .map_err(|e| wrap(clp.ch, e, "Error while writing pool files."))?;
        Ok(0)
    }
}
