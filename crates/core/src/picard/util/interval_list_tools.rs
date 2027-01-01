//! Native implementation of picard.util.IntervalListTools.
#![allow(non_snake_case)]
use super::interval_list::{
    interval_list_scatter::IntervalListScatter, interval_list_scatter_mode::IntervalListScatterMode,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMProgramRecord,
        util::{FileExtensions, IOUtil, IntervalList},
    },
    variant::vcf::VCFFileReader,
};
use std::{
    fs::{self, File},
    io::{self, Write},
    path::{Path, PathBuf},
};

pub trait Output {
    fn output(
        &self,
        bases: i64,
        intervals: i64,
        stream: &mut dyn Write,
        to_file: bool,
    ) -> NativeResult<()>;
}
struct NoOutput;
struct BaseOutput;
struct IntervalOutput;
impl Output for NoOutput {
    fn output(&self, _: i64, _: i64, _: &mut dyn Write, to_file: bool) -> NativeResult<()> {
        if to_file {
            Err("Asked to output NONE with COUNT_OUTPUT set.".into())
        } else {
            Ok(())
        }
    }
}
// Java PrintStream suppresses write failures after a successful open.
impl Output for BaseOutput {
    fn output(&self, bases: i64, _: i64, stream: &mut dyn Write, _: bool) -> NativeResult<()> {
        let _ = writeln!(stream, "{bases}");
        Ok(())
    }
}
impl Output for IntervalOutput {
    fn output(&self, _: i64, intervals: i64, stream: &mut dyn Write, _: bool) -> NativeResult<()> {
        let _ = writeln!(stream, "{intervals}");
        Ok(())
    }
}
struct Intersection;
struct Subtract;
struct SymmetricDifference;
struct Overlaps;
impl Intersection {
    fn reduceEach(a: &IntervalList, b: &IntervalList) -> Result<IntervalList, String> {
        a.intersection(b)
    }
}
impl Subtract {
    fn act(a: &IntervalList, b: &IntervalList) -> Result<IntervalList, String> {
        a.subtract(b)
    }
}
impl SymmetricDifference {
    fn act(a: &IntervalList, b: &IntervalList) -> Result<IntervalList, String> {
        IntervalList::differenceAll([a], [b])
    }
}
impl Overlaps {
    fn act(a: &IntervalList, b: &IntervalList) -> Result<IntervalList, String> {
        a.overlaps(b)
    }
}

pub struct Action<'a> {
    name: &'a str,
    doc: &'static str,
    second: bool,
}
impl<'a> Action<'a> {
    fn new(name: &'a str, doc: &'static str, second: bool) -> Self {
        Self { name, doc, second }
    }
    pub fn parse(name: &'a str) -> Result<Self, String> {
        Ok(match name {
            "CONCAT" => Self::new(
                name,
                "The concatenation of all the intervals in all the INPUTs, no sorting or merging of overlapping/abutting intervals implied. Will result in a possibly unsorted list unless requested otherwise.",
                false,
            ),
            "UNION" => Self::new(
                name,
                "Like CONCATENATE but with UNIQUE and SORT implied, the result being the set-wise union of all INPUTS, with overlapping and abutting intervals merged into one.",
                false,
            ),
            "INTERSECT" => Self::new(
                name,
                "The sorted and merged set of all loci that are contained in all of the INPUTs.",
                false,
            ),
            "SUBTRACT" => Self::new(
                name,
                "Subtracts the intervals in SECOND_INPUT from those in INPUT. The resulting loci are those in INPUT that are not in SECOND_INPUT.",
                true,
            ),
            "SYMDIFF" => Self::new(
                name,
                "Results in loci that are in INPUT or SECOND_INPUT but are not in both.",
                true,
            ),
            "OVERLAPS" => Self::new(
                name,
                "Outputs the entire intervals from INPUT that have bases which overlap any interval from SECOND_INPUT. Note that this is different than INTERSECT in that each original interval is either emitted in its entirety, or not at all.",
                true,
            ),
            _ => return Err(format!("Invalid ACTION {name}")),
        })
    }
    pub fn getHelpDoc(&self) -> &'static str {
        self.doc
    }
    fn act(&self, a: IntervalList, b: Option<IntervalList>) -> Result<IntervalList, String> {
        match (self.name, b) {
            ("SUBTRACT", Some(b)) => Subtract::act(&a, &b),
            ("SYMDIFF", Some(b)) => SymmetricDifference::act(&a, &b),
            ("OVERLAPS", Some(b)) => Overlaps::act(&a, &b),
            ("CONCAT" | "INTERSECT" | "UNION", None) => Ok(a),
            _ => Err("Invalid SECOND_INPUT".into()),
        }
    }
    fn reduceEach(&self, a: &IntervalList, b: &IntervalList) -> Result<IntervalList, String> {
        if self.name == "INTERSECT" {
            Intersection::reduceEach(a, b)
        } else {
            IntervalList::concatenateAll([a, b])
        }
    }
}

struct VariantInput;
struct ListInput;
impl VariantInput {
    fn getIntervalListInternal(path: &Path, filtered: bool) -> io::Result<IntervalList> {
        VCFFileReader::toIntervalListFromPath(path, filtered)
    }
}
impl ListInput {
    fn getIntervalListInternal(path: &Path, _: bool) -> io::Result<IntervalList> {
        IntervalList::fromPath(path)
    }
}
pub struct IntervalListInputType {
    name: &'static str,
    extensions: &'static [&'static str],
    read: fn(&Path, bool) -> io::Result<IntervalList>,
}
impl IntervalListInputType {
    fn new(
        name: &'static str,
        extensions: &'static [&'static str],
        read: fn(&Path, bool) -> io::Result<IntervalList>,
    ) -> Self {
        Self {
            name,
            extensions,
            read,
        }
    }
    fn getIntervalListInternal(&self, path: &Path, filtered: bool) -> io::Result<IntervalList> {
        (self.read)(path, filtered)
    }
    pub fn forFile(path: &Path) -> Self {
        // Path.endsWith matches a complete final path component in Picard 3.5.0.
        let vcf = Self::new(
            "VCF",
            FileExtensions::VCF_LIST,
            VariantInput::getIntervalListInternal,
        );
        if vcf.extensions.iter().any(|ext| path.ends_with(ext)) {
            return vcf;
        }
        Self::new(
            "INTERVAL_LIST",
            &[FileExtensions::INTERVAL_LIST],
            ListInput::getIntervalListInternal,
        )
    }
    pub fn getIntervalList(path: &Path, filtered: bool) -> io::Result<IntervalList> {
        Self::forFile(path).getIntervalListInternal(path, filtered)
    }
    pub fn toString(&self) -> String {
        format!("{}: [{}]", self.name, self.extensions.join(", "))
    }
}
#[derive(Default)]
struct ScatterSummary {
    size: i64,
    bases: i64,
    intervals: i64,
}
impl ScatterSummary {
    fn record(&mut self, part: &IntervalList) {
        self.size += 1;
        self.bases = self.bases.wrapping_add(part.getBaseCount());
        self.intervals += i64::from(part.size());
    }
}
pub struct IntervalListTools<'a> {
    pub input: &'a [String],
    pub second_input: &'a [String],
    pub output: Option<&'a str>,
    pub count_output: Option<&'a str>,
    pub padding: i32,
    pub unique: bool,
    pub dont_merge_abutting: bool,
    pub sort: bool,
    pub action: Action<'a>,
    pub comments: &'a [String],
    pub scatter_count: i32,
    pub scatter_content: Option<i32>,
    pub include_filtered: bool,
    pub band: i32,
    pub mode: IntervalListScatterMode,
    pub invert: bool,
    pub output_value: &'a str,
    pub command_line: String,
}
impl IntervalListTools<'_> {
    fn openIntervalLists(&self, paths: &[String]) -> NativeResult<Option<IntervalList>> {
        let mut result = None;
        for path in paths {
            let list =
                IntervalListInputType::getIntervalList(Path::new(path), self.include_filtered)?
                    .padded(self.padding)?;
            result = Some(match result {
                Some(a) => self.action.reduceEach(&a, &list)?,
                None => list,
            });
        }
        Ok(result)
    }
    fn uniqued(list: &IntervalList, merge: bool) -> NativeResult<IntervalList> {
        let intervals = list.getUniqueIntervalsWithOptions(merge, true, false)?;
        let mut unique = IntervalList::new(list.getHeader().tryClone()?);
        unique.addall(intervals)?;
        Ok(unique)
    }
    fn customCommandLineValidation(&self) -> NativeResult<()> {
        let mut errors = Vec::new();
        if self.input.is_empty() {
            errors.push("Missing INPUT");
        }
        if self.scatter_count < 1 {
            errors.push("SCATTER_COUNT must be greater than 0.");
        }
        if self.band < 0 {
            errors.push("BREAK_BANDS_AT_MULTIPLES_OF must be greater than or equal to 0.");
        }
        if self.second_input.is_empty() && self.action.second {
            errors.push("Missing required SECOND_INPUT");
        }
        if !self.second_input.is_empty() && !self.action.second {
            errors.push("Unexpected SECOND_INPUT");
        }
        if self.count_output.is_some() && self.output_value == "NONE" {
            errors.push("COUNT_OUTPUT was provided but OUTPUT_VALUE is set to NONE.");
        }
        if errors.is_empty() {
            Ok(())
        } else {
            Err(errors.join("\n").into())
        }
    }
    fn writeScatterIntervals(
        &self,
        list: &IntervalList,
        dir: &Path,
        count: i32,
    ) -> NativeResult<ScatterSummary> {
        let policy = self.mode.make();
        let source = IntervalListScatter::new(policy.as_ref(), list, count)?;
        let mut iter = source.iterator()?;
        drop(source);
        let mut summary = ScatterSummary::default();
        while iter.hasNext() {
            let part = iter.next()?;
            summary.record(&part);
            let path = Self::createSubDirectoryAndGetScatterFile(
                dir,
                i64::from(count),
                &format!("{:04}", summary.size),
            )?;
            part.write(path)?;
        }
        Ok(summary)
    }
    pub fn createSubDirectoryAndGetScatterFile(
        output: &Path,
        count: i64,
        index: &str,
    ) -> io::Result<PathBuf> {
        let dir = output.join(format!("temp_{index}_of_{count}"));
        fs::create_dir_all(&dir)?;
        Ok(dir.join("scattered.interval_list"))
    }
    pub fn doWork(&self) -> NativeResult<()> {
        self.customCommandLineValidation()?;
        let report: &dyn Output = match self.output_value {
            "NONE" => &NoOutput,
            "BASES" => &BaseOutput,
            "INTERVALS" => &IntervalOutput,
            _ => return Err("Invalid OUTPUT_VALUE".into()),
        };
        for path in self.input.iter().chain(self.second_input) {
            IOUtil::assertFileIsReadable(path)?;
        }
        let first = self.openIntervalLists(self.input)?.ok_or("Missing INPUT")?;
        let second = self.openIntervalLists(self.second_input)?;
        let mut result = self.action.act(first, second)?;
        // Picard takes the header from the action result, before any optional sorting.
        let mut header = result.getHeader().tryClone()?;
        let union = self.action.name == "UNION";
        if (self.sort && !self.invert) || union {
            result.sort();
        }
        if self.invert {
            result = result.invert()?;
        }
        if self.unique || self.invert || union {
            result = Self::uniqued(&result, !self.dont_merge_abutting)?;
        }
        for i in 1..i32::MAX {
            let id = i.to_string();
            if header.getProgramRecord(id.as_str()).is_some() {
                continue;
            }
            let mut pg = SAMProgramRecord::new(id);
            pg.setCommandLine(Some(&self.command_line));
            pg.setProgramName(Some("IntervalListTools"));
            header.addProgramRecord(pg)?;
            break;
        }
        for comment in self.comments {
            header.addComment(comment);
        }
        let mut list = IntervalList::new(header);
        if self.band > 0 {
            list.addall(IntervalList::breakIntervalsAtBandMultiples(
                result.getIntervals(),
                self.band,
            )?)?;
        } else {
            list.addall(result.iterator().cloned())?;
        }
        drop(result);
        let mut count = self.scatter_count;
        if let Some(content) = self.scatter_content {
            let weight = self.mode.make().listWeight(&list);
            // Math.round(double) yields a long, then Picard narrows to int.
            count = (weight as f64 / f64::from(content) + 0.5).floor() as i64 as i32;
        }
        let summary = if let Some(out) = self.output.filter(|_| count > 1) {
            self.writeScatterIntervals(&list, Path::new(out), count)?
        } else {
            if let Some(out) = self.output {
                list.write(out)?;
            }
            let mut s = ScatterSummary::default();
            s.record(&list);
            s
        };
        if let Some(path) = self.count_output {
            report.output(
                summary.bases,
                summary.intervals,
                &mut File::create(path)?,
                true,
            )
        } else {
            report.output(
                summary.bases,
                summary.intervals,
                &mut io::stdout().lock(),
                false,
            )
        }
    }
}
