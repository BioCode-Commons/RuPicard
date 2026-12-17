//! Port of `picard/util/IntervalListTools.java` (owner: T06).

use super::interval_list::{interval_list_scatter::scatter, interval_list_scatter_mode::Mode};
use crate::helpers::{
    hts_fastq::{flag, number},
    hts_intervals::{log, unmapped, write_intervals},
    hts_records::field,
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    nio::picard_hts_path::PicardHtsPath,
    picard_exception::picard_exception,
};
use ruhtsjdk::htsjdk::samtools::{SAMProgramRecord, util::IntervalList};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::runtime::{
    self,
    Level::{Info, Warning},
    Stream,
};
use std::{
    fs::{self, File},
    io::Write,
    path::Path,
};

const CLASS: &str = "picard.util.IntervalListTools";
#[derive(Default)]
pub struct IntervalListTools;

fn choice<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<String, Fault> {
    match field(clp, CLASS, key)? {
        Value::Enum { name, .. } => Ok(name.to_string_lossy()),
        _ => Err(unmapped(key)),
    }
}
fn integer<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<i32, Fault> {
    number(clp, CLASS, key)?.ok_or_else(|| unmapped(key))
}
fn collection<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<Vec<Value>, Fault> {
    match field(clp, CLASS, key)? {
        Value::List(v) => Ok(v),
        Value::Null => Ok(vec![]),
        _ => Err(unmapped(key)),
    }
}
fn optional_path<T: Transport>(
    clp: &mut Clp<'_, T>,
    key: &str,
) -> Result<Option<PicardHtsPath>, Fault> {
    match field(clp, CLASS, key)? {
        Value::HtsPath { raw, .. } => Ok(Some(PicardHtsPath::new(raw))),
        Value::Null => Ok(None),
        _ => Err(unmapped(key)),
    }
}

fn open_lists<T: Transport>(
    clp: &mut Clp<'_, T>,
    key: &str,
    padding: i32,
    action: &str,
) -> Result<Option<IntervalList>, Fault> {
    let mut reduced: Option<IntervalList> = None;
    for value in collection(clp, key)? {
        let Value::HtsPath { raw, .. } = value else {
            return Err(unmapped(key));
        };
        let path = PicardHtsPath::new(raw).to_file(clp.ch)?.to_string_lossy();
        // IntervalListInputType tests Path.endsWith on the last component.
        // Observed even for ordinary names such as mini.targets.interval_list.
        if !Path::new(&path).ends_with(".interval_list") {
            log(
                clp.ch,
                CLASS,
                Info,
                "Unrecognized file extension, defaulting to .interval_list",
            )?;
        }
        let list = IntervalList::fromPath(path)
            .map_err(|e| crate::helpers::hts_intervals::input_error(clp.ch, e))?
            .padded(padding)
            .map_err(unmapped)?;
        reduced = Some(match reduced {
            None => list,
            Some(prev) if action == "INTERSECT" => prev.intersection(&list).map_err(unmapped)?,
            Some(prev) => prev.concatenate(&list).map_err(unmapped)?,
        });
    }
    Ok(reduced)
}

fn combine<T: Transport>(clp: &mut Clp<'_, T>) -> Result<IntervalList, Fault> {
    let action = choice(clp, "ACTION")?;
    let padding = integer(clp, "PADDING")?;
    let first =
        open_lists(clp, "INPUT", padding, &action)?.ok_or_else(|| unmapped("empty INPUT"))?;
    let second = open_lists(clp, "SECOND_INPUT", padding, &action)?;
    let sort = flag(clp, CLASS, "SORT")?;
    let unique = flag(clp, CLASS, "UNIQUE")?;
    if unique && !sort {
        log(
            clp.ch,
            CLASS,
            Warning,
            "UNIQUE=true requires sorting but SORT=false was specified.  Results will be sorted.",
        )?;
    }
    let result = match (action.as_str(), second) {
        ("SUBTRACT", Some(rhs)) => first.subtract(&rhs).map_err(unmapped)?,
        ("SYMDIFF", Some(rhs)) => {
            IntervalList::differenceAll([&first], [&rhs]).map_err(unmapped)?
        }
        ("OVERLAPS", Some(rhs)) => first.overlaps(&rhs).map_err(unmapped)?,
        ("CONCAT" | "UNION" | "INTERSECT", None) => first,
        _ => return Err(unmapped("action/input mismatch")),
    };
    // Picard retains the header of the *action* result, before the optional
    // sorted, inverted and unique copies are made.
    let mut header = result.getHeader().tryClone().map_err(unmapped)?;
    let invert = flag(clp, CLASS, "INVERT")?;
    let union = action == "UNION";
    let mut transformed = result;
    if (sort && !invert) || union {
        transformed.sort();
    }
    if invert {
        transformed = transformed.invert().map_err(unmapped)?;
    }
    let mut intervals = if unique || invert || union {
        let merge = !flag(clp, CLASS, "DONT_MERGE_ABUTTING")?;
        transformed
            .getUniqueIntervalsWithOptions(merge, true, false)
            .map_err(unmapped)?
    } else {
        transformed.getIntervals().to_vec()
    };
    let band = integer(clp, "BREAK_BANDS_AT_MULTIPLES_OF")?;
    if band > 0 {
        intervals =
            IntervalList::breakIntervalsAtBandMultiples(&intervals, band).map_err(unmapped)?;
    }
    for i in 1..i32::MAX {
        let id = i.to_string();
        if header.getProgramRecord(id.as_str()).is_none() {
            let mut pg = SAMProgramRecord::new(id);
            let command = clp.command_line().map(JavaString::to_string_lossy);
            pg.setCommandLine(command.as_deref());
            pg.setProgramName(Some("IntervalListTools"));
            header.addProgramRecord(pg).map_err(unmapped)?;
            break;
        }
    }
    for comment in collection(clp, "COMMENT")? {
        let Value::Str(s) = comment else {
            return Err(unmapped("COMMENT"));
        };
        header.addComment(&s.to_string_lossy());
    }
    let mut output = IntervalList::new(header);
    output.addall(intervals).map_err(unmapped)?;
    Ok(output)
}

#[derive(Default)]
struct Summary {
    files: i32,
    intervals: i64,
    bases: i64,
}
impl Summary {
    fn record(&mut self, list: &IntervalList) {
        self.files += 1;
        self.intervals = self.intervals.wrapping_add(i64::from(list.size()));
        self.bases = self.bases.wrapping_add(list.getBaseCount());
    }
}
fn emit<T: Transport>(clp: &mut Clp<'_, T>, list: &IntervalList) -> Result<Summary, Fault> {
    let mut summary = Summary::default();
    let count = integer(clp, "SCATTER_COUNT")?;
    let output = optional_path(clp, "OUTPUT")?;
    if let Some(out) = output.as_ref().filter(|_| count > 1) {
        let label = choice(clp, "SUBDIVISION_MODE")?;
        let mode = Mode::parse(&label).ok_or_else(|| unmapped(&label))?;
        let path = out.to_file(clp.ch)?.to_string_lossy();
        scatter(list, count, mode, |part| {
            summary.record(part);
            let index = runtime::decimal_format(clp.ch, "0000", f64::from(summary.files))?;
            let dir = Path::new(&path).join(format!("temp_{index}_of_{count}"));
            fs::create_dir_all(&dir).map_err(unmapped)?;
            write_intervals(
                clp.ch,
                part,
                &dir.join("scattered.interval_list").to_string_lossy(),
            )
        })?;
        let size = summary.files;
        log(
            clp.ch,
            CLASS,
            Info,
            &format!(
                "Wrote {size} scatter subdirectories to {}.",
                out.raw_input_string()
            ),
        )?;
        if size != count {
            log(
                clp.ch,
                CLASS,
                Warning,
                &format!(
                    "Requested scatter width of {count}, but only emitted {size}.  (This may be an expected consequence of running in {label} mode.)"
                ),
            )?;
        }
    } else {
        if let Some(out) = output {
            let path = out.to_file(clp.ch)?.to_string_lossy();
            write_intervals(clp.ch, list, &path)?;
        }
        summary.record(list);
    }
    Ok(summary)
}

fn print_count<T: Transport>(
    ch: &mut Channel<T>,
    path: Option<PicardHtsPath>,
    value: i64,
) -> Result<(), Fault> {
    if let Some(out) = path {
        let path = out.to_file(ch)?.to_string_lossy();
        let mut file = match File::create(path) {
            Ok(file) => file,
            Err(_) => {
                // Picard discards the IOException and supplies its own message.
                let uri = out.uri_string(ch)?;
                return Err(picard_exception(
                    ch,
                    &JavaString::of(&format!("There was a problem writing count to {uri}")),
                ));
            }
        };
        // PrintStream suppresses failures after opening.
        let text = runtime::to_string(ch, &Value::Long(value))?;
        let _ = writeln!(file, "{text}");
    } else {
        runtime::println(ch, Stream::Out, &Value::Long(value))?;
    }
    Ok(())
}

impl<T: Transport> Program<T> for IntervalListTools {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let mut messages = Vec::new();
        let mut error = |s: &str| messages.push(Some(JavaString::of(s)));
        if integer(clp, "SCATTER_COUNT")? < 1 {
            error("SCATTER_COUNT must be greater than 0.");
        }
        if integer(clp, "BREAK_BANDS_AT_MULTIPLES_OF")? < 0 {
            error("BREAK_BANDS_AT_MULTIPLES_OF must be greater than or equal to 0.");
        }
        let action = choice(clp, "ACTION")?;
        let second = !collection(clp, "SECOND_INPUT")?.is_empty();
        let needs = matches!(action.as_str(), "SUBTRACT" | "SYMDIFF" | "OVERLAPS");
        if !second && needs {
            error(&format!(
                "SECOND_INPUT was not provided but action {action} requires a second input."
            ));
        }
        if second && !needs {
            error(&format!(
                "SECOND_INPUT was provided but action {action} doesn't take a second input."
            ));
        }
        if optional_path(clp, "COUNT_OUTPUT")?.is_some() && choice(clp, "OUTPUT_VALUE")? == "NONE" {
            error("COUNT_OUTPUT was provided but OUTPUT_VALUE is set to NONE.");
        }
        Ok((!messages.is_empty()).then_some(messages))
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let list = combine(clp)?;
        let summary = emit(clp, &list)?;
        log(
            clp.ch,
            CLASS,
            Info,
            &format!(
                "Produced {} intervals totalling {} bases.",
                summary.intervals, summary.bases
            ),
        )?;
        let value = match choice(clp, "OUTPUT_VALUE")?.as_str() {
            "BASES" => summary.bases,
            "INTERVALS" => summary.intervals,
            "NONE" => return Ok(0),
            _ => return Err(unmapped("OUTPUT_VALUE")),
        };
        let path = optional_path(clp, "COUNT_OUTPUT")?;
        print_count(clp.ch, path, value)?;
        Ok(0)
    }
}
