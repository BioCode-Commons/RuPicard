//! Port of `picard/util/IntervalListToBed.java` (owner: T06).

use crate::helpers::hts_intervals::{interval_open_error, unmapped};
use crate::helpers::hts_pipeline2::{Codec as SpillCodec, spill};
use crate::helpers::hts_records::{exception, field, paths};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::throwable_from;
use ruhtsjdk::htsjdk::{
    samtools::util::{Interval, IntervalCodec, IntervalCoordinateComparator, SortingCollection},
    tribble::{
        AsciiFeatureCodec,
        IntervalList::IntervalListCodec,
        TribbleException,
        readers::{LineIteratorImpl, SynchronousLineReader},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::runtime;
use std::fs::File;
use std::io::{self, BufWriter, Write};

const CLASS: &str = "picard.util.IntervalListToBed";
const IO_ERROR: &str = "htsjdk.samtools.util.RuntimeIOException";

#[derive(Default)]
pub struct IntervalListToBed;

fn decode_error<T: Transport>(ch: &mut Channel<T>, input: &str, e: io::Error) -> Fault {
    if let Some(t) = e
        .get_ref()
        .and_then(|e| e.downcast_ref::<TribbleException>())
    {
        return exception(
            ch,
            t.getClassName(),
            Some(format!("{}, for input source: {input}", t.getMessage())),
        );
    }
    if e.kind() == io::ErrorKind::InvalidInput
        && e.to_string().starts_with("Invalid strand field: ")
    {
        return exception(
            ch,
            "java.lang.IllegalArgumentException",
            Some(e.to_string()),
        );
    }
    unmapped(e)
}

fn open_bed<T: Transport>(ch: &mut Channel<T>, output: &str) -> Result<BufWriter<File>, Fault> {
    File::create(output)
        .map(BufWriter::new)
        .map_err(|e| interval_open_error(ch, output, e))
}

fn emit(out: &mut BufWriter<File>, i: &Interval, score: &str) -> Result<(), Fault> {
    let strand = if i.isNegativeStrand() { "-" } else { "+" };
    writeln!(
        out,
        "{}\t{}\t{}\t{}\t{score}\t{strand}",
        i.getContig().unwrap_or("null"),
        i.getStart().wrapping_sub(1),
        i.getEnd(),
        i.getName().unwrap_or("null")
    )
    .map_err(unmapped)
}

fn convert<T: Transport>(
    clp: &mut Clp<'_, T>,
    input: &str,
    output: &str,
    sort: bool,
    score: &str,
) -> Result<(), Fault> {
    let mut source = LineIteratorImpl::new(SynchronousLineReader::new(
        File::open(input).map_err(unmapped)?,
    ));
    let mut codec = IntervalListCodec::new();
    let header = codec
        .readActualHeader(&mut source)
        .map_err(unmapped)?
        .ok_or_else(|| unmapped("missing header"))?;
    let mut next = |ch: &mut Channel<T>| {
        for line in &mut source {
            let mut warning = None;
            let row = codec
                .decodeWithWarnings(&line.map_err(unmapped)?, |s| {
                    warning = Some(JavaString::of(s))
                })
                .map_err(|e| decode_error(ch, input, e))?;
            if let Some(message) = warning {
                runtime::log(
                    ch,
                    "htsjdk.tribble.IntervalList.IntervalListCodec",
                    runtime::Level::Warning,
                    None,
                    &[Value::Str(message)],
                )?;
                ch.flush()?;
            }
            if row.is_some() {
                return Ok(row);
            }
        }
        Ok::<_, Fault>(None)
    };
    if sort {
        let cmp = IntervalCoordinateComparator::fromHeader(&header);
        let mut rows = SortingCollection::newInstanceFromPaths(
            IntervalCodec::new(header.getSequenceDictionary()),
            |a, b| cmp.compare(a, b),
            500_000,
            clp.tmp_dir.iter().map(JavaString::to_string_lossy),
        )
        .map_err(unmapped)?;
        while let Some(i) = next(clp.ch)? {
            rows.add(i).map_err(|e| {
                spill(clp.ch, &e, SpillCodec::Binary).unwrap_or_else(|| unmapped(e))
            })?;
        }
        let iter = rows
            .iterator()
            .map_err(|e| spill(clp.ch, &e, SpillCodec::Binary).unwrap_or_else(|| unmapped(e)))?;
        let mut out = open_bed(clp.ch, output)?;
        for row in iter {
            emit(&mut out, &row.map_err(unmapped)?, score)?;
        }
        out.flush().map_err(unmapped)
    } else {
        // Tribble reads the first interval on construction and advances
        // before returning the current interval to the consumer.
        let mut pending = next(clp.ch)?;
        let mut out = open_bed(clp.ch, output)?;
        while let Some(i) = pending {
            pending = next(clp.ch)?;
            emit(&mut out, &i, score)?;
        }
        out.flush().map_err(unmapped)
    }
}

impl<T: Transport> Program<T> for IntervalListToBed {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = paths(clp, CLASS)?;
        let Value::Bool(sort) = field(clp, CLASS, "SORT")? else {
            return Err(unmapped("missing SORT"));
        };
        let value = field(clp, CLASS, "SCORE")?;
        let score = runtime::to_string(clp.ch, &value)?.to_string_lossy();
        match convert(clp, &input, &output, sort, &score) {
            Err(Fault::Thrown(t)) => Err(throwable_from(clp.ch, IO_ERROR, &t)),
            result => result.map(|()| 0),
        }
    }
}
