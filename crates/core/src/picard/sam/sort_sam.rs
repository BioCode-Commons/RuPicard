//! Port of `picard/sam/SortSam.java` (owner: T01).

use crate::helpers::{hts_records as hts, hts_sort as sort};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SamReader};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::runtime;
use std::sync::Arc;

const CLASS: &str = "picard.sam.SortSam";
const FREQUENCY: i64 = 10_000_000;

#[derive(Clone, Copy, Debug, Default)]
pub struct SortSam;

impl<T: Transport> Program<T> for SortSam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let (input, output) = hts::paths(clp, CLASS)?;
        let order = sort::order(clp, CLASS)?;
        let ch = &mut *clp.ch;
        let mut reader = hts::pipeline_reader(ch, &input, &opts.validation_stringency)?;
        let mut header = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?
            .tryClone()
            .map_err(|e| hts::write_error(ch, e.into(), &output))?;
        header.setSortOrder(order);
        let header = Arc::new(header);
        let mut writer = hts::writer_with_header(ch, header.clone(), &output, &opts)?;
        let result = (|| {
            let mut sorter = sort::Sorter::new(ch, header, &opts)?;
            let mut wrote = Progress::new(ch, "Wrote", "records from a sorting collection")?;
            let mut read = Progress::new(ch, "Read", "records")?;
            for item in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let rec = item.map_err(|e| hts::read_error(ch, e))?;
                read.observe(&rec);
                sorter
                    .add(rec)
                    .map_err(|e| hts::write_error(ch, e, &output))?;
                read.report(ch)?;
            }
            sort::info(
                ch,
                CLASS,
                "Finished reading inputs, merging and writing to output now.",
            )?;
            let _ = reader.close(); // CloserUtil
            writer.set_sort_order_checking(ch, false, &output)?;
            writer.pipeline(ch, &output, &opts, |ch, writer| {
                sorter.drain(ch, &output, |ch, mut rec| {
                    wrote.observe(&rec);
                    writer.add(ch, &mut rec, &output)?;
                    if wrote.last.is_none() || wrote.count % FREQUENCY == 0 {
                        writer.sync(ch, &output)?;
                    }
                    wrote.report(ch)
                })
            })
        })();
        if let Err(e) = result {
            // Picard abandons unfinished BAM and BAI buffers. The separate
            // sorting collection has already dropped its temporary files.
            writer.abandon(ch)?;
            return Err(e);
        }
        writer.close(ch, &output)?;
        Ok(0)
    }
}

// Unlike the million-record logger, both loggers here use ten million,
// and the output logger names the collection. Save location before moving
// the record into the collection, and emit effects only on the boundary.
struct Progress {
    verb: &'static str,
    noun: &'static str,
    start: i64,
    last: Option<i64>,
    count: i64,
    backwards: i64,
    chrom: String,
    pos: i32,
    name: Option<String>,
}

impl Progress {
    fn new<T: Transport>(
        ch: &mut Channel<T>,
        verb: &'static str,
        noun: &'static str,
    ) -> Result<Self, Fault> {
        Ok(Self {
            verb,
            noun,
            start: runtime::now(ch)?.0,
            last: None,
            count: 0,
            backwards: 0,
            chrom: String::new(),
            pos: 0,
            name: None,
        })
    }

    fn observe(&mut self, rec: &SAMRecord) {
        let chrom = rec.getReferenceName();
        let pos = rec.getAlignmentStart();
        if chrom != self.chrom {
            self.chrom.clear();
            self.chrom.push_str(chrom);
        } else if chrom != "*" && pos < self.pos {
            self.backwards += 1;
        }
        self.pos = pos;
        self.count = self.count.wrapping_add(1);
        if self.count % FREQUENCY == 0 && self.backwards > 1000 {
            self.name = rec.getReadName().map(str::to_owned);
        }
    }

    fn report<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        if self.count % FREQUENCY != 0 {
            return Ok(());
        }
        let now = runtime::now(ch)?.0;
        let period = (now - self.last.replace(now).unwrap_or(now)) / 1000;
        let sec = (now - self.start) / 1000;
        let elapsed = runtime::format(
            ch,
            "%02d:%02d:%02d",
            &[
                Value::Long(sec / 3600),
                Value::Long(sec / 60 % 60),
                Value::Long(sec % 60),
            ],
        )?;
        let mut number = |v: i64| runtime::decimal_format(ch, "#,###", v as f64);
        let mut location = if self.chrom == "*" {
            "*/*".to_owned()
        } else {
            format!("{}:{}", self.chrom, number(self.pos.into())?)
        };
        if let Some(name) = &self.name {
            location.push_str(".  Last read name: ");
            location.push_str(name);
        }
        let msg = format!(
            "{} {:>13} {}.  Elapsed time: {elapsed}s.  Time for last {}: {:>4}s.  Last read position: {location}",
            self.verb,
            number(self.count)?.to_string_lossy(),
            self.noun,
            number(FREQUENCY)?,
            number(period)?.to_string_lossy()
        );
        sort::info(ch, CLASS, &msg)
    }
}
