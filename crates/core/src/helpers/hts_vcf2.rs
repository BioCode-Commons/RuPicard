//! Shared input and progress adapters for the remaining legacy callers.
use crate::helpers::hts_records;
use crate::helpers::hts_vcf::unmapped;
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::nio::picard_hts_path::PicardHtsPath;

use ruhtsjdk::htsjdk::{
    samtools::{SAMSequenceDictionary, SamReaderFactory},
    variant::vcf::VCFHeaderLineError,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;

/// AbstractProgressLogger when the count includes records skipped by a
/// writer, or spans multiple writers. The JVM supplies time and formatting.
pub(crate) struct Progress {
    start: i64,
    last: Option<i64>,
    count: i64,
    frequency: i64,
    class: &'static str,
    verb: &'static str,
}
impl Progress {
    pub(crate) fn new<T: Transport>(
        ch: &mut Channel<T>,
        class: &'static str,
        frequency: i64,
        verb: &'static str,
    ) -> Result<Self, Fault> {
        Ok(Self {
            start: runtime::now(ch)?.0,
            last: None,
            count: 0,
            frequency,
            class,
            verb,
        })
    }
    pub(crate) fn remaining(&self) -> usize {
        (self.frequency - self.count % self.frequency) as usize
    }
    pub(crate) fn advance<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        n: usize,
        chrom: &str,
        pos: i32,
    ) -> Result<(), Fault> {
        debug_assert!(n <= self.remaining());
        self.count = self.count.wrapping_add(n as i64);
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        if self.count % self.frequency != 0 {
            return Ok(());
        }
        let now = runtime::now(ch)?.0;
        let s = now.wrapping_sub(self.start) / 1000;
        let period = now.wrapping_sub(self.last.replace(now).unwrap_or(now)) / 1000;
        let line = runtime::format(
            ch,
            "%s %,13d records.  Elapsed time: %02d:%02d:%02ds.  Time for last %,d: %,4ds.  Last read position: %s:%,d",
            &[
                Value::Str(JavaString::of(self.verb)),
                Value::Long(self.count),
                Value::Long(s / 3600),
                Value::Long(s / 60 % 60),
                Value::Long(s % 60),
                Value::Long(self.frequency),
                Value::Long(period),
                Value::Str(JavaString::of(chrom)),
                Value::Int(pos),
            ],
        )?;
        runtime::log(
            ch,
            self.class,
            runtime::Level::Info,
            None,
            &[Value::Str(line)],
        )?;
        ch.flush()
    }
}

pub(crate) fn inputs<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
) -> Result<Vec<JavaString>, Fault> {
    let Value::List(values) = hts_records::field(clp, class, "INPUT")? else {
        return Err(Fault::Internal("missing INPUT".into()));
    };
    values
        .into_iter()
        .map(|v| match v {
            Value::HtsPath { raw, .. } => PicardHtsPath::new(raw).to_file(clp.ch),
            Value::File(path) => Ok(path),
            _ => Err(Fault::Internal("bad INPUT path".into())),
        })
        .collect()
}

/// Optional SAM header dictionary. Only .dict paths pass these rules.
pub(crate) fn dictionary<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
) -> Result<Option<SAMSequenceDictionary>, Fault> {
    let path = match hts_records::field(clp, class, "SEQUENCE_DICTIONARY")? {
        Value::Null => return Ok(None),
        Value::HtsPath { raw, .. } => PicardHtsPath::new(raw).to_file(clp.ch)?,
        Value::File(path) => path,
        _ => return Err(Fault::Internal("bad SEQUENCE_DICTIONARY".into())),
    };
    let h = SamReaderFactory::makeDefault()
        .getFileHeaderPath(path.to_string_lossy())
        .map_err(unmapped)?;
    Ok(Some(h.getSequenceDictionary().clone()))
}

pub(crate) fn header_error<T: Transport>(ch: &mut Channel<T>, e: VCFHeaderLineError) -> Fault {
    hts_records::exception(ch, e.className(), Some(e.getMessage()))
}
