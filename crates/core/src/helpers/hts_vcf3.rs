//! ProgressLogger events with a caller-specified noun instead of "records".
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::runtime::{self, Level};

pub(crate) struct Progress {
    class: &'static str,
    verb: &'static str,
    noun: &'static str,
    count: i64,
    interval: i64,
    start: i64,
    last: Option<i64>,
}
impl Progress {
    pub fn new<T: Transport>(
        ch: &mut Channel<T>,
        class: &'static str,
        interval: i64,
        verb: &'static str,
        noun: &'static str,
    ) -> Result<Self, Fault> {
        Ok(Self {
            class,
            verb,
            noun,
            count: 0,
            interval,
            start: runtime::now(ch)?.0,
            last: None,
        })
    }
    pub fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        contig: &str,
        pos: i32,
    ) -> Result<(), Fault> {
        self.count = self.count.wrapping_add(1);
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        if self.count % self.interval != 0 {
            return Ok(());
        }
        let now = runtime::now(ch)?.0;
        let s = (now - self.start) / 1000;
        let period = (now - self.last.replace(now).unwrap_or(now)) / 1000;
        let line = runtime::format(
            ch,
            "%s %,13d %s.  Elapsed time: %02d:%02d:%02ds.  Time for last %,d: %,4ds.  Last read position: %s:%,d",
            &[
                Value::Str(JavaString::of(self.verb)),
                Value::Long(self.count),
                Value::Str(JavaString::of(self.noun)),
                Value::Long(s / 3600),
                Value::Long(s / 60 % 60),
                Value::Long(s % 60),
                Value::Long(self.interval),
                Value::Long(period),
                Value::Str(JavaString::of(contig)),
                Value::Int(pos),
            ],
        )?;
        runtime::log(ch, self.class, Level::Info, None, &[Value::Str(line)])?;
        ch.flush()
    }
}
