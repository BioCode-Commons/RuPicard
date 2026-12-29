//! The progress lines of the commands, which `ProgressLogger` of HTSJDK prints.
//!
//! Java has the calls `record(rec)` and `record(chrom, pos)`, in RuHTSJDK `record` and
//! `recordPosition`. Here are the forms of them that a command needs because a writer takes its
//! record, because it counts many bases at once, or because several threads share a logger.
#![allow(non_snake_case)]

use super::{exceptions, lifecycle};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMRecord, SAMRecordError,
        util::{AbstractProgressLogger, ProgressLogger},
    },
    variant::variantcontext::VariantContext,
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{
    borrow::Borrow,
    ops::DerefMut,
    sync::{
        Mutex, PoisonError,
        atomic::{AtomicI64, Ordering},
    },
};

/// `new ProgressLogger(Log.getInstance(class), n, verb, noun)`, for a constant `n`. In Java the last
/// three have the defaults 1,000,000, "Processed" and "records". A period that the user chooses can
/// be zero, which is an error of the constructor: it must not come here.
///
/// Picard never calls `log()` of a logger, so no line follows for the rest of a period.
pub fn progress_logger(class: &str, n: i32, verb: &str, noun: &str) -> ProgressLogger {
    ProgressLogger::withNames(lifecycle::log(class), n, verb, noun)
        .expect("a period is not zero")
        .withoutLog()
}

/// The same for an `n` of the command line. Java divides by it when it counts a record. So the error
/// of an `n` of 0 is one of the first record.
pub fn progress_logger_from_option(
    class: &str,
    n: i32,
    verb: &str,
    noun: &str,
) -> Result<ProgressLogger, JavaException> {
    ProgressLogger::withNames(lifecycle::log(class), n, verb, noun)
        .map(ProgressLogger::withoutLog)
        .map_err(|message| exceptions::error("java.lang.ArithmeticException", message))
}

// Equivalence: EQP-PROGRESS
/// More forms of `record`. Like that method they tell whether they have printed a line.
pub trait RecordForms {
    /// `add(rec); progress.record(rec);` for an `add` that takes the record. As in Java, a failed
    /// `add` comes without the line for its record, and an unreadable read name fails after `add`.
    fn addAndRecord<T: Borrow<SAMRecord>, E: From<SAMRecordError>>(
        &mut self,
        rec: T,
        add: impl FnOnce(T) -> Result<(), E>,
    ) -> Result<bool, E>;
    /// The same in two calls: `let late = progress.before(&rec); add(rec)?; progress.after(late)?;`
    /// In a loop with a long body the compiler makes a function of the closure for
    /// `addAndRecord`, and the record is moved once more to get there.
    #[must_use = "a line can be due"]
    fn before(&mut self, rec: &SAMRecord) -> Late;
    fn after(&mut self, late: Late) -> Result<bool, SAMRecordError>;
    /// `for (i = 0; i < count; i++) progress.record(chrom, first + i);`
    fn recordRun(&mut self, chrom: &str, first: i32, count: i32);
}

/// Contig, position and name of the read.
type Arguments = (Option<String>, i32, Option<String>);
/// What is left to do for a record after `add`: nothing if it has been counted, because no line is
/// due and its name can be read.
pub type Late = Option<Box<Result<Arguments, SAMRecordError>>>;

/// The arguments of the call in which Java's `record` methods meet, or the error of `getReadName`.
#[cold]
fn late(record: &SAMRecord) -> Box<Result<Arguments, SAMRecordError>> {
    let arguments = record.tryGetReadName().map(|name| {
        let name = name.map(str::to_owned);
        match record.getReferenceName() {
            SAMRecord::NO_ALIGNMENT_REFERENCE_NAME => (None, 0, name),
            chrom => (Some(chrom.to_owned()), record.getAlignmentStart(), name),
        }
    });
    Box::new(arguments)
}

impl RecordForms for AbstractProgressLogger<'_> {
    #[inline]
    fn addAndRecord<T: Borrow<SAMRecord>, E: From<SAMRecordError>>(
        &mut self,
        rec: T,
        add: impl FnOnce(T) -> Result<(), E>,
    ) -> Result<bool, E> {
        // `add` stands here only once, so that the compiler puts it into the loop of the caller.
        let late = self.before(rec.borrow());
        add(rec)?;
        Ok(self.after(late)?)
    }

    #[inline]
    fn before(&mut self, rec: &SAMRecord) -> Late {
        if self.untilReport() != 1 && self.record(rec).is_ok() {
            None
        } else {
            Some(late(rec))
        }
    }

    #[inline]
    fn after(&mut self, late: Late) -> Result<bool, SAMRecordError> {
        let Some(late) = late else { return Ok(false) };
        let (chrom, position, name) = (*late)?;
        Ok(self.recordNamed(chrom.as_deref(), position, name.as_deref()))
    }

    fn recordRun(&mut self, chrom: &str, first: i32, count: i32) {
        if count <= 0 {
            return;
        }
        // Only the first position can lie before the last one of the logger.
        self.recordPosition(Some(chrom), first);
        let mut done = 1;
        while done < count {
            let left = self.untilReport().min(i64::from(count - done));
            done += left as i32;
            // The last of these positions is the only one that a line can show.
            self.recordRepeated(left, Some(chrom), first + (done - 1));
        }
    }
}

/// `progress_logger` for a command that records only positions.
pub fn position_logger(class: &str, n: i32, verb: &str, noun: &str) -> PositionLogger {
    PositionLogger::new(progress_logger(class, n, verb, noun))
}

// Equivalence: EQP-PROGRESS
/// A logger for calls of `record(chrom, position)` only. A line shows nothing of the calls before
/// its own one but their number. So the logger learns of the first call, which starts its clock,
/// and then of those that print a line.
pub struct PositionLogger<P = ProgressLogger> {
    logger: P,
    /// The number of the call, from now on, of which the logger learns.
    next: i64,
    /// The calls that it has to count then.
    count: i64,
}
impl<P: DerefMut<Target = AbstractProgressLogger<'static>>> PositionLogger<P> {
    /// Take a new logger, for which nobody calls `log()`.
    pub fn new(logger: P) -> Self {
        debug_assert_eq!(logger.getCount(), 0, "its period would be unknown");
        Self {
            logger,
            next: 1,
            count: 1,
        }
    }

    /// It tells whether it has printed a line.
    #[inline]
    pub fn recordPosition(&mut self, chrom: Option<&str>, position: i32) -> bool {
        self.next -= 1;
        self.next == 0 && self.report(chrom, position)
    }

    #[cold]
    fn report(&mut self, chrom: Option<&str>, position: i32) -> bool {
        let printed = self.logger.recordRepeated(self.count, chrom, position);
        self.count = self.logger.untilReport();
        self.next = self.count;
        printed
    }

    /// For an `add` that takes the variant, `add(ctx); progress.record(ctx.getContig(),
    /// ctx.getStart());` becomes `let place = progress.place(&ctx); add(ctx)?; place.record();`
    ///
    /// A method that gets `add` as a closure moves the variant once more, which costs more than
    /// everything else here.
    #[inline]
    pub fn place(&mut self, ctx: &VariantContext) -> Place<'_, P> {
        let due = (self.next == 1).then(|| place_of(ctx));
        Place {
            progress: self,
            due,
        }
    }
}

/// A variant that is not counted yet. Nobody else can use the logger meanwhile.
#[must_use = "the variant is not counted yet"]
pub struct Place<'a, P> {
    progress: &'a mut PositionLogger<P>,
    /// Contig and start, if a line is due.
    due: Option<Box<(String, i32)>>,
}
impl<P: DerefMut<Target = AbstractProgressLogger<'static>>> Place<'_, P> {
    /// Count the variant. It tells whether this has printed a line.
    #[inline]
    pub fn record(self) -> bool {
        if self.due.is_some() {
            return self.record_due();
        }
        self.progress.next -= 1;
        false
    }

    #[cold]
    fn record_due(self) -> bool {
        let Self { progress, due } = self;
        due.is_some_and(|place| progress.recordPosition(Some(&place.0), place.1))
    }
}

/// Apart from `place`, so that the compiler puts the comparison there into the loop.
#[cold]
fn place_of(ctx: &VariantContext) -> Box<(String, i32)> {
    Box::new((ctx.getContig().to_owned(), ctx.getStart()))
}

// Equivalence: EQP-PROGRESS
/// A logger that several threads call. In Java these calls are `synchronized`. Here a thread
/// takes the lock only for a record that prints a line.
pub struct SharedProgress<P = ProgressLogger> {
    processed: AtomicI64,
    n: i64,
    /// It learns of the records when a line is due, and of the first one, which starts its clock.
    logger: Mutex<P>,
}
impl<P: DerefMut<Target = AbstractProgressLogger<'static>>> SharedProgress<P> {
    /// Share a new logger.
    pub fn new(logger: P) -> Self {
        debug_assert_eq!(logger.getCount(), 0, "its period would be unknown");
        Self {
            processed: AtomicI64::new(0),
            n: logger.untilReport(),
            logger: Mutex::new(logger),
        }
    }

    #[inline]
    pub fn recordPosition(&self, chrom: Option<&str>, position: i32) {
        self.recordRepeated(1, chrom, position);
    }

    /// `count` calls of `recordPosition` with these arguments, and no call of another thread
    /// between them.
    #[inline]
    pub fn recordRepeated(&self, count: i64, chrom: Option<&str>, position: i32) {
        if count <= 0 {
            return;
        }
        let before = self.processed.fetch_add(count, Ordering::Relaxed);
        if before == 0 || before % self.n + count >= self.n {
            self.report(before + count, chrom, position);
        }
    }

    /// Print the lines up to the count `processed`. A thread that comes late finds that another
    /// one has printed its line, so the counts of the lines ascend.
    #[cold]
    fn report(&self, processed: i64, chrom: Option<&str>, position: i32) {
        let mut logger = self.logger.lock().unwrap_or_else(PoisonError::into_inner);
        let missing = processed - logger.getCount();
        logger.recordRepeated(missing, chrom, position);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::{
        samtools::{
            SamInputResource, SamReader, SamReaderFactory, ValidationStringency,
            util::BlockCompressedOutputStream,
        },
        variant::variantcontext::{Allele, VariantContextBuilder},
    };
    use std::{
        io::Write,
        sync::mpsc::{Receiver, channel},
    };

    /// A logger whose lines arrive as count and position.
    fn logger(n: i32) -> (Box<AbstractProgressLogger<'static>>, Receiver<String>) {
        let (sender, lines) = channel();
        let sink = move |parts: &[&str]| {
            let line = format!("{} {}{}", parts[2].trim(), parts[10], parts[11]);
            sender.send(line).unwrap();
        };
        let logger = AbstractProgressLogger::new("things", "Did", n, sink).unwrap();
        (Box::new(logger.withoutLog()), lines)
    }
    fn all(lines: &Receiver<String>) -> Vec<String> {
        lines.try_iter().collect()
    }
    fn read(chrom: &str, position: i32, name: &str) -> SAMRecord {
        let mut read = SAMRecord::new(None);
        read.setReferenceName(chrom).unwrap();
        read.setAlignmentStart(position);
        read.setReadName(name);
        read
    }

    #[test]
    fn a_record_is_counted_after_the_writer_took_it() {
        let (mut progress, lines) = logger(2);
        for (chrom, position) in [("1", 10), ("1", 2000), ("*", 7), ("*", 8)] {
            let printed = all(&lines).len();
            let result = progress.addAndRecord(read(chrom, position, "r"), |read| {
                // Nothing is printed before the record is written.
                assert_eq!(all(&lines).len(), 0);
                assert_eq!(read.getAlignmentStart(), position);
                Ok::<_, SAMRecordError>(())
            });
            let due = [2000, 8].contains(&position);
            assert_eq!((result.unwrap(), printed), (due, 0));
            match position {
                2000 => assert_eq!(all(&lines), ["2 1:2,000"]),
                8 => assert_eq!(all(&lines), ["4 */*"]),
                _ => assert!(all(&lines).is_empty()),
            }
        }
    }

    #[test]
    fn a_failed_write_prints_no_line() {
        let (mut progress, lines) = logger(1);
        let failed = progress.addAndRecord(read("1", 1, "r"), |_| {
            Err(SAMRecordError::IllegalState("full".into()))
        });
        assert_eq!(failed.unwrap_err().to_string(), "full");
        assert!(all(&lines).is_empty());
        assert_eq!(progress.getCount(), 0);
    }

    /// The error of a name that cannot be read comes behind the writer, whether a line is due or not.
    #[test]
    fn an_unreadable_name_fails_after_the_write() {
        // A BAM file with a record of 38 bytes, without a contig, whose name states 200 bytes.
        let mut blocks = Vec::new();
        let mut file = BlockCompressedOutputStream::new(&mut blocks, None).unwrap();
        file.write_all(b"BAM\x01\0\0\0\0\0\0\0\0").unwrap();
        for n in [38, -1, -1, 200 | 4680 << 16, 4 << 16, 0, -1, -1, 0] {
            file.write_all(&i32::to_le_bytes(n)).unwrap();
        }
        file.write_all(b"read\0\0").unwrap();
        file.close().unwrap();
        drop(file);
        for n in [1, 2] {
            let mut factory = SamReaderFactory::makeDefault();
            factory.setValidationStringency(ValidationStringency::SILENT);
            let mut reader = factory
                .openResource(SamInputResource::ofInputStream(blocks.as_slice()))
                .unwrap();
            let record = reader.iterator().unwrap().next().unwrap().unwrap();
            let (mut progress, lines) = logger(n);
            let mut written = 0;
            let result: Result<_, SAMRecordError> = progress.addAndRecord(record, |_| {
                written += 1;
                Ok(())
            });
            let error = result.unwrap_err();
            assert_eq!(
                error.className(),
                "java.lang.StringIndexOutOfBoundsException"
            );
            assert_eq!((written, progress.getCount()), (1, 0));
            assert!(all(&lines).is_empty());
        }
    }

    /// The name stands in the line from the 1001st step back on, also if the writer has the record.
    #[test]
    fn the_writer_form_names_the_read_like_record() {
        let (mut plain, expected) = logger(1);
        let (mut moved, lines) = logger(1);
        for step in 0..1005 {
            let read = read("1", 5000 - step, &format!("r{step}"));
            assert!(plain.record(&read).unwrap());
            let write = |_| Ok::<_, SAMRecordError>(());
            assert!(moved.addAndRecord(read, write).unwrap());
        }
        let expected = all(&expected);
        assert_eq!(all(&lines), expected);
        assert_eq!(expected[1000], "1,001 1:4,000");
        assert_eq!(expected[1001], "1,002 1:3,999.  Last read name: r1001");
    }

    /// The positions go back more often than the logger allows for reads without naming them.
    #[test]
    fn a_position_logger_prints_the_ordinary_lines() {
        for n in [1, 2, 3, 10, 1000, 5000] {
            let (mut plain, expected) = logger(n);
            let (positions, lines) = logger(n);
            let mut positions = PositionLogger::new(positions);
            for step in 0..4000 {
                let chrom = [Some("1"), Some("22"), None][step as usize / 1500];
                let position = if step % 3 == 0 { step } else { 5000 - step };
                let due = plain.recordPosition(chrom, position);
                assert_eq!(positions.recordPosition(chrom, position), due);
                // The line is there when the call returns.
                assert_eq!(all(&lines), all(&expected), "{n}: {step}");
                if step == 0 {
                    // The first call has started the clock.
                    assert_eq!(positions.logger.getCount(), 1);
                }
            }
            assert!(4000 - positions.logger.getCount() < i64::from(n));
        }
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "its period would be unknown")]
    fn a_position_logger_is_new() {
        let (mut used, _lines) = logger(10);
        used.recordPosition(None, 0);
        PositionLogger::new(used);
    }

    #[test]
    fn a_variant_is_counted_after_the_writer_took_it() {
        let variant = |start| {
            let alleles = ["A", "C"].map(|bases| Allele::create(bases, bases == "A").unwrap());
            VariantContextBuilder::withLocation("test", "7", start, start, alleles)
                .make()
                .unwrap()
        };
        for n in [1, 2, 3] {
            let (logger, lines) = logger(n);
            let mut progress = PositionLogger::new(logger);
            let mut taken = 0;
            for start in 1..=12 {
                let place = progress.place(&variant(start.into()));
                // Now the writer takes the variant, and no line is there yet.
                assert!(all(&lines).is_empty());
                if start % 4 == 0 {
                    // It fails, so the variant is not counted.
                    continue;
                }
                taken += 1;
                let due = taken % n == 0;
                assert_eq!(place.record(), due);
                let line = due.then(|| format!("{taken} 7:{start}"));
                assert_eq!(all(&lines), Vec::from_iter(line));
            }
        }
    }

    /// Also if the logger gets reads as well, whose names it shows after 1000 steps back.
    #[test]
    fn a_run_is_a_call_for_each_base() {
        for n in [1, 3, 10, 1000] {
            let (mut single, expected) = logger(n);
            let (mut run, lines) = logger(n);
            for (chrom, first, count) in [("1", 1, 7), ("1", 8, 0), ("2", 5, 25), ("2", 30, 2971)] {
                for i in 0..count {
                    single.recordPosition(Some(chrom), first + i);
                }
                run.recordRun(chrom, first, count);
                assert_eq!(run.getCount(), single.getCount());
            }
            for step in 0..1200 {
                // The run begins before the read and ends behind it.
                let read = read("2", 50, &format!("r{step}"));
                assert_eq!(run.record(&read), single.record(&read));
                for i in 0..10 {
                    single.recordPosition(Some("2"), 45 + i);
                }
                run.recordRun("2", 45, 10);
            }
            let expected = all(&expected);
            assert_eq!(expected.len(), 16_203 / n as usize);
            assert!(expected.iter().any(|line| line.contains("name: r")));
            assert_eq!(all(&lines), expected);
        }
    }

    #[test]
    #[cfg(debug_assertions)]
    #[should_panic(expected = "its period would be unknown")]
    fn a_shared_logger_is_new() {
        let (mut used, _lines) = logger(10);
        used.recordPosition(None, 0);
        SharedProgress::new(used);
    }

    /// Alone, a thread prints the lines of the ordinary logger.
    #[test]
    fn one_thread_prints_the_ordinary_lines() {
        let (mut plain, expected) = logger(10);
        let (shared, lines) = logger(10);
        let shared = SharedProgress::new(shared);
        for (step, count) in [1, 1, 7, 0, 1, 25, 5, 100, 3].into_iter().enumerate() {
            plain.recordRepeated(count, Some("1"), step as i32);
            shared.recordRepeated(count, Some("1"), step as i32);
        }
        let expected = all(&expected);
        assert_eq!(expected.len(), 14);
        assert_eq!(all(&lines), expected);
    }

    /// Each line comes once, and the counts ascend.
    #[test]
    fn threads_print_every_line_once() {
        let (shared, lines) = logger(7);
        let shared = SharedProgress::new(shared);
        std::thread::scope(|scope| {
            for thread in 0..8 {
                let shared = &shared;
                scope.spawn(move || {
                    for i in 0..5000 {
                        shared.recordRepeated(1 + i % 3, Some("1"), thread);
                    }
                });
            }
        });
        let calls: i64 = (0..5000).map(|i| 1 + i % 3).sum::<i64>() * 8;
        let counts = all(&lines).into_iter().map(|line| {
            let count = line.split(' ').next().unwrap().replace(',', "");
            count.parse::<i64>().unwrap()
        });
        assert!(counts.eq((1..=calls / 7).map(|line| line * 7)));
    }
}
