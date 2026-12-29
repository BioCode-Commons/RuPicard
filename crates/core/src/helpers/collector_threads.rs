//! Runs the collectors of one pass on threads of their own while the calling thread reads.
//!
//! A collector shares nothing with the others, but it holds `Rc` and cannot leave its thread. So
//! the thread that will run it makes it from a [`CollectorSource`]. The calling thread leads: it
//! sends one request after the other and waits for the answer, except for batches of records,
//! which all threads read at the same time. EQP-COLLECTOR-THREADS in docs/EQUIVALENCES.md says why
//! the result is that of a single thread.

use crate::{
    helpers::exceptions,
    picard::{
        analysis::single_pass_sam_program::{Collectors, SinglePassCollector},
        cmdline::command_line_program::NativeResult,
        util::r_executor::ScriptDirectory,
    },
};
use ruhtsjdk::htsjdk::samtools::{
    PackedRecords, RecordUnpacker, SAMFileHeader, SAMRecord, SAMTag,
    reference::ReferenceSequence,
    util::{
        held_messages::{self, HeldMessage, Hold},
        parallelism::{self, Reservation},
    },
};
use std::{
    any::Any,
    collections::VecDeque,
    error::Error,
    panic::{AssertUnwindSafe, catch_unwind, resume_unwind},
    sync::{
        Arc, Mutex, MutexGuard, PoisonError,
        atomic::{AtomicBool, Ordering},
        mpsc::{Receiver, Sender, SyncSender, channel, sync_channel},
    },
    thread::{Builder, Scope},
};

/// What a collector is made from, on the thread that will run it.
pub trait CollectorSource: Sync {
    fn collector(&self) -> NativeResult<Box<dyn SinglePassCollector + '_>>;
    /// The time that a record takes, in any unit. It only decides which collectors share a thread.
    fn cost(&self) -> u32;
}

/// A batch ends when it has this number of records. It costs a few wake-ups and some memory. The
/// tests need several batches.
const RECORDS: usize = if cfg!(test) { 256 } else { 4096 };
/// Long reads end a batch before, when it has this number of bases.
const BASES: i64 = 1 << 19;
/// Batches that wait for a thread before the calling thread stops reading.
const WAITING: usize = 8;
/// That of the main thread.
const STACK: usize = 8 << 20;

enum Records {
    /// Each thread makes records of its own from it. They take little time to move to the thread,
    /// also if its CPU has another cache than that of the reader.
    Packed(PackedRecords),
    /// All threads read the same records. For those that cannot be packed, and for damaged ones,
    /// which tell only the first getter so.
    Shared(Vec<SAMRecord>),
}
impl Records {
    fn len(&self) -> usize {
        match self {
            Self::Packed(records) => records.len(),
            Self::Shared(records) => records.len(),
        }
    }
}

/// Consecutive records with the same reference sequence. Nobody changes them after this.
struct Batch {
    /// The number of the first record in the input.
    first: u64,
    records: Records,
    reference: Option<Arc<ReferenceSequence>>,
}

enum Request {
    Make(usize),
    Setup(usize, Arc<SAMFileHeader>),
    /// Pass a batch to all collectors of the thread. There is no answer.
    Accept(Arc<Batch>),
    /// Pass the first records of a batch to one collector. The answer is its failure.
    AcceptOne(usize, Arc<Batch>, usize),
    /// The first failure in the batches so far.
    Status,
    Finish(usize),
}

pub(super) enum Cause {
    Error(Box<dyn Error + Send + Sync>),
    Panic(Box<dyn Any + Send>),
}
impl Cause {
    pub(super) fn raise(self) -> Box<dyn Error> {
        match self {
            Self::Error(error) => error,
            Self::Panic(panic) => resume_unwind(panic),
        }
    }
}
/// Runs a step of a collector. An error leaves the thread as the exception that it stands for, or
/// as its text if it has no class; `uncaught::describe` prints the same for both.
pub(super) fn attempt<T>(step: impl FnOnce() -> NativeResult<T>) -> Result<T, Cause> {
    match catch_unwind(AssertUnwindSafe(step)) {
        Ok(Ok(value)) => Ok(value),
        Ok(Err(error)) => Err(Cause::Error(match exceptions::throwable(&*error) {
            Some(exception) => exception.into(),
            None => error.to_string().into(),
        })),
        Err(panic) => Err(Cause::Panic(panic)),
    }
}

/// A call on a single thread, in the order of the calls: the number of the record, and 0 for the
/// reader that gives it, or 1 more than the place in the program list for a collector.
type Call = (u64, usize);
/// Behind all calls.
const LAST: Call = (u64::MAX, usize::MAX);

/// A failure of `acceptRead`.
struct Failure {
    record: u64,
    position: usize,
    cause: Cause,
}
impl Failure {
    fn call(&self) -> Call {
        (self.record, self.position + 1)
    }
}

/// What the threads of the collectors tell while they work on a batch.
// Equivalence: EQP-COLLECTOR-THREADS
#[derive(Default)]
pub struct Reports {
    /// Whether a collector has failed.
    failed: AtomicBool,
    messages: Mutex<Vec<(Call, HeldMessage)>>,
}

enum Answer {
    Done(Result<(), Cause>),
    /// The value of `usesNoRefReads`.
    Ready(Result<bool, Cause>),
    Status(Option<Failure>),
}

// Equivalence: EQP-COLLECTOR-THREADS
/// The part of the work that one thread does.
struct Share<'a> {
    /// The places of its collectors in the program list, in ascending order.
    positions: Vec<usize>,
    sources: Vec<&'a dyn CollectorSource>,
    input: &'a str,
    reports: &'a Reports,
}
impl Share<'_> {
    fn index(&self, position: usize) -> usize {
        let index = self.positions.binary_search(&position);
        index.expect("a request goes to the thread of the collector")
    }
    fn serve(&self, requests: Receiver<Request>, answers: Sender<Answer>) {
        let mut collectors: Vec<Box<dyn SinglePassCollector + '_>> = Vec::new();
        let mut failure: Option<Failure> = None;
        let mut own = RecordUnpacker::new();
        let mut messages = Vec::new();
        for request in requests {
            let answer = match request {
                Request::Make(position) => Answer::Done(attempt(|| {
                    collectors.push(self.sources[self.index(position)].collector()?);
                    Ok(())
                })),
                Request::Setup(position, header) => Answer::Ready(attempt(|| {
                    let collector = &mut collectors[self.index(position)];
                    collector.setup(&header, self.input)?;
                    Ok(collector.usesNoRefReads())
                })),
                Request::Accept(batch) => {
                    if failure.is_none() {
                        let end = batch.records.len();
                        failure = accept(
                            &mut collectors,
                            &self.positions,
                            &mut own,
                            &batch,
                            end,
                            &mut messages,
                        );
                        self.reports.add(&mut messages);
                        if failure.is_some() {
                            self.reports.failed.store(true, Ordering::Relaxed);
                        }
                    }
                    continue;
                }
                Request::AcceptOne(position, batch, end) => {
                    let collector = &mut collectors[self.index(position)..][..1];
                    let failure =
                        accept(collector, &[position], &mut own, &batch, end, &mut messages);
                    self.reports.add(&mut messages);
                    Answer::Status(failure)
                }
                Request::Status => Answer::Status(failure.take()),
                Request::Finish(position) => {
                    Answer::Done(attempt(|| collectors[self.index(position)].finish()))
                }
            };
            if answers.send(answer).is_err() {
                return;
            }
        }
    }
}

// Equivalence: EQP-COLLECTOR-THREADS
/// Passes the records before `end` to the collectors. After a failure the later collectors get
/// only the records before it, which are those that they would have got. What the collectors want
/// to print goes to `messages`.
fn accept(
    collectors: &mut [Box<dyn SinglePassCollector + '_>],
    positions: &[usize],
    own: &mut RecordUnpacker,
    batch: &Batch,
    end: usize,
    messages: &mut Vec<(Call, HeldMessage)>,
) -> Option<Failure> {
    let reference = batch.reference.as_deref();
    let prints = collectors.iter().any(|c| c.printsInAcceptRead());
    let held = prints.then(held_messages::hold);
    let mut take = |record: usize, collector: usize| {
        if let Some(held) = &held {
            let call = (batch.first + record as u64, positions[collector] + 1);
            messages.extend(held.take().into_iter().map(|message| (call, message)));
        }
    };
    let (mut record, mut collector) = (0, 0);
    let result = attempt(|| {
        while record < end {
            collector = 0;
            let read = match &batch.records {
                Records::Packed(records) => own.unpack(records, record),
                Records::Shared(records) => &records[record],
            };
            while collector < collectors.len() {
                collectors[collector].acceptRead(read, reference)?;
                take(record, collector);
                collector += 1;
            }
            record += 1;
        }
        Ok(())
    });
    result.err().map(|cause| {
        take(record, collector);
        Failure {
            record: batch.first + record as u64,
            position: positions[collector],
            cause,
        }
    })
}

impl Reports {
    fn messages(&self) -> MutexGuard<'_, Vec<(Call, HeldMessage)>> {
        self.messages.lock().unwrap_or_else(PoisonError::into_inner)
    }
    fn add(&self, messages: &mut Vec<(Call, HeldMessage)>) {
        if !messages.is_empty() {
            self.messages().append(messages);
        }
    }
}

struct Worker {
    requests: SyncSender<Request>,
    answers: Receiver<Answer>,
}
impl Worker {
    fn send(&self, request: Request) {
        self.requests.send(request).expect("the thread is alive");
    }
    fn answer(&self) -> Answer {
        self.answers.recv().expect("the thread is alive")
    }
    fn status(&self) -> Option<Failure> {
        match self.answer() {
            Answer::Status(failure) => failure,
            _ => unreachable!("the request asks for a failure"),
        }
    }
}

// Equivalence: EQP-COLLECTOR-THREADS
/// The collectors of a pass, seen from the calling thread.
pub struct CollectorThreads<'a> {
    workers: Vec<Worker>,
    /// The worker of each collector.
    places: Vec<usize>,
    reports: &'a Reports,
    silent: bool,
    /// The number of records so far.
    count: u64,
    records: Records,
    /// Their bases.
    bases: i64,
    /// Whether a getter of one of them fails once and then succeeds.
    damaged: bool,
    /// The reference of `records`.
    reference: Option<Arc<ReferenceSequence>>,
    /// The last sequence that was copied.
    contig: Option<Arc<ReferenceSequence>>,
    /// The batches that a thread may still read, oldest first.
    sent: VecDeque<Arc<Batch>>,
    /// The memory of packed batches that all threads have read.
    empty: Vec<PackedRecords>,
    /// While the calling thread reads, what the reader wants to print.
    held: Option<Hold>,
    /// The same, each with the record that the reader was about to give, and what the collectors
    /// want to print. A single thread prints this only if no collector fails in a call before.
    messages: Vec<(Call, HeldMessage)>,
    /// The first failure, once it is known.
    failure: Option<Failure>,
    /// Gives a packed record back.
    unpacker: RecordUnpacker,
    /// The threads of RuHTSJDK and these together are no more than the process may use.
    _reserved: Reservation,
}

/// The collectors for each of at most `threads` threads: the most expensive one goes first, each to
/// the thread with the least work so far. More threads than the total divided by the highest cost
/// would only wait for the most expensive collector.
fn groups(costs: &[u32], threads: usize) -> Vec<Vec<usize>> {
    let mut order: Vec<_> = (0..costs.len()).collect();
    order.sort_by_key(|&position| std::cmp::Reverse(costs[position]));
    let highest = costs.iter().copied().max().unwrap_or(0).max(1);
    let useful = costs.iter().sum::<u32>().div_ceil(highest).max(1) as usize;
    let mut groups = vec![(0, Vec::new()); threads.min(useful).min(costs.len())];
    for position in order {
        if let Some((load, group)) = groups.iter_mut().min_by_key(|(load, _)| *load) {
            *load += costs[position];
            group.push(position);
        }
    }
    let mut groups: Vec<_> = groups.into_iter().map(|(_, group)| group).collect();
    groups.iter_mut().for_each(|group| group.sort_unstable());
    groups
}

impl<'a> CollectorThreads<'a> {
    /// Starts at most `threads` threads. It returns `None` if one of them cannot be started; no
    /// collector exists then. `silent` tells that the reader does not validate the records.
    pub fn start<'scope>(
        scope: &'scope Scope<'scope, '_>,
        sources: &'scope [impl CollectorSource],
        threads: usize,
        input: &'scope str,
        reports: &'a Reports,
        silent: bool,
    ) -> Option<Self>
    where
        'a: 'scope,
    {
        let costs: Vec<_> = sources.iter().map(CollectorSource::cost).collect();
        let mut places = vec![0; sources.len()];
        let mut workers = Vec::new();
        for positions in groups(&costs, threads) {
            for &position in &positions {
                places[position] = workers.len();
            }
            let share = Share {
                sources: positions.iter().map(|&p| &sources[p] as _).collect(),
                positions,
                input,
                reports,
            };
            let (requests, received) = sync_channel(WAITING);
            let (reply, answers) = channel();
            let scripts = ScriptDirectory::current();
            // A panic names its thread.
            let thread = Builder::new().name("main".to_owned()).stack_size(STACK);
            let started = thread.spawn_scoped(scope, move || {
                let _scripts = ScriptDirectory::set(scripts);
                share.serve(received, reply);
            });
            started.ok()?;
            workers.push(Worker { requests, answers });
        }
        Some(Self {
            _reserved: parallelism::reserve(workers.len()),
            workers,
            places,
            reports,
            silent,
            count: 0,
            records: Records::Packed(PackedRecords::new()),
            bases: 0,
            damaged: false,
            reference: None,
            contig: None,
            sent: VecDeque::new(),
            empty: Vec::new(),
            held: None,
            failure: None,
            messages: Vec::new(),
            unpacker: RecordUnpacker::new(),
        })
    }

    /// Makes the collectors in the order of the program list.
    pub fn make(&self) -> NativeResult<()> {
        (0..self.places.len()).try_for_each(|position| self.request(position, Request::Make))
    }

    fn request(&self, position: usize, request: impl FnOnce(usize) -> Request) -> NativeResult<()> {
        let worker = &self.workers[self.places[position]];
        worker.send(request(position));
        match worker.answer() {
            Answer::Done(result) => result.map_err(Cause::raise),
            _ => unreachable!("a step has a result"),
        }
    }

    /// Adds a packed copy of a record to the batch, if possible.
    fn pack(&mut self, record: &SAMRecord) -> bool {
        match &mut self.records {
            Records::Packed(records) => records.push(record),
            Records::Shared(_) => false,
        }
    }

    /// Adds a record to a batch that all threads will share.
    fn share(&mut self, record: SAMRecord) -> NativeResult<()> {
        if let Records::Packed(_) = self.records {
            self.send()?;
            self.records = Records::Shared(Vec::new());
        }
        if let Records::Shared(records) = &mut self.records {
            records.push(record);
        }
        Ok(())
    }

    /// Adds a record of which nobody has checked that its tags and its CIGAR can be decoded.
    /// Damage is reported to the first getter only, so the batch needs the record as it was.
    fn check(&mut self, record: SAMRecord) -> NativeResult<()> {
        let untouched = (!self.pack(&record)).then(|| record.clone());
        // Any getter of a tag meets the damage of all of them.
        let damaged = record.getAttribute(SAMTag::CG).is_err() || record.getCigarOrNull().is_err();
        match (untouched, damaged) {
            (None, false) => (),
            (Some(_), false) => self.share(record)?,
            (Some(untouched), true) => self.share(untouched)?,
            (None, true) => {
                if let Records::Packed(records) = &mut self.records {
                    let last = records.len() - 1;
                    let untouched = self.unpacker.unpack(records, last).clone();
                    records.pop();
                    self.share(untouched)?;
                }
            }
        }
        // `share` has sent the records before the damaged one.
        self.damaged |= damaged;
        Ok(())
    }

    /// Ends the current batch.
    fn batch(&mut self) -> Arc<Batch> {
        let mut read = 0;
        while self.sent.front().is_some_and(|b| Arc::strong_count(b) == 1) {
            if let Some(batch) = self.sent.pop_front().and_then(Arc::into_inner) {
                read = batch.first + batch.records.len() as u64;
                if let Records::Packed(mut records) = batch.records {
                    records.clear();
                    self.empty.push(records);
                }
            }
        }
        // A thread that fails says so before it gives the batch back.
        if !self.reports.failed.load(Ordering::Relaxed) {
            self.print((read, 0));
        }
        let next = Records::Packed(self.empty.pop().unwrap_or_default());
        let records = std::mem::replace(&mut self.records, next);
        let batch = Arc::new(Batch {
            first: self.count - records.len() as u64,
            records,
            reference: self.reference.clone(),
        });
        self.sent.push_back(batch.clone());
        self.bases = 0;
        batch
    }

    /// Passes the current batch on.
    fn send(&mut self) -> NativeResult<()> {
        if self.records.len() == 0 {
            return Ok(());
        }
        let batch = self.batch();
        if !std::mem::take(&mut self.damaged) {
            for worker in &self.workers {
                worker.send(Request::Accept(batch.clone()));
            }
            return Ok(());
        }
        // Whoever asks a damaged record first gets the error. So one collector after the other
        // gets the batch, and each record is asked in the order of a single thread.
        self.failure = self.first_failure();
        if self.failure.is_none() {
            let mut end = batch.records.len();
            for (position, &place) in self.places.iter().enumerate() {
                let worker = &self.workers[place];
                worker.send(Request::AcceptOne(position, batch.clone(), end));
                if let Some(failure) = worker.status() {
                    end = (failure.record - batch.first) as usize;
                    self.failure = Some(failure);
                }
            }
        }
        if self.failure.is_some() {
            return Err(Self::stop());
        }
        Ok(())
    }

    /// Ends the reading. `complete` raises the failure itself.
    fn stop() -> Box<dyn Error> {
        "A collector has failed".into()
    }

    /// Waits for the batches so far.
    fn first_failure(&self) -> Option<Failure> {
        for worker in &self.workers {
            worker.send(Request::Status);
        }
        let failures: Vec<_> = self.workers.iter().filter_map(Worker::status).collect();
        failures.into_iter().min_by_key(|f| (f.record, f.position))
    }

    /// Notes for which record the reader has printed something.
    fn listen(&mut self) {
        let new = self.held.as_ref().map(Hold::take).unwrap_or_default();
        self.messages.extend(new.into_iter().map(|message| {
            let record = if message.is_early() { 0 } else { self.count };
            ((record, 0), message)
        }));
    }

    /// Prints what a single thread has printed at the end of this call.
    fn print(&mut self, end: Call) {
        self.messages.append(&mut self.reports.messages());
        // Those of a call come from one thread and keep their order.
        self.messages.sort_by_key(|&(call, _)| call);
        let printed = self.messages.partition_point(|&(call, _)| call <= end);
        for (_, message) in self.messages.drain(..printed) {
            message.print();
        }
    }

    /// Makes `reference` that of the next record.
    fn turn_to(&mut self, reference: Option<&ReferenceSequence>) -> NativeResult<()> {
        let same = |a: &ReferenceSequence, b: &ReferenceSequence| {
            a.getContigIndex() == b.getContigIndex() && a.getName() == b.getName()
        };
        match (self.reference.as_deref(), reference) {
            (None, None) => return Ok(()),
            (Some(a), Some(b)) if same(a, b) => return Ok(()),
            _ => (),
        }
        self.send()?;
        self.reference = reference.map(|new| {
            let copy = self.contig.take().filter(|old| same(old, new));
            let copy = copy.unwrap_or_else(|| {
                Arc::new(ReferenceSequence::new(
                    new.getName(),
                    new.getContigIndex(),
                    new.getBases(),
                ))
            });
            self.contig.insert(copy).clone()
        });
        Ok(())
    }
}

impl Drop for CollectorThreads<'_> {
    /// After a panic of the calling thread the messages may tell its reason.
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.listen();
            self.held = None;
            self.print(LAST);
        }
    }
}

impl Collectors for CollectorThreads<'_> {
    fn setup(&mut self, header: &Arc<SAMFileHeader>, _input: &str) -> NativeResult<bool> {
        let mut all_records = false;
        for (position, &place) in self.places.iter().enumerate() {
            let worker = &self.workers[place];
            worker.send(Request::Setup(position, header.clone()));
            match worker.answer() {
                Answer::Ready(result) => all_records |= result.map_err(Cause::raise)?,
                _ => unreachable!("setup has a result"),
            }
        }
        self.held = Some(held_messages::hold());
        Ok(all_records)
    }

    fn accept(
        &mut self,
        record: SAMRecord,
        reference: Option<&ReferenceSequence>,
    ) -> NativeResult<()> {
        self.listen();
        self.turn_to(reference)?;
        let bases = i64::from(record.getReadLength());
        // The validation asks for the tags of every record, but for the CIGAR only if the read has
        // bases.
        if self.silent || bases == 0 {
            self.check(record)?;
        } else if !self.pack(&record) {
            self.share(record)?;
        }
        self.count += 1;
        self.bases += bases;
        if self.records.len() == RECORDS || self.bases >= BASES {
            self.send()?;
            if self.reports.failed.load(Ordering::Relaxed) {
                return Err(Self::stop());
            }
        }
        Ok(())
    }

    fn complete(&mut self) -> NativeResult<()> {
        if self.failure.is_none() && self.send().is_ok() {
            self.failure = self.first_failure();
        }
        // The reader is closed now, and has printed all that it had to say.
        self.listen();
        self.held = None;
        let failure = self.failure.take();
        self.print(failure.as_ref().map_or(LAST, Failure::call));
        self.messages.clear();
        failure.map_or(Ok(()), |failure| Err(failure.cause.raise()))
    }

    fn finish(&mut self) -> NativeResult<()> {
        (0..self.places.len()).try_for_each(|position| self.request(position, Request::Finish))
    }
}

#[cfg(test)]
mod tests {
    use super::groups;

    #[test]
    fn groups_share_the_cost() {
        assert_eq!(groups(&[5, 1, 9, 3], 2), [vec![2], vec![0, 1, 3]]);
        assert_eq!(groups(&[5, 1, 9, 5], 8), [vec![2], vec![0, 1], vec![3]]);
        assert_eq!(groups(&[2, 2, 2], 8), [vec![0], vec![1], vec![2]]);
        assert_eq!(groups(&[3, 0, 1], 1), [vec![0, 1, 2]]);
        assert_eq!(groups(&[0], 4), [vec![0]]);
    }
}
