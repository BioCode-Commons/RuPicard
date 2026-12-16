//! Reading ahead and pull sessions (PLAN-v2 2.2, M11, M12; docs/BOUNDARY.md,
//! "Reading ahead" and "Pull sessions"): the Rust side of
//! `org.rupicard.boot.pull`.
//!
//! A [`Shipment`] brings items with the positions up to which their side
//! effects may be committed. [`Rows`] is a plain loop's source, [`Pull`] an
//! HTSJDK chain whose Picard filters are decided here, by [`Filters`]. Both
//! hand out one item at a time and first commit what belongs to it: output is
//! queued as family 0 effects, before any effect of the caller for that item,
//! and consumption entries go to the caller's counters. Whatever was read
//! beyond the last item handed out is never committed.

use crate::runtime::{self, Stream};
use rupicard_boundary::channel::{Answer, Channel, Fault, Transport};
use rupicard_boundary::session::{self, Step};
use rupicard_boundary::token::Token;
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::{JavaString, Reader, WireError, Writer};
use std::cell::Cell;
use std::marker::PhantomData;
use std::ops::Range;

/// What follows the items of a shipment.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Tail {
    /// The next request continues.
    More,
    /// The source has ended.
    End,
    /// The next request raises.
    Threw,
}

/// A call Java recorded instead of printing.
#[derive(Clone, Debug, PartialEq, Eq)]
enum Printed {
    Print(Stream, JavaString),
    Println(Stream, JavaString),
    Newline(Stream),
    Flush(Stream),
}

/// One entry of a consumption log: a record the filters were asked about.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Consumed {
    /// 0 for a record that passed, else the Picard filter that rejected it.
    pub filter: u8,
    /// The filter's values at the rejection. None when evaluating them threw
    /// (the Throwable then follows) and for filters without values.
    pub values: Option<Vec<i32>>,
}

#[derive(Clone, Debug)]
struct Item {
    printed: usize,
    consumed: usize,
    bytes: Range<usize>,
}

/// Items with their commit positions.
#[derive(Clone, Debug)]
struct Shipment {
    tail: Tail,
    printed: std::vec::IntoIter<Printed>,
    consumed: std::vec::IntoIter<Consumed>,
    /// Entries handed out so far.
    printed_done: usize,
    consumed_done: usize,
    items: Vec<Item>,
    next: usize,
    bytes: Vec<u8>,
}

fn malformed(what: String) -> Fault {
    Fault::Internal(format!("malformed shipment: {what}"))
}

impl Shipment {
    fn empty() -> Shipment {
        Shipment {
            tail: Tail::More,
            printed: Vec::new().into_iter(),
            consumed: Vec::new().into_iter(),
            printed_done: 0,
            consumed_done: 0,
            items: Vec::new(),
            next: 0,
            bytes: Vec::new(),
        }
    }

    /// Reads a shipment; `valued` says for each filter whether its
    /// rejections carry values.
    fn read(r: &mut Reader<'_>, valued: &[bool]) -> Result<Shipment, Fault> {
        let tail = match r.u8()? {
            0 => Tail::More,
            1 => Tail::End,
            2 => Tail::Threw,
            t => return Err(malformed(format!("tail {t}"))),
        };
        let n = r.count(2)?;
        let mut printed = Vec::with_capacity(n);
        for _ in 0..n {
            let s = match r.u8()? {
                1 => Stream::Out,
                2 => Stream::Err,
                s => return Err(malformed(format!("stream {s}"))),
            };
            printed.push(match r.u8()? {
                0 => Printed::Print(s, r.java()?),
                1 => Printed::Println(s, r.java()?),
                2 => Printed::Newline(s),
                3 => Printed::Flush(s),
                k => return Err(malformed(format!("printed call {k}"))),
            });
        }
        let entries = r.count(0)?;
        let len = r.count(1)?;
        let mut log = Reader::new(r.bytes(len)?);
        let mut consumed = Vec::with_capacity(entries.min(len));
        for _ in 0..entries {
            let filter = log.u8()?;
            let values = if filter > 0 {
                match valued.get(usize::from(filter) - 1) {
                    None => return Err(malformed(format!("consumption by filter {filter}"))),
                    Some(false) => None,
                    Some(true) => read_values(&mut log)?,
                }
            } else {
                None
            };
            consumed.push(Consumed { filter, values });
        }
        log.end()?;
        let n = r.count(12)?;
        let mut items = Vec::with_capacity(n);
        let (mut at, mut p, mut c) = (0usize, 0usize, 0usize);
        for _ in 0..n {
            let (ip, ic, len) = (r.count(0)?, r.count(0)?, r.count(0)?);
            if ip < p || ip > printed.len() || ic < c || ic > consumed.len() {
                return Err(malformed(format!("positions {ip}, {ic} after {p}, {c}")));
            }
            (p, c) = (ip, ic);
            items.push(Item {
                printed: ip,
                consumed: ic,
                bytes: at..at + len,
            });
            at += len;
        }
        let bytes = r.rest().to_vec();
        if bytes.len() != at {
            return Err(malformed(format!("{} item bytes, not {at}", bytes.len())));
        }
        Ok(Shipment {
            tail,
            printed: printed.into_iter(),
            consumed: consumed.into_iter(),
            printed_done: 0,
            consumed_done: 0,
            items,
            next: 0,
            bytes,
        })
    }

    /// Refuses a shipment beyond the caps that were asked for: it ends with
    /// the item that reaches one of them.
    fn within(self, items: u32, bytes: u32) -> Result<Shipment, Fault> {
        let n = self.items.len();
        if n > items as usize {
            return Err(malformed(format!("{n} items, the cap is {items}")));
        }
        let before = self.items.last().map_or(0, |last| last.bytes.start);
        if n > 0 && before >= bytes as usize {
            return Err(malformed(format!(
                "{before} bytes before the last item, the cap is {bytes}"
            )));
        }
        Ok(self)
    }

    /// Commits up to these positions.
    fn commit<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        printed: usize,
        consumed: usize,
        count: &mut dyn FnMut(Consumed),
    ) -> Result<(), Fault> {
        for p in self.printed.by_ref().take(printed - self.printed_done) {
            match p {
                Printed::Print(s, t) => runtime::print(ch, s, &Value::Str(t))?,
                Printed::Println(s, t) => runtime::println(ch, s, &Value::Str(t))?,
                Printed::Newline(s) => runtime::newline(ch, s)?,
                Printed::Flush(s) => runtime::flush(ch, s)?,
            }
        }
        self.printed_done = printed;
        for c in self.consumed.by_ref().take(consumed - self.consumed_done) {
            count(c);
        }
        self.consumed_done = consumed;
        Ok(())
    }

    /// Commits what belongs to the next item and returns its index.
    fn advance<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        count: &mut dyn FnMut(Consumed),
    ) -> Result<Option<usize>, Fault> {
        let Some(item) = self.items.get(self.next) else {
            return Ok(None);
        };
        let (p, c) = (item.printed, item.consumed);
        self.commit(ch, p, c, count)?;
        self.next += 1;
        Ok(Some(self.next - 1))
    }

    /// Commits everything: the consumer went past the last item.
    fn commit_rest<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        count: &mut dyn FnMut(Consumed),
    ) -> Result<(), Fault> {
        let p = self.printed_done + self.printed.len();
        let c = self.consumed_done + self.consumed.len();
        self.commit(ch, p, c, count)
    }

    fn item(&self, i: usize) -> Reader<'_> {
        Reader::new(&self.bytes[self.items[i].bytes.clone()])
    }
}

fn read_values(log: &mut Reader<'_>) -> Result<Option<Vec<i32>>, Fault> {
    let n = log.i32()?;
    if n == -1 {
        return Ok(None);
    }
    let n = usize::try_from(n).map_err(|_| malformed(format!("{n} values")))?;
    if n > log.remaining() / 4 {
        return Err(malformed(format!("{n} values")));
    }
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        v.push(log.i32()?);
    }
    Ok(Some(v))
}

/// The object of one element of a [`Rows`] batch, or a retained one, as an
/// operation or effect names it (PLAN-v2 M11).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ref {
    /// A handle, valid until released.
    Handle(i64),
    /// A window slot, valid until the next batch of its source.
    Slot {
        /// The source's handle.
        source: i64,
        /// The batch.
        generation: i64,
        /// The position in the batch.
        index: i32,
    },
}

impl Ref {
    /// Writes the reference (`Slots.read`).
    pub fn write(self, w: &mut Writer) {
        match self {
            Ref::Handle(h) => {
                w.u8(0).i64(h);
            }
            Ref::Slot {
                source,
                generation,
                index,
            } => {
                w.u8(1).i64(source).i64(generation).i32(index);
            }
        }
    }
}

/// Objects that effects make (`Slots.made`, L134), named by counting them.
///
/// Java keeps those of one effect log: no cap counts what they hold, so the
/// first object of a later log drops them (L281, L283). What an element needs
/// of them stands in one [`Made::group`], whose effects stay in one log.
#[derive(Debug)]
pub struct Made {
    source: i64,
    service: u8,
    clear: u8,
    /// The call that makes the objects counted in `n`.
    call: u64,
    n: i32,
    /// Whether Java may still hold some.
    held: bool,
}

impl Made {
    /// The slots behind the handle `source`, which an operation of `service`
    /// has made. `clear` is its effect that empties them: `i64 source`.
    pub fn new(source: i64, service: u8, clear: u8) -> Made {
        Made {
            source,
            service,
            clear,
            call: 0,
            n: 0,
            held: false,
        }
    }

    /// The handle of the slots.
    pub fn handle(&self) -> i64 {
        self.source
    }

    /// Runs `f`, which makes objects and uses them. Their names end with it.
    /// A call that `f` makes ends them earlier, at the next object made after
    /// it: one that is needed beyond that gets a handle before, also one from
    /// which the next is made. Without it the run ends with exit 70, whatever
    /// the input is.
    pub fn group<T: Transport, R>(
        &mut self,
        ch: &mut Channel<T>,
        f: impl FnOnce(&mut Channel<T>, &mut Group<'_>) -> Result<R, Fault>,
    ) -> Result<R, Fault> {
        ch.together(|ch| f(ch, &mut Group(self)))
    }

    /// The name of an object that the operation called last has put into the
    /// slots, by its place among them. It ends at the next object made.
    pub fn by_call<T: Transport>(&mut self, ch: &Channel<T>, index: i32) -> Ref {
        self.held = true;
        Ref::Slot {
            source: self.source,
            generation: ch.last_call() as i64,
            index,
        }
    }

    /// Queues the effect that empties the slots, if there is anything in them.
    /// A loop does it before it asks for a batch, so that the objects don't
    /// stay in the heap beside the new one.
    pub fn clear<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if !std::mem::take(&mut self.held) {
            return Ok(());
        }
        let source = self.source;
        ch.effect(self.service, self.clear, |w| {
            w.i64(source);
            Ok(())
        })
    }
}

/// What makes objects inside of a [`Made::group`].
#[derive(Debug)]
pub struct Group<'a>(&'a mut Made);

/// The name of an object that an effect makes. It can't leave its group:
///
/// ```compile_fail,E0521
/// # use rupicard_boundary::channel::{Channel, Fault, Transport};
/// # use rupicard_spi::pull::Made;
/// fn leaves<T: Transport>(made: &mut Made, ch: &mut Channel<T>) -> Result<(), Fault> {
///     let mut last = None;
///     made.group(ch, |ch, made| {
///         last = Some(made.make(ch, 6, |_| Ok(()))?);
///         Ok(())
///     })
/// }
/// ```
#[derive(Clone, Copy, Debug)]
pub struct Name<'a>(Ref, PhantomData<&'a ()>);

impl From<Name<'_>> for Ref {
    fn from(n: Name<'_>) -> Ref {
        n.0
    }
}

impl<'a> Group<'a> {
    /// Queues an effect that makes one object: `i64 source` and the payload.
    pub fn make<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        opcode: u8,
        payload: impl FnOnce(&mut Writer) -> Result<(), WireError>,
    ) -> Result<Name<'a>, Fault> {
        let made = &mut *self.0;
        let call = ch.next_call();
        if made.call != call {
            (made.call, made.n) = (call, 0);
        }
        ch.effect(made.service, opcode, |w| payload(w.i64(made.source)))?;
        let name = Ref::Slot {
            source: made.source,
            generation: call as i64,
            index: made.n,
        };
        made.n += 1;
        made.held = true;
        Ok(Name(name, PhantomData))
    }
}

thread_local! {
    static OPEN: Cell<u32> = const { Cell::new(0) };
}

/// One of the sources open on this thread. What they hold in Java's heap they
/// hold at once, so they share the byte cap (L214). It can't leave the thread
/// that counts it.
#[derive(Debug)]
struct Open(PhantomData<*const ()>);

impl Open {
    fn new() -> Open {
        OPEN.set(OPEN.get() + 1);
        Open(PhantomData)
    }

    /// The part of `bytes` for one source, with `more` about to be opened.
    fn share(bytes: u32, more: u32) -> u32 {
        (bytes / (OPEN.get() + more).max(1)).max(1)
    }
}

impl Drop for Open {
    fn drop(&mut self) {
        OPEN.set(OPEN.get() - 1);
    }
}

/// The elements of a loop `while (it.hasNext()) { x = it.next(); ... }`.
///
/// It stays on the thread that opened it:
///
/// ```compile_fail,E0277
/// fn moves<T: Send>() {}
/// moves::<rupicard_spi::pull::Rows>();
/// ```
pub struct Rows {
    _open: Open,
    service: u8,
    op: u8,
    source: i64,
    records: u32,
    bytes: u32,
    kind: &'static str,
    generation: i64,
    /// The index of the element handed out last, while more may have been
    /// read than was handed out.
    last: Option<i32>,
    shipment: Shipment,
}

impl Rows {
    /// The loop over `source`, whose next batch is the operation
    /// `service.op`; `kind` is the source kind of the tally. `bytes` is the
    /// byte cap of the run: the sources open at once share it.
    pub fn new(
        service: u8,
        op: u8,
        source: i64,
        records: u32,
        bytes: u32,
        kind: &'static str,
    ) -> Rows {
        Rows {
            _open: Open::new(),
            service,
            op,
            source,
            records,
            bytes,
            kind,
            generation: 0,
            last: None,
            shipment: Shipment::empty(),
        }
    }

    /// `hasNext()` and `next()`: the next element and its slot, after what
    /// was printed while it was read is queued. None at the end. An error of
    /// the source comes back here, when the loop reaches it.
    pub fn next<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
    ) -> Result<Option<(Ref, Reader<'_>)>, Fault> {
        loop {
            if let Some(i) = self.shipment.advance(ch, &mut |_| {})? {
                let slot = Ref::Slot {
                    source: self.source,
                    generation: self.generation,
                    index: i as i32,
                };
                self.last = Some(i as i32);
                return Ok(Some((slot, self.shipment.item(i))));
            }
            self.shipment.commit_rest(ch, &mut |_| {})?;
            // from here to the next element nothing is read that the loop has
            // not reached: at the end, and after an error
            self.last = None;
            if self.shipment.tail == Tail::End {
                return Ok(None);
            }
            let bytes = Open::share(self.bytes, 0);
            ch.req().i32(self.records as i32).i32(bytes as i32);
            let mut r = ch.call_ok(self.service, self.op, self.source)?;
            self.generation = r.i64()?;
            self.shipment = Shipment::read(&mut r, &[])?.within(self.records, bytes)?;
            let n = self.shipment.items.len();
            if n > 0 {
                ch.tally_mut().batch(self.kind, n as u64);
            }
        }
    }
}

impl Rows {
    /// Where the loop stands: the element handed out last. Java may have read
    /// further, so an operation whose answer depends on the reader's state
    /// names this position too, whichever element it is about (L102). None
    /// when the reader stands where the loop does: before the first element,
    /// at the end and after an error.
    pub fn position(&self) -> Option<Ref> {
        self.last.map(|index| Ref::Slot {
            source: self.source,
            generation: self.generation,
            index,
        })
    }
}

/// The first-stage columns of a record: effect-free accessors only (M12).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Row {
    /// `getFlags()`.
    pub flags: u16,
    /// `getMappingQuality()`.
    pub mapping_quality: u8,
}

/// What Picard's filters, in list order, say about a record.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// None of them rejects it.
    Pass,
    /// Filter j (from 1) is the first that rejects it.
    Reject(u8),
    /// Filter j raises `new <class>(message)`, if the chain gets there.
    Raise(u8, &'static str, String),
    /// Filter j raises what reading its column raised.
    RaiseCell(u8),
}

/// The outcome of the first stage.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Stage {
    /// Decided.
    Done(Verdict),
    /// Filter j reads the bases.
    Bases(u8),
}

/// The Picard filters of a chain. They see every record of a window, also
/// records the chain never asks about, so a verdict may depend on nothing but
/// the record, and counting happens through [`Consumed`] only.
pub trait Filters {
    /// Judges a record by its first-stage columns.
    fn judge(&mut self, row: Row) -> Stage;

    /// Judges a record whose bases filter `filter` asked for. None: reading
    /// them raised; the filter then raises the same ([`Verdict::RaiseCell`]),
    /// unless it would catch it.
    fn judge_bases(&mut self, row: Row, filter: u8, bases: Option<&[u8]>) -> Verdict;
}

/// How many items the loop takes. Whoever opens a session says it, and there
/// is no default: what the chain builds up on the way to an item is bounded by
/// nothing else, so a pump that works on beyond the last item the loop takes
/// can need any amount of memory.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Take {
    /// At most so many: the loop stops by then (STOP_AFTER). One that goes on
    /// gets the same items, one at a time.
    AtMost(u64),
    /// Until the end, or a place that only the data decide.
    ToTheEnd,
}

/// The limits of a session: W records and L items, each with a byte cap, and
/// the items the loop takes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Limits {
    /// Records read ahead.
    pub window: u32,
    /// Bytes of records read ahead.
    pub window_bytes: u32,
    /// Items per shipment.
    pub items: u32,
    /// Bytes per shipment.
    pub item_bytes: u32,
    /// Items the loop takes.
    pub take: Take,
}

impl Limits {
    /// Writes the limits (`Pull.Limits`) for a session about to be opened: its
    /// bytes are its share beside the sources open already.
    pub fn write(&self, w: &mut Writer) {
        w.i32(self.window as i32)
            .i32(Open::share(self.window_bytes, 1) as i32)
            .i32(self.items as i32)
            .i32(Open::share(self.item_bytes, 1) as i32)
            .i64(match self.take {
                Take::AtMost(n) => i64::try_from(n).unwrap_or(i64::MAX),
                Take::ToTheEnd => -1,
            });
    }

    /// The items the next shipment may hold when the loop has been given
    /// `shipped`.
    fn next_items(&self, shipped: u64) -> u32 {
        match self.take {
            Take::AtMost(n) => {
                let left = n.saturating_sub(shipped).max(1);
                u32::try_from(left).map_or(self.items, |left| left.min(self.items))
            }
            Take::ToTheEnd => self.items,
        }
    }
}

const NEED_VERDICTS: u8 = 1;
const NEED_CELLS: u8 = 2;
const NEED_ITEMS: u8 = 3;
const NEED_THREW: u8 = 4;
const GO: u8 = 0;
const VERDICT: u8 = 1;
const WANT: u8 = 2;
const COLUMN_BASES: u8 = 1;
const RAISE: u8 = 255;

/// A pull session.
///
/// It stays on the thread that opened it:
///
/// ```compile_fail,E0277
/// fn moves<T: Send>() {}
/// moves::<rupicard_spi::pull::Pull>();
/// ```
pub struct Pull {
    _open: Open,
    session: i64,
    limits: Limits,
    /// Items of all shipments so far.
    shipped: u64,
    valued: Vec<bool>,
    shipment: Shipment,
    started: bool,
}

/// What a step of the session brought, copied out of the response.
enum Came {
    Rows(Vec<Row>),
    Cells(Vec<Option<Vec<u8>>>),
    Shipment(Shipment),
}

impl Pull {
    /// Takes the session a family's open operation answered for these limits.
    /// `valued` says for each filter whether its rejections carry values.
    pub fn opened(session: i64, limits: Limits, valued: &[bool]) -> Pull {
        Pull {
            _open: Open::new(),
            session,
            limits,
            shipped: 0,
            valued: valued.to_vec(),
            shipment: Shipment::empty(),
            started: false,
        }
    }

    /// The session id, for tasks on its pump.
    pub fn session(&self) -> i64 {
        self.session
    }

    /// Builds the chain, as stock's constructor call does, and commits what
    /// that printed and consumed.
    pub fn start<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        filters: &mut dyn Filters,
        count: &mut dyn FnMut(Consumed),
    ) -> Result<(), Fault> {
        if self.started {
            return Err(Fault::Internal("pull session started twice".into()));
        }
        self.started = true;
        self.load(ch, filters)?;
        if !self.shipment.items.is_empty() {
            return Err(malformed("items before the chain was used".into()));
        }
        self.shipment.commit_rest(ch, count)
    }

    /// The chain's `hasNext()` and `next()`: commits what they printed and
    /// consumed, then returns the item. None at the end. An error comes back
    /// when the consumer reaches it, after what came before it is committed;
    /// the session stays usable, as the iterator does in stock.
    pub fn next<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        filters: &mut dyn Filters,
        count: &mut dyn FnMut(Consumed),
    ) -> Result<Option<Reader<'_>>, Fault> {
        if !self.started {
            return Err(Fault::Internal("pull session not started".into()));
        }
        loop {
            if let Some(i) = self.shipment.advance(ch, count)? {
                return Ok(Some(self.shipment.item(i)));
            }
            self.shipment.commit_rest(ch, count)?;
            if self.shipment.tail == Tail::End {
                return Ok(None);
            }
            self.load(ch, filters)?;
        }
    }

    /// Ends the session. What was read beyond the last item is dropped.
    pub fn close<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        session::close(ch, self.session)
    }

    /// Resumes the pump until it delivers a shipment, answering its demands.
    fn load<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        filters: &mut dyn Filters,
    ) -> Result<(), Fault> {
        let mut input = Writer::new();
        input.u8(GO);
        let mut rows: Vec<Row> = Vec::new();
        let mut stages: Vec<Stage> = Vec::new();
        // the rows whose cells were asked for, and by which filter
        let mut asked: (u8, Vec<i32>) = (0, Vec::new());
        loop {
            let came = self.step(ch, input.as_bytes())?;
            input = Writer::new();
            match came {
                Came::Shipment(s) => {
                    let n = s.items.len();
                    if n > 0 {
                        ch.tally_mut().batch("pull-items", n as u64);
                    }
                    self.shipped += n as u64;
                    self.shipment = s;
                    return Ok(());
                }
                Came::Rows(r) => {
                    ch.tally_mut().batch("pull-window", r.len() as u64);
                    stages = r.iter().map(|x| filters.judge(*x)).collect();
                    rows = r;
                }
                Came::Cells(cells) => {
                    if cells.len() != asked.1.len() {
                        return Err(malformed(format!("{} cells", cells.len())));
                    }
                    for (i, c) in asked.1.iter().zip(cells) {
                        let i = *i as usize;
                        stages[i] =
                            Stage::Done(filters.judge_bases(rows[i], asked.0, c.as_deref()));
                    }
                }
            }
            // one request per filter that still reads bases, in list order
            let wants = stages.iter().filter_map(|s| match s {
                Stage::Bases(j) => Some(*j),
                Stage::Done(_) => None,
            });
            match wants.min() {
                Some(j) => {
                    let which = |s: &Stage| matches!(s, Stage::Bases(k) if *k == j);
                    asked.0 = j;
                    asked.1 = (0..stages.len())
                        .filter(|i| which(&stages[*i]))
                        .map(|i| i as i32)
                        .collect();
                    input.u8(WANT).u8(j).u8(COLUMN_BASES);
                    input.count(asked.1.len())?;
                    for i in &asked.1 {
                        input.i32(*i);
                    }
                }
                None => verdicts(ch, &mut input, &stages)?,
            }
        }
    }

    fn step<T: Transport>(&self, ch: &mut Channel<T>, input: &[u8]) -> Result<Came, Fault> {
        match session::resume(ch, self.session, input)? {
            Step::Done(_) | Step::TaskDone(_) => {
                Err(Fault::Internal("a pull session ended by itself".into()))
            }
            Step::Need(mut r) => match r.u8()? {
                NEED_ITEMS => Ok(Came::Shipment(
                    Shipment::read(&mut r, &self.valued)?
                        .within(self.limits.next_items(self.shipped), self.limits.item_bytes)?,
                )),
                NEED_VERDICTS => {
                    // a window, and what the chain took before it and has not
                    // asked about: HTSJDK's interval iterator holds one
                    let n = r.count(3)?;
                    let mut flags = Vec::with_capacity(n);
                    for _ in 0..n {
                        flags.push(r.u16()?);
                    }
                    let q = r.bytes(n)?;
                    r.end()?;
                    let row = |(f, q): (u16, &u8)| Row {
                        flags: f,
                        mapping_quality: *q,
                    };
                    Ok(Came::Rows(flags.into_iter().zip(q).map(row).collect()))
                }
                NEED_CELLS => {
                    let n = r.count(5)?;
                    let mut cells = Vec::with_capacity(n);
                    for _ in 0..n {
                        let raised = r.bool()?;
                        let len = r.count(1)?;
                        let b = r.bytes(len)?;
                        cells.push((!raised).then(|| b.to_vec()));
                    }
                    r.end()?;
                    Ok(Came::Cells(cells))
                }
                NEED_THREW => {
                    let t = Token::read(&mut r)?;
                    r.end()?;
                    Err(Fault::Thrown(t))
                }
                k => Err(Fault::Internal(format!("pull session: demand {k}"))),
            },
        }
    }
}

fn verdicts<T: Transport>(
    ch: &mut Channel<T>,
    input: &mut Writer,
    stages: &[Stage],
) -> Result<(), Fault> {
    input.u8(VERDICT);
    input.count(stages.len())?;
    let mut raises = Vec::new();
    for (i, s) in stages.iter().enumerate() {
        let Stage::Done(v) = s else {
            return Err(Fault::Internal("a verdict is missing".into()));
        };
        input.u8(match v {
            Verdict::Pass => 0,
            Verdict::Reject(j) => *j,
            Verdict::Raise(j, class, message) => {
                // the session takes the token over
                let message = JavaString::of(message);
                let arguments = runtime::Arguments::Message(Some(&message));
                let token = runtime::new_throwable(ch, class, arguments)?;
                raises.push((i, *j, token.id));
                RAISE
            }
            Verdict::RaiseCell(j) => {
                raises.push((i, *j, 0));
                RAISE
            }
        });
    }
    input.count(raises.len())?;
    for (i, j, token) in raises {
        input.i32(i as i32).u8(j).i64(token);
    }
    Ok(())
}

/// The session a family's open operation answered, counted in the tally. The
/// caller has written `limits` to the request.
pub fn open<T: Transport>(
    ch: &mut Channel<T>,
    service: u8,
    op: u8,
    handle: i64,
    limits: Limits,
    valued: &[bool],
) -> Result<Pull, Fault> {
    let id = match ch.call(service, op, handle)? {
        Answer::Ok(mut r) => {
            let id = r.i64()?;
            r.end()?;
            id
        }
        Answer::Thrown(t) => return Err(Fault::Thrown(t)),
        Answer::Need { .. } => {
            return Err(Fault::Internal(
                "an open operation answered NEED_INPUT".into(),
            ));
        }
    };
    let mut w = Writer::new();
    w.i64(id);
    let id = session::opened(ch, Reader::new(w.as_bytes()))?;
    Ok(Pull::opened(id, limits, valued))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two printed calls, three entries (one with values), two items.
    fn valid() -> Vec<u8> {
        let mut w = Writer::new();
        w.u8(0);
        w.i32(2).u8(2).u8(1);
        w.str("warning").expect("a short text");
        w.u8(1).u8(3);
        let mut log = Writer::new();
        log.u8(0).u8(1).i32(2).i32(40).i32(60).u8(2);
        w.i32(3).i32(log.as_bytes().len() as i32);
        w.bytes(log.as_bytes());
        w.i32(2);
        w.i32(1).i32(2).i32(3);
        w.i32(2).i32(3).i32(1);
        w.bytes(b"abcd");
        w.as_bytes().to_vec()
    }

    fn read(b: &[u8]) -> Result<Shipment, Fault> {
        Shipment::read(&mut Reader::new(b), &[true, false])
    }

    #[test]
    fn a_shipment_is_read() {
        let s = read(&valid()).expect("a valid shipment");
        assert_eq!(s.tail, Tail::More);
        assert_eq!(
            s.printed.as_slice(),
            [
                Printed::Println(Stream::Err, JavaString::of("warning")),
                Printed::Flush(Stream::Out)
            ]
        );
        let values = |filter, values| Consumed { filter, values };
        assert_eq!(
            s.consumed.as_slice(),
            [
                values(0, None),
                values(1, Some(vec![40, 60])),
                values(2, None)
            ]
        );
        assert_eq!((s.items[0].printed, s.items[0].consumed), (1, 2));
        assert_eq!(s.item(0).rest(), b"abc");
        assert_eq!(s.item(1).rest(), b"d");
    }

    #[test]
    fn a_damaged_shipment_is_refused_or_read_but_never_a_panic() {
        let v = valid();
        for n in 0..v.len() {
            assert!(read(&v[..n]).is_err(), "cut at {n}");
        }
        let mut longer = v.clone();
        longer.push(0);
        assert!(read(&longer).is_err(), "a byte more");
        let mut refused = 0;
        for i in 0..v.len() {
            for b in 0..=255 {
                let mut x = v.clone();
                x[i] = b;
                if let Ok(s) = read(&x) {
                    // what was accepted is consistent
                    (0..s.items.len()).for_each(|i| _ = s.item(i));
                    let last = s.items.last().expect("two items");
                    assert!(last.printed <= s.printed.len() && last.consumed <= s.consumed.len());
                } else {
                    refused += 1;
                }
            }
        }
        assert!(refused > 256 * 30, "{refused} refused");
    }

    #[test]
    fn a_session_ships_what_the_loop_takes_and_then_one_by_one() {
        let limits = |take| Limits {
            window: 7,
            window_bytes: 100,
            items: 10,
            item_bytes: 100,
            take,
        };
        let sizes = |take, n: usize| {
            let (mut all, mut shipped) = (Vec::new(), 0);
            for _ in 0..n {
                all.push(limits(take).next_items(shipped));
                shipped += u64::from(all[all.len() - 1]);
            }
            all
        };
        assert_eq!(sizes(Take::AtMost(25), 5), [10, 10, 5, 1, 1]);
        assert_eq!(sizes(Take::AtMost(0), 2), [1, 1]);
        assert_eq!(sizes(Take::AtMost(u64::MAX), 2), [10, 10]);
        assert_eq!(sizes(Take::ToTheEnd, 2), [10, 10]);
        let written = |take| {
            let mut w = Writer::new();
            limits(take).write(&mut w);
            w.as_bytes()[16..].to_vec()
        };
        assert_eq!(written(Take::AtMost(25)), 25i64.to_le_bytes());
        assert_eq!(written(Take::AtMost(u64::MAX)), i64::MAX.to_le_bytes());
        assert_eq!(written(Take::ToTheEnd), (-1i64).to_le_bytes());
    }

    #[test]
    fn open_sources_share_the_byte_cap() {
        let rows = || Rows::new(1, 2, 3, 4, 1000, "reads");
        let limits = Limits {
            window: 7,
            window_bytes: 1000,
            items: 10,
            item_bytes: 100,
            take: Take::ToTheEnd,
        };
        let written = || {
            let mut w = Writer::new();
            limits.write(&mut w);
            let mut r = Reader::new(w.as_bytes());
            [0; 4].map(|_| r.i32().expect("a limit"))
        };
        assert_eq!(written(), [7, 1000, 10, 100]);
        let first = rows();
        assert_eq!(Open::share(1000, 0), 1000, "one source has all of it");
        assert_eq!(written(), [7, 500, 10, 50], "a session to be opened counts");
        let session = Pull::opened(1, limits, &[]);
        let many: Vec<Rows> = (0..18).map(|_| rows()).collect();
        assert_eq!(Open::share(1000, 0), 50, "twenty");
        assert_eq!(Open::share(7, 0), 1, "never nothing");
        drop(many);
        assert_eq!(Open::share(1000, 0), 500);
        drop((first, session));
        assert_eq!(Open::share(1000, 0), 1000);
    }

    #[test]
    fn a_shipment_beyond_its_caps_is_refused() {
        // items of 3 bytes and 1 byte
        let within = |items, bytes| read(&valid()).expect("valid").within(items, bytes);
        let refused = |r: Result<Shipment, Fault>, why: &str| match r {
            Err(Fault::Internal(m)) => assert!(m.contains(why), "{m}"),
            other => panic!("{other:?}"),
        };
        refused(within(1, 100), "2 items, the cap is 1");
        refused(within(2, 3), "3 bytes before the last item, the cap is 3");
        assert!(within(2, 4).is_ok(), "both caps reached by the last item");
        let one = |len: i32| {
            let mut w = Writer::new();
            w.u8(1).i32(0).i32(0).i32(0);
            w.i32(1).i32(0).i32(0).i32(len);
            w.bytes(&vec![7; len as usize]);
            w.as_bytes().to_vec()
        };
        let large = read(&one(1000)).expect("valid").within(1, 1);
        assert!(large.is_ok(), "a single item may exceed the byte cap");
    }

    #[test]
    fn random_shipments_are_refused_or_read_but_never_a_panic() {
        let mut x = 0x2545_F491_4F6C_DD1D_u64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let (mut accepted, mut with_items) = (0, 0);
        for round in 0..400_000 {
            // random bytes, small ones often; and a valid shipment damaged
            // in up to four places
            let mut byte = || match next() {
                v if v.is_multiple_of(4) => (v >> 8) as u8,
                v => (v >> 8) as u8 % 5,
            };
            let b: Vec<u8> = if round % 2 == 0 {
                (0..byte() % 64).map(|_| byte()).collect()
            } else {
                let mut b = valid();
                for _ in 0..byte() % 5 {
                    let at = usize::from(byte()) * 256 + usize::from(byte());
                    let n = b.len();
                    b[at % n] = byte();
                }
                b
            };
            if let Ok(s) = read(&b) {
                accepted += 1;
                with_items += usize::from(!s.items.is_empty());
                (0..s.items.len()).for_each(|i| _ = s.item(i));
                let _ = s.within(7, 64);
            }
        }
        assert!(
            accepted > 1000 && with_items > 10,
            "the generator reaches valid shipments ({accepted}, {with_items} with items)"
        );
    }
}
