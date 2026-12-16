//! Service family 15, Tests (PLAN-v1 3.4): hooks for the boundary
//! self-tests. Java enables them only with `-Drupicard.selftest=true`;
//! otherwise every call and effect of this family is a PROTOCOL error. Java
//! side: `org.rupicard.boot.svc.Family15`.

use crate::pull::Rows;
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::session::{self, Step};
use rupicard_boundary::wire::{JavaString, Reader};

/// The family number.
pub const SERVICE: u8 = 15;

/// Answers the request payload; counts an execution.
pub const OP_ECHO: u8 = 0;
/// Answers n bytes of one value; counts an execution.
pub const OP_SIZED: u8 = 1;
/// Executions and session finally-block runs.
pub const OP_COUNTERS: u8 = 2;
/// Raises a JDK Throwable chain.
pub const OP_THROW: u8 = 3;
/// Opens the test session.
pub const OP_SESSION_OPEN: u8 = 4;
/// Runs a task on a suspended session's pump.
pub const OP_SESSION_TASK: u8 = 5;
/// Opens a test record source.
pub const OP_SOURCE_OPEN: u8 = 6;
/// Next batch of a test record source.
pub const OP_SOURCE_NEXT: u8 = 7;
/// Ids recorded by RECORD effects, in the order they ran.
pub const OP_APPLIED: u8 = 8;
/// The S0C template probe: the carrier's own `customCommandLineValidation()`.
pub const OP_CALL_VALIDATION: u8 = 9;
/// The S0C template probe: the carrier's own `doWork()`.
pub const OP_CALL_DOWORK: u8 = 10;
/// A comparator of ours in stock's code.
pub const OP_CALLBACK: u8 = 11;
/// Keeps an exception for a later request.
pub const OP_KEEP: u8 = 12;
/// Fetches or drops the oldest exception kept.
pub const OP_FETCH_KEPT: u8 = 13;

/// Records its id.
pub const EFFECT_RECORD: u8 = 0;
/// Throws `IllegalStateException(message)`.
pub const EFFECT_FAIL: u8 = 1;
/// An effect whose own code fails.
pub const EFFECT_OWN_FAILURE: u8 = 2;

/// ECHO.
pub fn echo<T: Transport>(ch: &mut Channel<T>, payload: &[u8]) -> Result<Vec<u8>, Fault> {
    ch.req().bytes(payload);
    Ok(ch.call_ok(SERVICE, OP_ECHO, 0)?.rest().to_vec())
}

/// SIZED: `n` bytes of `fill`.
pub fn sized<T: Transport>(ch: &mut Channel<T>, n: i32, fill: u8) -> Result<Vec<u8>, Fault> {
    ch.req().i32(n).u8(fill);
    Ok(ch.call_ok(SERVICE, OP_SIZED, 0)?.rest().to_vec())
}

/// COUNTERS: (executions, session finally-block runs).
pub fn counters<T: Transport>(ch: &mut Channel<T>) -> Result<(i64, i32), Fault> {
    ch.req();
    let mut r = ch.call_ok(SERVICE, OP_COUNTERS, 0)?;
    let v = (r.i64()?, r.i32()?);
    r.end()?;
    Ok(v)
}

/// THROW: raises a chain of JDK Throwables, outermost first: (class,
/// message). Answers the fault (a token, unless the call itself failed).
pub fn throw<T: Transport>(ch: &mut Channel<T>, chain: &[(&str, Option<&str>)]) -> Fault {
    let r = (|| {
        let w = ch.req();
        w.count(chain.len())?;
        for (c, m) in chain {
            w.str(c)?.str_opt(*m)?;
        }
        ch.call_ok(SERVICE, OP_THROW, 0)?;
        Err::<(), Fault>(Fault::Internal("THROW answered OK".into()))
    })();
    match r {
        Err(f) => f,
        Ok(()) => Fault::Internal("THROW answered OK".into()),
    }
}

/// SESSION_OPEN: the test session (it sums the values it is fed).
pub fn session_open<T: Transport>(ch: &mut Channel<T>) -> Result<i32, Fault> {
    ch.req();
    let bytes = ch.call_ok(SERVICE, OP_SESSION_OPEN, 0)?.rest().to_vec();
    session::opened(ch, Reader::new(&bytes))
}

/// Session input: add a value.
pub fn add(v: i64) -> Vec<u8> {
    let mut b = vec![0u8];
    b.extend_from_slice(&v.to_le_bytes());
    b
}

/// Session input: finish (the body returns its sum).
pub const FINISH: [u8; 1] = [1];
/// Session input: stock's code throws in the body.
pub const THROW_INPUT: [u8; 1] = [2];
/// Session input: the body's own code fails.
pub const OWN_FAILURE_INPUT: [u8; 1] = [3];
/// Session input: suspend (step -1) in a comparator that stock's code calls.
pub const NEED_IN_CALLBACK_INPUT: [u8; 1] = [4];
/// Session input: an error of ours in such a comparator.
pub const FAIL_IN_CALLBACK_INPUT: [u8; 1] = [5];

/// What a session step answered, owned.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Fed {
    /// Suspended at this step.
    Need(i32),
    /// Returned this sum.
    Done(i64),
}

/// Feeds the test session.
pub fn feed<T: Transport>(ch: &mut Channel<T>, session: i32, input: &[u8]) -> Result<Fed, Fault> {
    match session::resume(ch, session, input)? {
        Step::Need(mut d) => {
            let s = d.i32()?;
            d.end()?;
            Ok(Fed::Need(s))
        }
        Step::Done(mut r) => {
            let s = r.i64()?;
            r.end()?;
            Ok(Fed::Done(s))
        }
        Step::TaskDone(_) => Err(Fault::Internal("RESUME answered a task result".into())),
    }
}

/// What a test task reports.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaskReport {
    /// 2x.
    pub doubled: i64,
    /// It ran on a pump thread.
    pub on_pump: bool,
    /// The main thread was WAITING meanwhile.
    pub main_waiting: bool,
}

/// SESSION_TASK: runs a task on the suspended pump (x < 0 throws).
pub fn task<T: Transport>(ch: &mut Channel<T>, session: i32, x: i64) -> Result<TaskReport, Fault> {
    ch.req().i64(x);
    let a = ch.call(SERVICE, OP_SESSION_TASK, i64::from(session))?;
    match session::task(session, a)? {
        Step::TaskDone(mut r) => {
            let t = TaskReport {
                doubled: r.i64()?,
                on_pump: r.bool()?,
                main_waiting: r.bool()?,
            };
            r.end()?;
            Ok(t)
        }
        _ => Err(Fault::Internal(
            "SESSION_TASK answered a session step".into(),
        )),
    }
}

/// SOURCE_OPEN: a source of `records` records whose sizes cycle through
/// `sizes`; record `fail_at` (if any) throws when produced.
pub fn source_open<T: Transport>(
    ch: &mut Channel<T>,
    kind: &str,
    records: i64,
    sizes: &[i32],
    fail_at: Option<i64>,
) -> Result<i64, Fault> {
    let w = ch.req();
    w.str(kind)?.i64(records).count(sizes.len())?;
    for s in sizes {
        w.i32(*s);
    }
    w.i64(fail_at.unwrap_or(-1));
    let mut r = ch.call_ok(SERVICE, OP_SOURCE_OPEN, 0)?;
    let h = r.i64()?;
    r.end()?;
    Ok(h)
}

/// The loop over a test source, by SOURCE_NEXT under the run's caps.
pub fn source_rows(source: i64, caps: &Caps, kind: &'static str) -> Rows {
    Rows::new(
        SERVICE,
        OP_SOURCE_NEXT,
        source,
        caps.records,
        caps.bytes,
        kind,
    )
}

/// APPLIED: ids recorded by RECORD effects so far.
pub fn applied<T: Transport>(ch: &mut Channel<T>) -> Result<Vec<i32>, Fault> {
    ch.req();
    let mut r = ch.call_ok(SERVICE, OP_APPLIED, 0)?;
    let n = r.count(4)?;
    let mut v = Vec::with_capacity(n);
    for _ in 0..n {
        v.push(r.i32()?);
    }
    r.end()?;
    Ok(v)
}

/// Queues RECORD(id).
pub fn record<T: Transport>(ch: &mut Channel<T>, id: i32) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_RECORD, |w| {
        w.i32(id);
        Ok(())
    })
}

/// Queues FAIL(message).
pub fn fail<T: Transport>(ch: &mut Channel<T>, message: &str) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_FAIL, |w| w.str(message).map(|_| ()))
}

/// Queues OWN_FAILURE(message): an effect whose own code fails.
pub fn own_failure<T: Transport>(ch: &mut Channel<T>, message: &str) -> Result<(), Fault> {
    ch.effect(SERVICE, EFFECT_OWN_FAILURE, |w| w.str(message).map(|_| ()))
}

/// What stock's code does with what our comparator throws.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StockCode {
    /// Lets it through.
    Passes = 0,
    /// Wraps it.
    Wraps = 1,
    /// Drops it.
    Swallows = 2,
    /// Sorts 20000 elements on several threads; the comparator fails only on
    /// another thread than the caller's.
    Parallel = 3,
}

/// How our comparator fails.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Comparator {
    /// An error of ours.
    OwnFailure = 0,
    /// Stock's code, called in it, throws.
    StockThrows = 1,
    /// Not at all.
    Works = 2,
}

/// CALLBACK: stock's code sorts 3, 2, 1 (or 20000 elements) with a comparator
/// of ours; answers the first three.
pub fn callback<T: Transport>(
    ch: &mut Channel<T>,
    stock: StockCode,
    ours: Comparator,
) -> Result<[i32; 3], Fault> {
    ch.req().u8(stock as u8).u8(ours as u8);
    let mut r = ch.call_ok(SERVICE, OP_CALLBACK, 0)?;
    let v = [r.i32()?, r.i32()?, r.i32()?];
    r.end()?;
    Ok(v)
}

/// KEEP: stock's code fails at `step`, and the exception waits for a later
/// request: announced to Rust, or of an element read ahead.
pub fn keep<T: Transport>(ch: &mut Channel<T>, announced: bool, step: i32) -> Result<(), Fault> {
    ch.req().bool(announced).i32(step);
    Ok(ch.call_ok(SERVICE, OP_KEEP, 0)?.end()?)
}

/// FETCH_KEPT: raises the oldest exception kept; with `drop`, only forgets it.
pub fn fetch_kept<T: Transport>(ch: &mut Channel<T>, drop: bool) -> Result<(), Fault> {
    ch.req().bool(drop);
    Ok(ch.call_ok(SERVICE, OP_FETCH_KEPT, 0)?.end()?)
}

/// CALL_VALIDATION (template probe, self-test only): the stock tool's own
/// `customCommandLineValidation()` on its carrier (a family 1 handle). None
/// for null; a Throwable of the method is `Fault::Thrown`.
pub fn call_validation<T: Transport>(
    ch: &mut Channel<T>,
    carrier: i64,
) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
    ch.req();
    let mut r = ch.call_ok(SERVICE, OP_CALL_VALIDATION, carrier)?;
    let n = r.i32()?;
    if n == -1 {
        r.end()?;
        return Ok(None);
    }
    let n =
        usize::try_from(n).map_err(|_| Fault::Internal(format!("CALL_VALIDATION: count {n}")))?;
    let mut v = Vec::new();
    for _ in 0..n {
        v.push(r.java_opt()?);
    }
    r.end()?;
    Ok(Some(v))
}

/// CALL_DOWORK (template probe, self-test only): the stock tool's own
/// `doWork()` on its carrier. A Throwable of the method is `Fault::Thrown`.
pub fn call_do_work<T: Transport>(ch: &mut Channel<T>, carrier: i64) -> Result<i32, Fault> {
    ch.req();
    let mut r = ch.call_ok(SERVICE, OP_CALL_DOWORK, carrier)?;
    let code = r.i32()?;
    r.end()?;
    Ok(code)
}
