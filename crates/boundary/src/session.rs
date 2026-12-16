//! Sessions (PLAN-v2 2.2; docs/BOUNDARY.md, "Sessions").
//!
//! Java never calls Rust. A Java computation that needs answers from Rust
//! (an HTSJDK chain pulling from a Rust-fed source) runs on its session's
//! pump thread and suspends: the call that resumed it answers
//! NEED_INPUT(session, demand), and Rust answers with a later RESUME. Every
//! session must be closed; CLOSE unwinds a suspended body on its pump.

use crate::channel::{Answer, Channel, Fault, RUNTIME, Transport};
use crate::wire::Reader;

/// Family 0's RESUME.
pub const RESUME: u8 = 4;
/// Family 0's CLOSE_SESSION.
pub const CLOSE_SESSION: u8 = 5;

/// What a step of a session produced.
#[derive(Debug)]
pub enum Step<'a> {
    /// The body suspended and needs input.
    Need(Reader<'a>),
    /// The body returned this result.
    Done(Reader<'a>),
    /// A task run on the suspended pump answered this.
    TaskDone(Reader<'a>),
}

fn step<'a>(session: i32, a: Answer<'a>, task: bool) -> Result<Step<'a>, Fault> {
    match a {
        Answer::Need { session: s, demand } if s == session && !task => Ok(Step::Need(demand)),
        Answer::Need { session: s, .. } => Err(Fault::Internal(format!(
            "session {session}: NEED_INPUT for session {s}"
        ))),
        Answer::Ok(r) if task => Ok(Step::TaskDone(r)),
        Answer::Ok(mut r) => {
            let s = r.i32()?;
            if s != session {
                return Err(Fault::Internal(format!(
                    "session {session}: result for session {s}"
                )));
            }
            Ok(Step::Done(r))
        }
        Answer::Thrown(t) => Err(Fault::Thrown(t)),
    }
}

/// Reads the session id an open operation answered, and counts it opened.
pub fn opened<T: Transport>(ch: &mut Channel<T>, mut r: Reader<'_>) -> Result<i32, Fault> {
    let id = r.i32()?;
    r.end()?;
    if id < 1 {
        return Err(Fault::Internal(format!("session id {id}")));
    }
    ch.tally_mut().sessions_opened += 1;
    Ok(id)
}

/// Starts or continues a session with `input`.
pub fn resume<'c, T: Transport>(
    ch: &'c mut Channel<T>,
    session: i32,
    input: &[u8],
) -> Result<Step<'c>, Fault> {
    ch.req().bytes(input);
    let a = ch.call(RUNTIME, RESUME, i64::from(session))?;
    step(session, a, false)
}

/// Answers a task call (a family's operation that runs on a suspended pump).
pub fn task<'a>(session: i32, a: Answer<'a>) -> Result<Step<'a>, Fault> {
    step(session, a, true)
}

/// Closes a session. A Throwable raised while the body unwound comes back as
/// `Fault::Thrown`; the session is closed either way.
pub fn close<T: Transport>(ch: &mut Channel<T>, session: i32) -> Result<(), Fault> {
    ch.req();
    let r = ch.call(RUNTIME, CLOSE_SESSION, i64::from(session));
    let r = match r {
        Ok(Answer::Ok(rd)) => rd.end().map_err(Fault::from),
        Ok(Answer::Thrown(t)) => Err(Fault::Thrown(t)),
        Ok(Answer::Need { .. }) => Err(Fault::Internal(format!(
            "CLOSE of session {session} answered NEED_INPUT"
        ))),
        Err(e) => return Err(e),
    };
    ch.tally_mut().sessions_closed += 1;
    r
}
