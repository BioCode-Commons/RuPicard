//! The channel: one Java call at a time, with growth of the response buffer
//! through tickets, the effect log flushed before every call, and the core's
//! tally (docs/BOUNDARY.md, "Calls").

use crate::effects::EffectLog;
use crate::status::Word;
use crate::tally::Tally;
use crate::token::Token;
use crate::wire::{Reader, WireError, Writer};
use std::fmt;

/// Family 0's FETCH: delivers a parked response (handle = ticket).
pub const FETCH: u8 = 0;
/// Family 0's REPLAY: runs the effect log.
pub const REPLAY: u8 = 3;
/// The runtime family.
pub const RUNTIME: u8 = 0;

/// The response buffer a channel starts with.
pub const INITIAL_RESPONSE: usize = 64 << 10;
/// The largest response the core accepts (the status word carries 32 bits).
pub const MAX_RESPONSE: usize = (i32::MAX as usize) - 16;

/// One call of `Boot.call(service, op, handle, req, resp)`.
///
/// `req` is the whole request buffer (a `u32` payload length, then the
/// payload); the buffer Java sees has exactly `req.len()` bytes of capacity.
/// `resp` is the response buffer; Java may write any of its bytes. The result
/// is the status word, or an error of the transport itself.
pub trait Transport {
    /// Performs one call.
    fn call(
        &mut self,
        service: u8,
        op: u8,
        handle: i64,
        req: &[u8],
        resp: &mut [u8],
    ) -> Result<i64, String>;
}

impl<T: Transport + ?Sized> Transport for &mut T {
    fn call(
        &mut self,
        service: u8,
        op: u8,
        handle: i64,
        req: &[u8],
        resp: &mut [u8],
    ) -> Result<i64, String> {
        (**self).call(service, op, handle, req, resp)
    }
}

/// Why an operation did not produce a result.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Fault {
    /// A Java Throwable, to be raised where stock would raise it.
    Thrown(Token),
    /// A boundary failure: PROTOCOL, a malformed response, a transport error.
    /// The command ends with an internal error (exit 70).
    Internal(String),
}

impl fmt::Display for Fault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Fault::Thrown(t) => write!(f, "Java exception {}", t.describe()),
            Fault::Internal(m) => f.write_str(m),
        }
    }
}

impl From<WireError> for Fault {
    fn from(e: WireError) -> Fault {
        Fault::Internal(format!("malformed boundary payload: {e}"))
    }
}

/// The answer to one call.
#[derive(Debug)]
pub enum Answer<'a> {
    /// OK: the response payload.
    Ok(Reader<'a>),
    /// EXCEPTION: a token.
    Thrown(Token),
    /// NEED_INPUT: a suspended session and its demand.
    Need {
        /// The session.
        session: i64,
        /// What it needs.
        demand: Reader<'a>,
    },
}

/// A channel over a transport.
pub struct Channel<T: Transport> {
    t: T,
    req: Writer,
    resp: Vec<u8>,
    effects: EffectLog,
    /// Whether the effects of [`Channel::together`] are being queued.
    together: bool,
    /// The calls made so far, FETCH too, as Java counts them (`Boot.calls`).
    calls: u64,
    /// The number of the last one that wasn't a FETCH.
    last_call: u64,
    tally: Tally,
}

/// Performs one exchange, growing `resp` and fetching under a ticket when the
/// response does not fit. Returns the final status word.
fn exchange<T: Transport>(
    t: &mut T,
    (tally, calls, last): (&mut Tally, &mut u64, &mut u64),
    resp: &mut Vec<u8>,
    service: u8,
    op: u8,
    handle: i64,
    req: &[u8],
) -> Result<Word, Fault> {
    tally.call(service, op);
    *calls += 1;
    *last = *calls;
    let mut word = decode(t.call(service, op, handle, req, resp), service, op)?;
    let mut fetches = 0;
    while let Word::TooSmall { ticket, needed } = word {
        fetches += 1;
        if needed <= resp.len() || fetches > 1 {
            return Err(Fault::Internal(format!(
                "service {service}.{op}: RESPONSE_TOO_SMALL for {needed} bytes with a {}-byte buffer",
                resp.len()
            )));
        }
        if needed > MAX_RESPONSE {
            return Err(Fault::Internal(format!(
                "service {service}.{op}: a response of {needed} bytes exceeds {MAX_RESPONSE}"
            )));
        }
        resp.resize(needed, 0);
        tally.call(RUNTIME, FETCH);
        *calls += 1;
        word = decode(
            t.call(RUNTIME, FETCH, i64::from(ticket), &[0, 0, 0, 0], resp),
            service,
            op,
        )?;
    }
    let len = match word {
        Word::Ok(n) | Word::Exception(n) | Word::NeedInput(n) | Word::Protocol(n) => n,
        Word::TooSmall { .. } => unreachable!("handled above"),
    };
    if len > resp.len() {
        return Err(Fault::Internal(format!(
            "service {service}.{op}: response length {len} exceeds the {}-byte buffer",
            resp.len()
        )));
    }
    if let Word::Protocol(n) = word {
        return Err(Fault::Internal(format!(
            "boundary protocol error in service {service}.{op}: {}",
            String::from_utf8_lossy(&resp[..n])
        )));
    }
    Ok(word)
}

fn decode(r: Result<i64, String>, service: u8, op: u8) -> Result<Word, Fault> {
    let w = r.map_err(|e| {
        Fault::Internal(format!("transport failure in service {service}.{op}: {e}"))
    })?;
    Word::decode(w).ok_or_else(|| {
        Fault::Internal(format!(
            "service {service}.{op}: malformed status word {w:#018x}"
        ))
    })
}

impl<T: Transport> Channel<T> {
    /// A channel with the default response buffer.
    pub fn new(t: T) -> Channel<T> {
        Channel::with_response_capacity(t, INITIAL_RESPONSE)
    }

    /// A channel whose response buffer starts at `n` bytes (tests use small
    /// buffers to force RESPONSE_TOO_SMALL).
    pub fn with_response_capacity(t: T, n: usize) -> Channel<T> {
        Channel {
            t,
            req: Writer::request(),
            resp: vec![0; n],
            effects: EffectLog::new(),
            together: false,
            calls: 0,
            last_call: 0,
            tally: Tally::default(),
        }
    }

    /// The transport.
    pub fn transport(&mut self) -> &mut T {
        &mut self.t
    }

    /// The core's tally.
    pub fn tally(&self) -> &Tally {
        &self.tally
    }

    /// The core's tally, for counting sessions and batches.
    pub fn tally_mut(&mut self) -> &mut Tally {
        &mut self.tally
    }

    /// The current response buffer size.
    pub fn response_capacity(&self) -> usize {
        self.resp.len()
    }

    /// Starts a request: the writer is emptied and returned.
    pub fn req(&mut self) -> &mut Writer {
        self.req.reset_request();
        &mut self.req
    }

    /// Bounds the effect log by the byte cap of this run.
    pub fn limit_effects(&mut self, bytes: u32) {
        self.effects.set_limit(bytes);
    }

    /// Runs `f`, whose effects go into one log, also beyond its byte cap: only
    /// a call that `f` makes divides them. What one element needs of objects
    /// that effects make belongs in here (`spi::pull::Made`): else the names of
    /// one log would end wherever it happens to be full.
    pub fn together<R>(
        &mut self,
        f: impl FnOnce(&mut Self) -> Result<R, Fault>,
    ) -> Result<R, Fault> {
        if self.together {
            return f(self);
        }
        if self.effects.full() {
            self.flush()?;
        }
        self.together = true;
        let r = f(self);
        self.together = false;
        r
    }

    /// The number of the call that will replay the effects queued now, as
    /// `Boot.calls` gives it there: every other call replays them first.
    pub fn next_call(&self) -> u64 {
        self.calls + 1
    }

    /// The number of the operation called last.
    pub fn last_call(&self) -> u64 {
        self.last_call
    }

    /// Queues an effect, flushing first if the log is full.
    pub fn effect(
        &mut self,
        service: u8,
        opcode: u8,
        payload: impl FnOnce(&mut Writer) -> Result<(), WireError>,
    ) -> Result<(), Fault> {
        if !self.together && self.effects.full() {
            self.flush()?;
        }
        self.effects.push(service, opcode, payload)?;
        Ok(())
    }

    /// Number of effects waiting.
    pub fn pending_effects(&self) -> u32 {
        self.effects.len()
    }

    /// Replays the queued effects. A Throwable of effect k comes back as
    /// `Fault::Thrown` with context k; the log is empty afterwards either way.
    pub fn flush(&mut self) -> Result<(), Fault> {
        if self.effects.is_empty() {
            return Ok(());
        }
        let queued = self.effects.len();
        let req = self.effects.request()?;
        let r = exchange(
            &mut self.t,
            (&mut self.tally, &mut self.calls, &mut self.last_call),
            &mut self.resp,
            RUNTIME,
            REPLAY,
            0,
            req,
        );
        self.effects.clear();
        match r? {
            Word::Ok(n) => {
                let mut rd = Reader::new(&self.resp[..n]);
                let ran = rd.i32()?;
                rd.end()?;
                if ran != queued as i32 {
                    return Err(Fault::Internal(format!(
                        "REPLAY ran {ran} of {queued} effects"
                    )));
                }
                Ok(())
            }
            Word::Exception(n) => {
                let t = Token::read(&mut Reader::new(&self.resp[..n]))?;
                match t.context {
                    Some(k) if k < queued => Err(Fault::Thrown(t)),
                    _ => Err(Fault::Internal(format!(
                        "REPLAY raised a token without a valid effect index ({:?} of {queued})",
                        t.context
                    ))),
                }
            }
            w => Err(Fault::Internal(format!("REPLAY answered {w:?}"))),
        }
    }

    /// Calls `service.op` with the request built through [`Channel::req`],
    /// after flushing the effect log.
    pub fn call(&mut self, service: u8, op: u8, handle: i64) -> Result<Answer<'_>, Fault> {
        self.flush()?;
        let req = self.req.finish_request()?;
        let w = exchange(
            &mut self.t,
            (&mut self.tally, &mut self.calls, &mut self.last_call),
            &mut self.resp,
            service,
            op,
            handle,
            req,
        )?;
        answer(w, &self.resp)
    }

    /// [`Channel::call`], also lending the tally (to count what the answer
    /// carries while it is borrowed).
    pub fn call_split(
        &mut self,
        service: u8,
        op: u8,
        handle: i64,
    ) -> Result<(Answer<'_>, &mut Tally), Fault> {
        self.flush()?;
        let req = self.req.finish_request()?;
        let w = exchange(
            &mut self.t,
            (&mut self.tally, &mut self.calls, &mut self.last_call),
            &mut self.resp,
            service,
            op,
            handle,
            req,
        )?;
        Ok((answer(w, &self.resp)?, &mut self.tally))
    }

    /// Sends a raw request buffer (wire tests: malformed requests), after
    /// flushing the effect log.
    pub fn call_raw(
        &mut self,
        service: u8,
        op: u8,
        handle: i64,
        req: &[u8],
    ) -> Result<Answer<'_>, Fault> {
        self.flush()?;
        let w = exchange(
            &mut self.t,
            (&mut self.tally, &mut self.calls, &mut self.last_call),
            &mut self.resp,
            service,
            op,
            handle,
            req,
        )?;
        answer(w, &self.resp)
    }

    /// [`Channel::call`] for an operation that answers OK or EXCEPTION.
    pub fn call_ok(&mut self, service: u8, op: u8, handle: i64) -> Result<Reader<'_>, Fault> {
        match self.call(service, op, handle)? {
            Answer::Ok(r) => Ok(r),
            Answer::Thrown(t) => Err(Fault::Thrown(t)),
            Answer::Need { session, .. } => Err(Fault::Internal(format!(
                "service {service}.{op} answered NEED_INPUT for session {session}"
            ))),
        }
    }
}

fn answer(w: Word, resp: &[u8]) -> Result<Answer<'_>, Fault> {
    match w {
        Word::Ok(n) => Ok(Answer::Ok(Reader::new(&resp[..n]))),
        Word::Exception(n) => Ok(Answer::Thrown(Token::read(&mut Reader::new(&resp[..n]))?)),
        Word::NeedInput(n) => {
            let mut r = Reader::new(&resp[..n]);
            let session = r.i64()?;
            if session < 1 {
                return Err(Fault::Internal(format!("NEED_INPUT for session {session}")));
            }
            Ok(Answer::Need { session, demand: r })
        }
        Word::Protocol(_) | Word::TooSmall { .. } => unreachable!("exchange handles these"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::status::Word;

    /// A fake Java side: answers every call with `body`, parking it under
    /// ticket 5 when it does not fit; counts executions.
    struct Fake {
        body: Vec<u8>,
        parked: Option<Vec<u8>>,
        executions: u32,
        log: Vec<(u8, u8, i64)>,
    }

    impl Transport for Fake {
        fn call(
            &mut self,
            service: u8,
            op: u8,
            handle: i64,
            req: &[u8],
            resp: &mut [u8],
        ) -> Result<i64, String> {
            self.log.push((service, op, handle));
            assert!(req.len() >= 4);
            if service == RUNTIME && op == FETCH {
                let b = self.parked.take().ok_or("no parked response")?;
                resp[..b.len()].copy_from_slice(&b);
                return Ok(Word::Ok(b.len()).encode());
            }
            if service == RUNTIME && op == REPLAY {
                resp[..4].copy_from_slice(&req[4..8]);
                return Ok(Word::Ok(4).encode());
            }
            self.executions += 1;
            if self.body.len() > resp.len() {
                self.parked = Some(self.body.clone());
                return Ok(Word::TooSmall {
                    ticket: 5,
                    needed: self.body.len(),
                }
                .encode());
            }
            resp[..self.body.len()].copy_from_slice(&self.body);
            Ok(Word::Ok(self.body.len()).encode())
        }
    }

    fn fake(body: Vec<u8>) -> Fake {
        Fake {
            body,
            parked: None,
            executions: 0,
            log: Vec::new(),
        }
    }

    #[test]
    fn too_small_fetches_without_rerunning() {
        let mut ch = Channel::with_response_capacity(fake(vec![7; 100]), 16);
        ch.req().i32(1);
        let r = ch.call_ok(15, 0, 0).unwrap();
        assert_eq!(r.remaining(), 100);
        assert_eq!(ch.transport().executions, 1);
        assert_eq!(ch.transport().log, vec![(15, 0, 0), (0, 0, 5)]);
        assert_eq!(ch.tally().calls.get(&(0, 0)), Some(&1));
        assert!(ch.response_capacity() >= 100);
    }

    #[test]
    fn effects_flush_before_the_next_call() {
        let mut ch = Channel::new(fake(vec![]));
        ch.effect(0, 1, |w| {
            w.u8(2);
            Ok(())
        })
        .unwrap();
        assert_eq!(ch.pending_effects(), 1);
        ch.req();
        ch.call_ok(15, 2, 0).unwrap();
        assert_eq!(ch.transport().log, vec![(0, 3, 0), (15, 2, 0)]);
        assert_eq!(ch.pending_effects(), 0);
    }

    #[test]
    fn the_calls_are_numbered_also_with_a_fetch() {
        let mut ch = Channel::with_response_capacity(fake(vec![7; 100]), 16);
        assert_eq!(ch.next_call(), 1);
        ch.flush().unwrap(); // nothing to replay, no call
        assert_eq!(ch.next_call(), 1);
        ch.req();
        ch.call_ok(15, 2, 0).unwrap();
        assert_eq!(ch.tally().calls.get(&(0, 0)), Some(&1));
        assert_eq!((ch.last_call(), ch.next_call()), (1, 3));
    }

    #[test]
    fn effects_that_belong_together_go_into_one_log() {
        let mut ch = Channel::new(Counts(Vec::new()));
        ch.limit_effects(1);
        let one = |ch: &mut Channel<Counts>| ch.effect(0, 1, |_| Ok(()));
        one(&mut ch).unwrap();
        one(&mut ch).unwrap();
        assert_eq!(ch.transport().0, [1]);
        ch.together(|ch| {
            assert_eq!((ch.pending_effects(), ch.next_call()), (0, 3));
            (0..3).try_for_each(|_| ch.together(one))?;
            assert_eq!((ch.pending_effects(), ch.next_call()), (3, 3));
            ch.flush()?; // as a call in between does
            one(ch)?;
            one(ch)
        })
        .unwrap();
        assert_eq!(ch.transport().0, [1, 1, 3]);
        // the end of it, also after an error
        ch.together(|_| Err::<(), _>(Fault::Internal(String::new())))
            .unwrap_err();
        one(&mut ch).unwrap();
        one(&mut ch).unwrap();
        assert_eq!(ch.transport().0, [1, 1, 3, 2, 1]);
    }

    /// Answers each replay with the number of its effects, and keeps that.
    struct Counts(Vec<i32>);
    impl Transport for Counts {
        fn call(
            &mut self,
            _: u8,
            _: u8,
            _: i64,
            req: &[u8],
            resp: &mut [u8],
        ) -> Result<i64, String> {
            // u32 length, i32 count
            let n: [u8; 4] = req[4..8].try_into().expect("four bytes");
            resp[..4].copy_from_slice(&n);
            self.0.push(i32::from_le_bytes(n));
            Ok(Word::Ok(4).encode())
        }
    }

    struct Bad(i64);
    impl Transport for Bad {
        fn call(&mut self, _: u8, _: u8, _: i64, _: &[u8], resp: &mut [u8]) -> Result<i64, String> {
            resp[..3].copy_from_slice(b"bad");
            Ok(self.0)
        }
    }

    #[test]
    fn protocol_and_malformed_words_are_internal() {
        for w in [
            Word::Protocol(3).encode(),
            5i64 << 56,
            Word::Ok(1 << 20).encode(),
            Word::TooSmall {
                ticket: 1,
                needed: 4,
            }
            .encode(),
        ] {
            let mut ch = Channel::with_response_capacity(Bad(w), 64);
            ch.req();
            assert!(
                matches!(ch.call(0, 2, 0), Err(Fault::Internal(_))),
                "{w:#x}"
            );
        }
    }
}
