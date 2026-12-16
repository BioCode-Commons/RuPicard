//! The effect log (docs/BOUNDARY.md, "Effects and replay").
//!
//! Rust queues effects in stock order: prints, logs, global settings, and
//! (later families) record, header and sink operations. Java replays them in
//! one REPLAY call. Replay stops at the first effect that throws: the effects
//! before it took place, it and those after it did not, and the token's
//! context is its index. The channel flushes the log before every other call,
//! so effects and calls happen in program order, and at exit.

use crate::channel::{Channel, Fault, Transport};
use crate::wire::{WireError, Writer};
use std::marker::PhantomData;

/// What Java holds for each effect beside its payload: REPLAY decodes all of
/// them before it applies the first (L215).
pub const EFFECT: usize = 64;

/// Queued effects, encoded as the REPLAY request.
#[derive(Debug)]
pub struct EffectLog {
    w: Writer,
    count: u32,
    limit: usize,
}

impl Default for EffectLog {
    fn default() -> Self {
        EffectLog::new()
    }
}

impl EffectLog {
    /// An empty log.
    pub fn new() -> EffectLog {
        let mut w = Writer::request();
        w.i32(0);
        EffectLog {
            w,
            count: 0,
            limit: crate::batch::MAX_BYTES as usize,
        }
    }

    /// The bytes of heap that the log may need in Java before it flushes
    /// itself: the byte cap of this run.
    pub fn set_limit(&mut self, bytes: u32) {
        self.limit = bytes as usize;
    }

    /// Number of queued effects.
    pub fn len(&self) -> u32 {
        self.count
    }

    /// True when nothing is queued.
    pub fn is_empty(&self) -> bool {
        self.count == 0
    }

    /// True when the log should be flushed before more effects are queued.
    pub fn full(&self) -> bool {
        self.count > 0 && self.w.len() + EFFECT * self.count as usize >= self.limit
    }

    /// Queues one effect: `u8 service, u8 opcode, i32 length, payload`. On
    /// an encoding error nothing is queued.
    pub fn push(
        &mut self,
        service: u8,
        opcode: u8,
        payload: impl FnOnce(&mut Writer) -> Result<(), WireError>,
    ) -> Result<(), WireError> {
        let start = self.w.len();
        self.w.u8(service).u8(opcode).i32(0);
        let body = self.w.len();
        if let Err(e) = payload(&mut self.w) {
            self.w.truncate(start);
            return Err(e);
        }
        let n = self.w.len() - body;
        let n = match i32::try_from(n) {
            Ok(n) => n,
            Err(_) => {
                self.w.truncate(start);
                return Err(WireError(format!("effect payload of {n} bytes")));
            }
        };
        self.w.patch_i32(body - 4, n);
        self.count += 1;
        Ok(())
    }

    /// The REPLAY request for the queued effects (length field filled in).
    pub fn request(&mut self) -> Result<&[u8], WireError> {
        let c = self.count as i32;
        self.w.patch_i32(4, c);
        self.w.finish_request()
    }

    /// Forgets the queued effects (after a replay, successful or not).
    pub fn clear(&mut self) {
        self.w.reset_request();
        self.w.i32(0);
        self.count = 0;
    }
}

/// Objects that effects make (`Slots.made`, L134), named by counting them.
///
/// Java keeps those of one effect log: no cap counts what they hold, so the
/// first object of a later log drops them (L281, L283). What an element needs
/// of them stands in one [`Made::group`], whose effects stay in one log.
///
/// Each handle has one `Made`, and each of the effects given to
/// [`Group::make`] adds one object to its slots or raises: so the count holds.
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
    /// A call that `f` makes ends them earlier, with the next object made after
    /// it, which can still be made from one of them. One that is used after
    /// that gets a handle before. Without it that use ends the run with exit
    /// 70, however full the log is.
    pub fn group<T: Transport, R>(
        &mut self,
        ch: &mut Channel<T>,
        f: impl FnOnce(&mut Channel<T>, &mut Group<'_>) -> Result<R, Fault>,
    ) -> Result<R, Fault> {
        ch.together(|ch| f(ch, &mut Group(self)))
    }

    /// Runs `f`, whose first call is an operation that puts objects into the
    /// slots. They have names already in its request, so that one part of it
    /// can use what another has made, and keep them until something else is
    /// done with the slots.
    pub fn filled<T: Transport, R>(
        &mut self,
        ch: &mut Channel<T>,
        f: impl FnOnce(&mut Channel<T>, Filled<'_>) -> Result<R, Fault>,
    ) -> Result<(R, Filled<'_>), Fault> {
        // else the replay of what is queued would take the number
        ch.flush()?;
        self.held = true;
        let names = Filled(Name {
            source: self.source,
            generation: ch.next_call() as i64,
            index: 0,
            of: PhantomData,
        });
        Ok((f(ch, names)?, names))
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

/// What an operation puts into the slots of a [`Made`].
#[derive(Clone, Copy, Debug)]
pub struct Filled<'a>(Name<'a>);

impl<'a> Filled<'a> {
    /// The name of one of them, by its place.
    pub fn name(self, index: i32) -> Name<'a> {
        Name { index, ..self.0 }
    }
}

/// The name of an object in the slots of a [`Made`]. Nothing else gives one.
/// It can't leave its group:
///
/// ```compile_fail,E0521
/// # use rupicard_boundary::channel::{Channel, Fault, Transport};
/// # use rupicard_boundary::effects::Made;
/// fn leaves<T: Transport>(made: &mut Made, ch: &mut Channel<T>) -> Result<(), Fault> {
///     let mut last = None;
///     made.group(ch, |ch, made| {
///         last = Some(made.make(ch, 6, |_| Ok(()))?);
///         Ok(())
///     })
/// }
/// ```
///
/// nor outlive what an operation has filled next:
///
/// ```compile_fail,E0499
/// # use rupicard_boundary::channel::{Channel, Fault, Transport};
/// # use rupicard_boundary::effects::{Filled, Made, Name};
/// # fn fill<T: Transport>(_: &mut Channel<T>, _: Filled) -> Result<(), Fault> { Ok(()) }
/// # fn uses(_: Name<'_>) {}
/// fn two<T: Transport>(made: &mut Made, ch: &mut Channel<T>) -> Result<(), Fault> {
///     let ((), first) = made.filled(ch, fill)?;
///     let ((), second) = made.filled(ch, fill)?;
///     uses(first.name(0));
///     uses(second.name(0));
///     Ok(())
/// }
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Name<'a> {
    source: i64,
    generation: i64,
    index: i32,
    of: PhantomData<&'a ()>,
}

impl Name<'_> {
    /// Writes the reference (`Slots.read`).
    pub fn write(self, w: &mut Writer) {
        w.u8(1)
            .i64(self.source)
            .i64(self.generation)
            .i32(self.index);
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
        let name = Name {
            source: made.source,
            generation: call as i64,
            index: made.n,
            of: PhantomData,
        };
        made.n += 1;
        made.held = true;
        Ok(name)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::wire::Reader;

    #[test]
    fn is_full_at_its_limit_counting_every_effect() {
        let mut log = EffectLog::new();
        let fill = |log: &mut EffectLog| {
            while !log.full() {
                log.push(0, 1, |w| {
                    w.bytes(&[0; 30]);
                    Ok(())
                })
                .unwrap();
            }
            (log.len(), log.clear()).0
        };
        // 100 bytes for each effect, and 8 for the frame
        assert_eq!(fill(&mut log), 41_943, "by default, 4 MiB");
        log.set_limit(1000);
        assert_eq!(fill(&mut log), 10);
        log.set_limit(1);
        assert!(!log.full(), "an empty log is never full");
        assert_eq!(fill(&mut log), 1);
    }

    #[test]
    fn encodes_count_and_entries() {
        let mut log = EffectLog::new();
        log.push(15, 0, |w| {
            w.i32(7);
            Ok(())
        })
        .unwrap();
        log.push(0, 1, |w| {
            w.u8(2);
            Ok(())
        })
        .unwrap();
        assert!(log.push(0, 1, |_| Err(WireError("x".into()))).is_err());
        assert_eq!(log.len(), 2);
        let req = log.request().unwrap().to_vec();
        let mut r = Reader::new(&req);
        assert_eq!(r.i32().unwrap() as usize, req.len() - 4);
        assert_eq!(r.i32().unwrap(), 2);
        assert_eq!(
            (
                r.u8().unwrap(),
                r.u8().unwrap(),
                r.i32().unwrap(),
                r.i32().unwrap()
            ),
            (15, 0, 4, 7)
        );
        assert_eq!(
            (
                r.u8().unwrap(),
                r.u8().unwrap(),
                r.i32().unwrap(),
                r.u8().unwrap()
            ),
            (0, 1, 1, 2)
        );
        r.end().unwrap();
        log.clear();
        assert!(log.is_empty());
        assert_eq!(log.request().unwrap(), &[4, 0, 0, 0, 0, 0, 0, 0]);
    }
}
