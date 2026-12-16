//! The effect log (docs/BOUNDARY.md, "Effects and replay").
//!
//! Rust queues effects in stock order: prints, logs, global settings, and
//! (later families) record, header and sink operations. Java replays them in
//! one REPLAY call. Replay stops at the first effect that throws: the effects
//! before it took place, it and those after it did not, and the token's
//! context is its index. The channel flushes the log before every other call,
//! so effects and calls happen in program order, and at exit.

use crate::wire::{WireError, Writer};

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
