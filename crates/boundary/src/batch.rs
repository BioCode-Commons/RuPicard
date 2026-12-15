//! Record batches (PLAN-v2 2.1; docs/BOUNDARY.md, "Batches").
//!
//! At most 65,536 records and at most 32 MiB per batch; the byte cap is also
//! bounded by the window, min(64 MiB, max heap / 16). `RUPICARD_BATCH_SIZE`
//! selects the record cap of the batch matrix (the harness runs 1, 7, 4096 and
//! the default). Java fills each batch greedily and contiguously; a batch
//! holds at least one record.

use crate::channel::{Answer, Channel, Fault, Transport};
use crate::wire::Reader;
use std::ffi::OsStr;

/// Record cap.
pub const MAX_RECORDS: u32 = 65_536;
/// Byte cap.
pub const MAX_BYTES: u32 = 32 << 20;
/// Window cap.
pub const MAX_WINDOW: u64 = 64 << 20;
/// The environment variable of the batch matrix.
pub const ENV: &str = "RUPICARD_BATCH_SIZE";

/// Where the record cap came from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Requested {
    /// No `RUPICARD_BATCH_SIZE`.
    Default,
    /// `RUPICARD_BATCH_SIZE` with this value.
    Env(u64),
}

/// The caps of every batch of this run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Caps {
    /// What was requested.
    pub requested: Requested,
    /// Effective record cap.
    pub records: u32,
    /// Effective byte cap.
    pub bytes: u32,
}

/// The caps for a `RUPICARD_BATCH_SIZE` value and the JVM's max heap
/// (`Runtime.maxMemory()`).
pub fn caps(env: Option<&OsStr>, max_heap: u64) -> Result<Caps, String> {
    let requested = match env {
        None => Requested::Default,
        Some(v) => {
            let s = v.to_str().unwrap_or("");
            match s.parse::<u64>() {
                Ok(n) if n >= 1 && !s.starts_with('+') && !s.starts_with('0') => Requested::Env(n),
                _ => {
                    return Err(format!(
                        "{ENV} must be a positive decimal integer, not {:?}",
                        v.to_string_lossy()
                    ));
                }
            }
        }
    };
    let records = match requested {
        Requested::Default => MAX_RECORDS,
        Requested::Env(n) => n.min(u64::from(MAX_RECORDS)) as u32,
    };
    let window = MAX_WINDOW.min(max_heap / 16).max(1);
    let bytes = u64::from(MAX_BYTES).min(window) as u32;
    Ok(Caps {
        requested,
        records,
        bytes,
    })
}

/// One batch.
#[derive(Debug)]
pub struct Batch<'a> {
    /// The encoded records.
    pub records: Vec<&'a [u8]>,
    /// True when the source has no more records.
    pub exhausted: bool,
}

/// Asks a source for its next batch: the family's NEXT operation with the
/// caps as `i32 records, i32 bytes`. Counts a batch that carries records under
/// `kind`.
pub fn next<'c, T: Transport>(
    ch: &'c mut Channel<T>,
    service: u8,
    op: u8,
    handle: i64,
    caps: &Caps,
    kind: &str,
) -> Result<Batch<'c>, Fault> {
    ch.req().i32(caps.records as i32).i32(caps.bytes as i32);
    let (a, tally) = ch.call_split(service, op, handle)?;
    let batch = match a {
        Answer::Ok(r) => parse(r, caps)?,
        Answer::Thrown(t) => return Err(Fault::Thrown(t)),
        Answer::Need { .. } => {
            return Err(Fault::Internal("batch source answered NEED_INPUT".into()));
        }
    };
    if !batch.records.is_empty() {
        tally.batch(kind, batch.records.len() as u64);
    }
    Ok(batch)
}

/// Reads a batch payload (`i32 count, u8 flags, count x (i32 length, bytes)`).
pub fn parse<'a>(mut r: Reader<'a>, caps: &Caps) -> Result<Batch<'a>, Fault> {
    let n = r.count(4)?;
    let flags = r.u8()?;
    if flags > 1 {
        return Err(Fault::Internal(format!("batch flags {flags}")));
    }
    if n > caps.records as usize {
        return Err(Fault::Internal(format!(
            "batch of {n} records exceeds the cap {}",
            caps.records
        )));
    }
    let mut records = Vec::with_capacity(n);
    let mut bytes = 0usize;
    for _ in 0..n {
        let len = r.count(1)?;
        bytes += len;
        records.push(r.bytes(len)?);
    }
    r.end()?;
    if n > 1 && bytes > caps.bytes as usize {
        return Err(Fault::Internal(format!(
            "batch of {n} records and {bytes} bytes exceeds the byte cap {}",
            caps.bytes
        )));
    }
    Ok(Batch {
        records,
        exhausted: flags == 1,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::OsString;

    #[test]
    fn caps_follow_the_matrix_cell() {
        let gib = 1u64 << 30;
        let d = caps(None, 4 * gib).unwrap();
        assert_eq!(
            (d.requested, d.records, d.bytes),
            (Requested::Default, 65_536, 32 << 20)
        );
        for (v, want) in [("1", 1), ("7", 7), ("4096", 4096), ("1000000", 65_536)] {
            let c = caps(Some(&OsString::from(v)), 4 * gib).unwrap();
            assert_eq!(c.records, want);
        }
        // a small heap bounds the byte cap through the window
        assert_eq!(caps(None, 256 << 20).unwrap().bytes, 16 << 20);
        assert_eq!(caps(None, 0).unwrap().bytes, 1);
        for bad in ["0", "-1", "", "x", "+5", "07", "1.5"] {
            assert!(caps(Some(&OsString::from(bad)), gib).is_err(), "{bad}");
        }
    }
}
