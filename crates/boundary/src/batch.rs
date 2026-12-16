//! The caps of record batches (PLAN-v2 2.1; docs/BOUNDARY.md, "Batches").
//! Batches themselves are `rupicard_spi::pull::Rows`.
//!
//! At most 65,536 records and at most min(4 MiB, max heap / 128) bytes per
//! batch. What stock can do in a heap, native must do in it too (L162), and
//! what a batch holds comes on top of what stock holds. So the share is small:
//! up to about three times the cap is in the heap at once, the elements with
//! their columns, the effect log and an answer that outgrew its buffer.
//! `RUPICARD_BATCH_SIZE` selects the record cap of the batch matrix (the
//! harness runs 1, 7, 4096 and the default); a value that is not a whole
//! number from 1 to 65,536 is a usage error (exit 2, before any side effect).

use std::ffi::OsStr;

/// Record cap.
pub const MAX_RECORDS: u32 = 65_536;
/// Byte cap. It bounds a batch, a window, a shipment and the effect log alike.
/// With 1 MiB a pull session took a third longer, because its two threads
/// often ran on different cores and each batch moved between their caches;
/// from 2 MiB on time didn't depend on it (L221).
pub const MAX_BYTES: u32 = 4 << 20;
/// The byte cap is at most this part of the heap.
pub const HEAP_PART: u64 = 128;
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

/// The record cap `RUPICARD_BATCH_SIZE` requests. `values` are all the
/// values the environment holds for it, in order (none when it is unset).
/// A value must be a whole number from 1 to [`MAX_RECORDS`] in plain decimal
/// (no sign, no leading zero, nothing else); a variable set more than once
/// with different values is refused as well. The error is the one-line
/// message for stderr (the core then exits 2 before any side effect, as the
/// launcher does for a conflicting `RUPICARD_BACKEND`).
pub fn requested(values: &[&OsStr]) -> Result<Requested, String> {
    let Some(first) = values.first() else {
        return Ok(Requested::Default);
    };
    if values.iter().any(|v| v != first) {
        return Err(format!(
            "rupicard: {ENV} is set more than once with different values; set it once"
        ));
    }
    let s = first.to_str().unwrap_or("");
    let plain = !s.is_empty() && !s.starts_with('0') && s.bytes().all(|b| b.is_ascii_digit());
    match s.parse::<u32>() {
        Ok(n) if plain && (1..=MAX_RECORDS).contains(&n) => Ok(Requested::Env(u64::from(n))),
        _ => Err(format!(
            "rupicard: {ENV}={} is not a batch size; use a whole number from 1 to {MAX_RECORDS}",
            first.to_string_lossy().escape_debug()
        )),
    }
}

/// The caps for a requested record cap and the JVM's max heap
/// (`Runtime.maxMemory()`).
pub fn caps(requested: Requested, max_heap: u64) -> Caps {
    let records = match requested {
        Requested::Default => MAX_RECORDS,
        Requested::Env(n) => n.min(u64::from(MAX_RECORDS)) as u32,
    };
    let bytes = u64::from(MAX_BYTES).min(max_heap / HEAP_PART).max(1) as u32;
    Caps {
        requested,
        records,
        bytes,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn caps_follow_the_matrix_cell() {
        let gib = 1u64 << 30;
        let d = caps(requested(&[]).unwrap(), 4 * gib);
        assert_eq!(
            (d.requested, d.records, d.bytes),
            (Requested::Default, 65_536, 4 << 20)
        );
        for (v, want) in [("1", 1), ("7", 7), ("4096", 4096), ("65536", 65_536)] {
            let r = requested(&[OsStr::new(v)]).unwrap();
            assert_eq!(r, Requested::Env(want));
            assert_eq!(caps(r, 4 * gib).records, want as u32);
        }
        // a small heap bounds the byte cap
        assert_eq!(caps(Requested::Default, 512 << 20).bytes, 4 << 20);
        assert_eq!(caps(Requested::Default, 128 << 20).bytes, 1 << 20);
        assert_eq!(caps(Requested::Default, 32 << 20).bytes, 256 << 10);
        assert_eq!(caps(Requested::Default, 9 << 20).bytes, 72 << 10);
        assert_eq!(caps(Requested::Default, 0).bytes, 1);
    }

    #[test]
    fn invalid_batch_sizes_are_refused_with_one_line() {
        for bad in [
            "0",
            "-1",
            "",
            "x",
            "+5",
            "07",
            "1.5",
            " 5",
            "5 ",
            "65537",
            "1000000",
            "4294967297",
            "5\n",
        ] {
            let e = requested(&[OsStr::new(bad)]).unwrap_err();
            assert!(
                e.starts_with("rupicard: RUPICARD_BATCH_SIZE="),
                "{bad}: {e}"
            );
            assert!(
                e.ends_with("is not a batch size; use a whole number from 1 to 65536"),
                "{e}"
            );
            assert!(!e.contains('\n'), "{e}");
        }
        // the same value twice is one value; two different values are refused
        assert_eq!(
            requested(&[OsStr::new("7"), OsStr::new("7")]).unwrap(),
            Requested::Env(7)
        );
        let e = requested(&[OsStr::new("7"), OsStr::new("8")]).unwrap_err();
        assert_eq!(
            e,
            "rupicard: RUPICARD_BATCH_SIZE is set more than once with different values; set it once"
        );
    }
}
