//! Service family 2, Reads (PLAN-v1 3.4; docs/BOUNDARY.md). Until B2 takes it
//! over it holds S0B's one operation. Java side:
//! `org.rupicard.boot.svc.Family2`.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::wire::JavaString;

/// The family number.
pub const SERVICE: u8 = 2;

/// `SAMUtils.calculateReadGroupRecordChecksum`.
pub const OP_READ_GROUP_CHECKSUM: u8 = 0;

/// READ_GROUP_CHECKSUM: `SAMUtils.calculateReadGroupRecordChecksum(new
/// File(input), reference == null ? null : new File(reference))`.
pub fn read_group_checksum<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    reference: Option<&JavaString>,
) -> Result<JavaString, Fault> {
    let w = ch.req();
    w.java(input)?;
    match reference {
        Some(r) => w.java(r)?,
        None => w.str_opt(None)?,
    };
    let mut r = ch.call_ok(SERVICE, OP_READ_GROUP_CHECKSUM, 0)?;
    let s = r.java()?;
    r.end()?;
    Ok(s)
}
