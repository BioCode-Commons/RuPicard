//! The status word `Boot.call` returns (docs/BOUNDARY.md, "Statuses").
//!
//! ```text
//! bits 63..56  status
//! OK, EXCEPTION, NEED_INPUT, PROTOCOL:  bits 31..0 = response payload length
//! RESPONSE_TOO_SMALL:                   bits 55..32 = ticket, bits 31..0 = bytes needed
//! ```

/// The operation ran; the response holds its result.
pub const OK: u8 = 0;
/// A Java Throwable: the response holds its token.
pub const EXCEPTION: u8 = 1;
/// The operation ran, but its response did not fit: it waits under a ticket.
pub const RESPONSE_TOO_SMALL: u8 = 2;
/// A suspended session needs input: the response holds the session and its
/// demand.
pub const NEED_INPUT: u8 = 3;
/// Not one of the four statuses: the call was malformed (a boundary bug).
pub const PROTOCOL: u8 = 0x7F;

/// A decoded status word.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Word {
    /// OK with the payload length.
    Ok(usize),
    /// EXCEPTION with the payload length.
    Exception(usize),
    /// RESPONSE_TOO_SMALL.
    TooSmall {
        /// Where the response waits.
        ticket: u32,
        /// Its length.
        needed: usize,
    },
    /// NEED_INPUT with the payload length.
    NeedInput(usize),
    /// PROTOCOL with the length of the message.
    Protocol(usize),
}

impl Word {
    /// Decodes a status word; None for a status or layout that does not
    /// exist.
    pub fn decode(w: i64) -> Option<Word> {
        let w = w as u64;
        let status = (w >> 56) as u8;
        let mid = ((w >> 32) & 0x00FF_FFFF) as u32;
        let low = (w & 0xFFFF_FFFF) as usize;
        match status {
            RESPONSE_TOO_SMALL if mid != 0 => Some(Word::TooSmall {
                ticket: mid,
                needed: low,
            }),
            _ if mid != 0 => None,
            OK => Some(Word::Ok(low)),
            EXCEPTION => Some(Word::Exception(low)),
            NEED_INPUT => Some(Word::NeedInput(low)),
            PROTOCOL => Some(Word::Protocol(low)),
            _ => None,
        }
    }

    /// Encodes the word (the Java side's packing; used by tests and fakes).
    pub fn encode(self) -> i64 {
        let pack = |s: u8, len: usize| (((s as u64) << 56) | (len as u64 & 0xFFFF_FFFF)) as i64;
        match self {
            Word::Ok(n) => pack(OK, n),
            Word::Exception(n) => pack(EXCEPTION, n),
            Word::NeedInput(n) => pack(NEED_INPUT, n),
            Word::Protocol(n) => pack(PROTOCOL, n),
            Word::TooSmall { ticket, needed } => {
                (((RESPONSE_TOO_SMALL as u64) << 56)
                    | ((ticket as u64 & 0xFF_FFFF) << 32)
                    | (needed as u64 & 0xFFFF_FFFF)) as i64
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn words_round_trip() {
        for w in [
            Word::Ok(0),
            Word::Ok(0xFFFF_FFFF),
            Word::Exception(12),
            Word::NeedInput(4),
            Word::Protocol(9),
            Word::TooSmall {
                ticket: 1,
                needed: 70_000,
            },
            Word::TooSmall {
                ticket: 0xFF_FFFF,
                needed: 0,
            },
        ] {
            assert_eq!(Word::decode(w.encode()), Some(w));
        }
    }

    #[test]
    fn malformed_words_are_refused() {
        // unknown status
        assert_eq!(Word::decode(5i64 << 56), None);
        // OK with ticket bits set
        assert_eq!(Word::decode(1i64 << 32), None);
        // too small without a ticket
        assert_eq!(Word::decode((RESPONSE_TOO_SMALL as i64) << 56 | 10), None);
    }
}
