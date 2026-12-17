//! Family 8. HTSJDK's writer uses the factory installed by the command
//! template. Keep its compressor across every block of one output stream.
use rupicard_boundary::channel::{Channel, Fault, Transport};

pub const SERVICE: u8 = 8;

pub struct Stream(i64);

impl Stream {
    pub fn open<T: Transport>(ch: &mut Channel<T>, level: i32) -> Result<Self, Fault> {
        ch.req().i32(level);
        let mut r = ch.call_ok(SERVICE, 0, 0)?;
        let handle = r.i64()?;
        r.end()?;
        if handle <= 0 {
            return Err(Fault::Internal("invalid BGZF handle".into()));
        }
        Ok(Self(handle))
    }

    /// Send up to eight consecutive blocks. Only the last may be partial.
    /// The response contains complete BGZF members without a terminator.
    pub fn compress<'a, T: Transport>(
        &mut self,
        ch: &'a mut Channel<T>,
        raw: &[u8],
    ) -> Result<&'a [u8], Fault> {
        ch.req().bytes(raw);
        let mut r = ch.call_ok(SERVICE, 1, self.0)?;
        Ok(r.bytes(r.remaining())?)
    }

    pub fn close<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        ch.req();
        let result = ch.call_ok(SERVICE, 2, self.0).and_then(|r| Ok(r.end()?));
        self.release(ch)?;
        result
    }

    /// Discard without flushing when a writer has to be abandoned.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        crate::runtime::release(ch, self.0)
    }
}
