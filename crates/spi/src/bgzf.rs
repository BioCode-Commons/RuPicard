//! Family 8. HTSJDK's writer uses the factory installed by the command
//! template. Synchronous compression and an optional, bounded FIFO of full
//! blocks share one stream handle. Only the caller observes results.
use rupicard_boundary::channel::{Channel, Fault, Transport};

pub const SERVICE: u8 = 8;

pub struct Stream {
    handle: i64,
    pending: u8,
    started: bool,
}

impl Stream {
    pub fn open<T: Transport>(ch: &mut Channel<T>, level: i32) -> Result<Self, Fault> {
        ch.req().i32(level);
        let mut r = ch.call_ok(SERVICE, 0, 0)?;
        let handle = r.i64()?;
        r.end()?;
        if handle <= 0 {
            return Err(Fault::Internal("invalid BGZF handle".into()));
        }
        Ok(Self {
            handle,
            pending: 0,
            started: false,
        })
    }

    /// Send up to eight consecutive blocks. Only the last may be partial.
    /// The response contains complete BGZF members without a terminator.
    pub fn compress<'a, T: Transport>(
        &mut self,
        ch: &'a mut Channel<T>,
        raw: &[u8],
    ) -> Result<&'a [u8], Fault> {
        ch.req().bytes(raw);
        let mut r = ch.call_ok(SERVICE, 1, self.handle)?;
        Ok(r.bytes(r.remaining())?)
    }

    /// At capacity this also takes the oldest result. A failed exchange
    /// poisons this stream: the only subsequent operation must be release.
    pub fn exchange<'a, T: Transport>(
        &mut self,
        ch: &'a mut Channel<T>,
        lanes: u8,
        raw: &[u8],
    ) -> Result<Option<&'a [u8]>, Fault> {
        ch.req().i32(lanes.into()).bytes(raw);
        self.started = true;
        let mut r = ch.call_ok(SERVICE, 3, self.handle)?;
        if self.pending < lanes {
            r.end()?;
            self.pending += 1;
            return Ok(None);
        }
        Ok(Some(r.bytes(r.remaining())?))
    }

    pub fn take<'a, T: Transport>(
        &mut self,
        ch: &'a mut Channel<T>,
    ) -> Result<Option<&'a [u8]>, Fault> {
        if self.pending == 0 {
            return Ok(None);
        }
        ch.req();
        let mut r = ch.call_ok(SERVICE, 4, self.handle)?;
        self.pending -= 1;
        Ok(Some(r.bytes(r.remaining())?))
    }

    pub fn close<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        ch.req();
        let result = ch
            .call_ok(SERVICE, 2, self.handle)
            .and_then(|r| Ok(r.end()?));
        crate::runtime::release(ch, self.handle)?;
        result
    }

    /// Join workers and discard their results without flushing a failed writer.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        let result = if self.started {
            ch.req();
            ch.call_ok(SERVICE, 5, self.handle)
                .and_then(|r| Ok(r.end()?))
        } else {
            Ok(())
        };
        crate::runtime::release(ch, self.handle)?;
        result
    }
}
