//! Family 10. Column batches for Picard's read-end sort when int subtraction
//! can overflow. The two lists have separate handles and spill thresholds.
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};

pub const SERVICE: u8 = 10;

#[derive(Clone, Copy, Debug, Default)]
pub struct End {
    pub library: i16,
    pub barcode: [i32; 3],
    pub first: (i32, i32),
    pub orientation: u8,
    pub second: (i32, i32),
    pub tile: i16,
    pub x: i32,
    pub y: i32,
    pub index: i64,
    pub mate_index: i64,
    pub rg: i16,
    pub optical_orientation: u8,
    pub score: i16,
}

pub struct Sort {
    handle: i64,
    barcodes: bool,
    batch: usize,
    limit: usize,
    count: usize,
    rows: Vec<End>,
}

impl Sort {
    pub fn open<T: Transport>(
        ch: &mut Channel<T>,
        caps: &Caps,
        barcodes: bool,
        limit: i32,
        dirs: &[String],
    ) -> Result<Self, Fault> {
        let width = if barcodes { 62 } else { 50 };
        let batch = caps.records.min(caps.bytes.saturating_sub(4) / width) as usize;
        if batch == 0 || limit <= 0 {
            return Err(Fault::Internal("invalid read-end sort bounds".into()));
        }
        ch.req().bool(barcodes).i32(limit).strs(dirs)?;
        let mut r = ch.call_ok(SERVICE, 0, 0)?;
        let handle = r.i64()?;
        r.end()?;
        if handle <= 0 {
            return Err(Fault::Internal("invalid read-end sort handle".into()));
        }
        Ok(Self {
            handle,
            barcodes,
            batch,
            limit: limit as usize,
            count: 0,
            rows: Vec::new(),
        })
    }

    pub fn add<T: Transport>(&mut self, ch: &mut Channel<T>, row: End) -> Result<(), Fault> {
        // The first add *after* a full run can throw from spillToDisk.
        // Send it now, before any later log, fragment, mate or pair.
        let spill = self.count == self.limit;
        self.count = if spill { 1 } else { self.count + 1 };
        self.rows.push(row);
        if spill || self.rows.len() == self.batch {
            self.flush(ch)?;
        }
        Ok(())
    }

    fn flush<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if self.rows.is_empty() {
            return Ok(());
        }
        let w = ch.req();
        w.count(self.rows.len())?;
        for e in &self.rows {
            w.i16(e.library);
        }
        for e in &self.rows {
            w.i32(e.first.0);
        }
        for e in &self.rows {
            w.i32(e.first.1);
        }
        for e in &self.rows {
            w.u8(e.orientation);
        }
        for e in &self.rows {
            w.i32(e.second.0);
        }
        for e in &self.rows {
            w.i32(e.second.1);
        }
        for e in &self.rows {
            w.i16(e.tile);
        }
        for e in &self.rows {
            w.i32(e.x);
        }
        for e in &self.rows {
            w.i32(e.y);
        }
        for e in &self.rows {
            w.i64(e.index);
        }
        for e in &self.rows {
            w.i64(e.mate_index);
        }
        for e in &self.rows {
            w.i16(e.rg);
        }
        for e in &self.rows {
            w.u8(e.optical_orientation);
        }
        for e in &self.rows {
            w.i16(e.score);
        }
        if self.barcodes {
            for i in 0..3 {
                for e in &self.rows {
                    w.i32(e.barcode[i]);
                }
            }
        }
        ch.call_ok(SERVICE, 1, self.handle)?.end()?;
        self.rows.clear();
        Ok(())
    }

    pub fn done<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        self.flush(ch)?;
        ch.req();
        ch.call_ok(SERVICE, 2, self.handle)?.end()?;
        Ok(())
    }

    /// The first request starts iteration (and sorts an unspilled list).
    pub fn next<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<&[End], Fault> {
        ch.req().count(self.batch)?;
        let mut r = ch.call_ok(SERVICE, 3, self.handle)?;
        let n = r.count(if self.barcodes { 62 } else { 50 })?;
        if n > self.batch {
            return Err(Fault::Internal("oversize read-end batch".into()));
        }
        self.rows.resize(n, End::default());
        for e in &mut self.rows {
            e.library = r.i16()?;
        }
        for e in &mut self.rows {
            e.first.0 = r.i32()?;
        }
        for e in &mut self.rows {
            e.first.1 = r.i32()?;
        }
        for e in &mut self.rows {
            e.orientation = r.u8()?;
        }
        for e in &mut self.rows {
            e.second.0 = r.i32()?;
        }
        for e in &mut self.rows {
            e.second.1 = r.i32()?;
        }
        for e in &mut self.rows {
            e.tile = r.i16()?;
        }
        for e in &mut self.rows {
            e.x = r.i32()?;
        }
        for e in &mut self.rows {
            e.y = r.i32()?;
        }
        for e in &mut self.rows {
            e.index = r.i64()?;
        }
        for e in &mut self.rows {
            e.mate_index = r.i64()?;
        }
        for e in &mut self.rows {
            e.rg = r.i16()?;
        }
        for e in &mut self.rows {
            e.optical_orientation = r.u8()?;
        }
        for e in &mut self.rows {
            e.score = r.i16()?;
        }
        if self.barcodes {
            for i in 0..3 {
                for e in &mut self.rows {
                    e.barcode[i] = r.i32()?;
                }
            }
        }
        r.end()?;
        Ok(&self.rows)
    }

    pub fn cleanup<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        ch.req();
        let cleanup = ch
            .call_ok(SERVICE, 4, self.handle)
            .and_then(|r| Ok(r.end()?));
        crate::runtime::release(ch, self.handle)?;
        cleanup
    }
}
