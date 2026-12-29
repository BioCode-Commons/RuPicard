//! One producer and one consumer. Each transfer stops at the end of the backing array.
use crate::helpers::{exceptions, jvm_heap};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::sync::{Condvar, Mutex};

struct State {
    bytes: Vec<u8>,
    next_write: usize,
    next_read: usize,
    readable: usize,
    closed: bool,
}

pub struct CircularByteBuffer {
    capacity: usize,
    state: Mutex<State>,
    changed: Condvar,
}

type Result<T> = std::result::Result<T, JavaException>;
fn range(start: i32, size: i32, available: usize, len: usize) -> Result<std::ops::Range<usize>> {
    // System.arraycopy names the array and the range in its message.
    let bad = || exceptions::without_message("java.lang.ArrayIndexOutOfBoundsException");
    let pos = usize::try_from(start).map_err(|_| bad())?;
    let n = usize::try_from(size).map_err(|_| bad())?.min(available);
    let end = pos.checked_add(n).filter(|&x| x <= len).ok_or_else(bad)?;
    Ok(pos..end)
}
#[allow(non_snake_case)]
impl CircularByteBuffer {
    pub fn new(size: i32) -> Result<Self> {
        let capacity = jvm_heap::array_length(size, 1)?;
        Ok(Self {
            capacity,
            state: Mutex::new(State {
                bytes: vec![0; capacity],
                next_write: 0,
                next_read: 0,
                readable: 0,
                closed: false,
            }),
            changed: Condvar::new(),
        })
    }
    pub fn write(&self, bytes: &[u8], start: i32, size: i32) -> Result<i32> {
        let mut s = self.state.lock().unwrap();
        if s.closed {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "Cannot write to closed buffer.",
            ));
        }
        // Match the reference's single wait, including the close-while-waiting case.
        if s.readable == self.capacity {
            s = self.changed.wait(s).unwrap();
        }
        let pos = s.next_write;
        let src = range(
            start,
            size,
            (self.capacity - pos).min(self.capacity - s.readable),
            bytes.len(),
        )?;
        let n = src.len();
        s.bytes[pos..pos + n].copy_from_slice(&bytes[src]);
        s.readable += n;
        s.next_write = (pos + n)
            .checked_rem(self.capacity)
            .ok_or_else(|| exceptions::error("java.lang.ArithmeticException", "/ by zero"))?;
        self.changed.notify_one();
        Ok(n as i32)
    }
    pub fn read(&self, bytes: &mut [u8], start: i32, size: i32) -> Result<i32> {
        let mut s = self.state.lock().unwrap();
        if s.readable == 0 && !s.closed {
            s = self.changed.wait(s).unwrap();
        }
        let pos = s.next_read;
        let dst = range(
            start,
            size,
            (self.capacity - pos).min(s.readable),
            bytes.len(),
        )?;
        let n = dst.len();
        bytes[dst].copy_from_slice(&s.bytes[pos..pos + n]);
        s.readable -= n;
        s.next_read = (pos + n)
            .checked_rem(self.capacity)
            .ok_or_else(|| exceptions::error("java.lang.ArithmeticException", "/ by zero"))?;
        self.changed.notify_one();
        Ok(n as i32)
    }
    pub fn close(&self) {
        self.state.lock().unwrap().closed = true;
        self.changed.notify_one();
    }
    pub fn isClosed(&self) -> bool {
        self.state.lock().unwrap().closed
    }
    pub fn getCapacity(&self) -> i32 {
        self.capacity as i32
    }
    pub fn getBytesAvailableToRead(&self) -> i32 {
        self.state.lock().unwrap().readable as i32
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn transfers_stop_at_wrap_and_drain_after_close() {
        let q = CircularByteBuffer::new(5).unwrap();
        let mut buf = [0; 6];
        assert_eq!(q.write(b"abcde", 0, 4), Ok(4));
        assert_eq!(q.read(&mut buf, 1, 3), Ok(3));
        assert_eq!(&buf[1..4], b"abc");
        assert_eq!(q.write(b"efghi", 0, 5), Ok(1));
        assert_eq!(q.write(b"efghi", 1, 4), Ok(3));
        q.close();
        assert_eq!(q.getBytesAvailableToRead(), 5);
        assert_eq!(q.read(&mut buf, 0, 6), Ok(2));
        assert_eq!(q.read(&mut buf, 2, 4), Ok(3));
        assert_eq!(&buf[..5], b"defgh");
        assert_eq!(q.read(&mut buf, 0, 6), Ok(0));
        assert!(q.write(b"x", 0, 1).is_err());
    }
    #[test]
    fn negative_capacity_and_invalid_ranges() {
        assert!(CircularByteBuffer::new(-1).is_err());
        let q = CircularByteBuffer::new(1).unwrap();
        assert!(q.write(&[], 0, 1).is_err());
        assert_eq!(q.getBytesAvailableToRead(), 0);
        assert_eq!(q.write(b"x", 0, 8), Ok(1));
        assert!(q.read(&mut [], 0, 1).is_err());
        assert_eq!(q.getBytesAvailableToRead(), 1);
    }
}
