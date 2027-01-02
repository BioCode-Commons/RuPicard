//! Port of `picard/util/AsyncIterator.java` (owner: U-BASE).
/*
 * The MIT License
 *
 * Copyright (c) 2009 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */
//! A bounded, single-reader lookahead iterator. Both construction and next
//! synchronously fetch the following item before returning to the caller.
#![allow(non_snake_case)]

use super::thread_pool_executor_with_exceptions::INTERRUPTED;
pub use super::thread_pool_executor_with_exceptions::{
    TaskResult, Throwable, Thrown, WorkerThread,
};
use rupicard_jdk::java::lang::j_str::JStr;
use std::{
    collections::VecDeque,
    panic::{AssertUnwindSafe, catch_unwind},
    sync::{
        Arc, Condvar, Mutex, MutexGuard,
        atomic::{AtomicBool, AtomicI32, Ordering},
    },
    thread::{self, JoinHandle},
    time::{Duration, Instant},
};

const RUNTIME: &str = "java.lang.RuntimeException";
const NPE: &str = "java.lang.NullPointerException";
const OFFER: Duration = Duration::from_secs(2);
const POLL: Duration = Duration::from_secs(5);
const INTERRUPT_CHECK: Duration = Duration::from_millis(10);
static THREADS_CREATED: AtomicI32 = AtomicI32::new(0);

fn lock<T: ?Sized>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

/// Preserve the Java exception hierarchy even for user-defined classes.
#[derive(Clone, Debug)]
pub enum ReaderError {
    Runtime(Throwable),
    Interrupted(Throwable),
}
pub type ReaderResult<T> = Result<T, ReaderError>;

impl ReaderError {
    fn original(self) -> Throwable {
        match self {
            Self::Runtime(t) | Self::Interrupted(t) => t,
        }
    }
}

/// Fallible Java-style callbacks including nullable elements and explicit close.
pub trait CloseableIterator<T>: Send + 'static {
    fn hasNext(&mut self) -> ReaderResult<bool>;
    fn next(&mut self) -> ReaderResult<Option<T>>;
    fn close(&mut self) -> ReaderResult<()>;
}
pub type SharedIterator<T> = Arc<Mutex<dyn CloseableIterator<T>>>;

/// A wake due to timeout must not be confused with an interrupt. In
/// particular, reaching EOF does not signal a blocked queue poll.
struct Queue<T> {
    items: Mutex<VecDeque<T>>,
    capacity: usize,
    not_empty: Condvar,
    not_full: Condvar,
}
impl<T> Queue<T> {
    fn wait<'a>(
        &self,
        signal: &Condvar,
        items: MutexGuard<'a, VecDeque<T>>,
        remaining: Duration,
    ) -> MutexGuard<'a, VecDeque<T>> {
        signal
            .wait_timeout(items, remaining.min(INTERRUPT_CHECK))
            .unwrap_or_else(|e| e.into_inner())
            .0
    }

    fn offer(&self, item: Option<T>, closed: &AtomicBool) -> ReaderResult<()> {
        if closed.load(Ordering::Acquire) {
            return Ok(());
        }
        let item = item.ok_or_else(|| ReaderError::Runtime(Thrown::new(NPE, None)))?;
        while !closed.load(Ordering::Acquire) {
            let mut items = lock(&self.items);
            let start = Instant::now();
            loop {
                if WorkerThread::interrupted() {
                    return Err(ReaderError::Interrupted(Thrown::new(INTERRUPTED, None)));
                }
                if items.len() < self.capacity {
                    items.push_back(item);
                    self.not_empty.notify_one();
                    return Ok(());
                }
                let left = OFFER.saturating_sub(start.elapsed());
                if left.is_zero() {
                    break;
                }
                items = self.wait(&self.not_full, items, left);
            }
        }
        Ok(())
    }
    fn poll(&self) -> TaskResult<Option<T>> {
        let mut items = lock(&self.items);
        let start = Instant::now();
        loop {
            if WorkerThread::interrupted() {
                return Err(interrupted("Interrupted queueing item for writing."));
            }
            if let Some(value) = items.pop_front() {
                self.not_full.notify_one();
                return Ok(Some(value));
            }
            let left = POLL.saturating_sub(start.elapsed());
            if left.is_zero() {
                return Ok(None);
            }
            items = self.wait(&self.not_empty, items, left);
        }
    }
}

fn interrupted(message: &str) -> Throwable {
    Thrown::with_cause(RUNTIME, Some(message), Some(Thrown::new(INTERRUPTED, None)))
}

struct ReaderRunnable<T> {
    underlying: Option<SharedIterator<T>>,
    queue: Queue<T>,
    closed: AtomicBool,
    done: AtomicBool,
    failure: Mutex<Option<ReaderError>>,
    finished: Condvar,
}
impl<T: Send + 'static> ReaderRunnable<T> {
    fn isDone(&self) -> bool {
        self.done.load(Ordering::Acquire)
    }
    fn run(&self) {
        let result = catch_unwind(AssertUnwindSafe(|| {
            let mut eof = false;
            while !self.closed.load(Ordering::Acquire) && !eof {
                let step = (|| {
                    let source=self.underlying.as_ref().ok_or_else(||{
                        ReaderError::Runtime(Thrown::new(NPE,Some(concat!(
                            "Cannot invoke \"htsjdk.samtools.util.CloseableIterator.hasNext()\" ",
                            "because \"this.this$0.underlyingIterator\" is null"
                        ))))
                    })?;
                    if !lock(source).hasNext()? {
                        eof = true;
                        return Ok(());
                    }
                    // Even if close is called inside hasNext, next still runs.
                    let item = lock(source).next()?;
                    self.queue.offer(item, &self.closed)
                })();
                match step {
                    Ok(()) | Err(ReaderError::Interrupted(_)) => {}
                    Err(failure) => return Some(failure),
                }
            }
            None
        }));
        let error = match result {
            Ok(error) => error,
            Err(payload) => {
                if let Some(e) = payload.downcast_ref::<ReaderError>() {
                    Some(e.clone())
                } else if let Some(e) = payload.downcast_ref::<Throwable>() {
                    Some(ReaderError::Runtime(e.clone()))
                } else {
                    let message = payload
                        .downcast_ref::<&str>()
                        .copied()
                        .or_else(|| payload.downcast_ref::<String>().map(String::as_str));
                    Some(ReaderError::Runtime(Thrown::new(RUNTIME, message)))
                }
            }
        };
        let mut failure = lock(&self.failure);
        if failure.is_none() {
            *failure = error;
        }
        self.done.store(true, Ordering::Release);
        self.finished.notify_all();
    }
}

pub struct AsyncIterator<T> {
    runnable: Arc<ReaderRunnable<T>>,
    join: Option<JoinHandle<()>>,
    theNext: Option<T>,
}
impl<T: Send + 'static> AsyncIterator<T> {
    pub const DEFAULT_QUEUE_SIZE: i32 = 2000;
    pub fn new(
        underlyingIterator: Option<SharedIterator<T>>,
        queueSize: i32,
        threadNamePrefix: Option<&str>,
    ) -> TaskResult<Self> {
        if queueSize <= 0 {
            return Err(Thrown::new("java.lang.IllegalArgumentException", None));
        }
        // The fixed 64-bit JVM reserves two header words for Object[].
        // ArrayBlockingQueue rejects impossible lengths before thread naming.
        if queueSize > i32::MAX - 2 {
            return Err(Thrown::new(
                "java.lang.OutOfMemoryError",
                Some("Requested array size exceeds VM limit"),
            ));
        }
        let runnable = Arc::new(ReaderRunnable {
            underlying: underlyingIterator,
            closed: AtomicBool::new(false),
            done: AtomicBool::new(false),
            failure: Mutex::new(None),
            finished: Condvar::new(),
            queue: Queue {
                items: Mutex::new(VecDeque::new()),
                capacity: queueSize as usize,
                not_empty: Condvar::new(),
                not_full: Condvar::new(),
            },
        });
        // The original volatile postfix increment is a separate read and write.
        let number = THREADS_CREATED.load(Ordering::SeqCst);
        THREADS_CREATED.store(number.wrapping_add(1), Ordering::SeqCst);
        let name = format!("{}{number}", threadNamePrefix.unwrap_or("null"));
        let runner = runnable.clone();
        // Native names cannot contain a NUL. Keep the original logical name.
        let join = thread::Builder::new()
            .name(name.replace('\0', "\u{fffd}"))
            .spawn(move || {
                runner.run();
            })
            .map_err(|e| Thrown::new("java.lang.OutOfMemoryError", Some(&e.to_string())))?;
        let mut iterator = Self {
            runnable,
            join: Some(join),
            theNext: None,
        };
        iterator.getNext()?;
        Ok(iterator)
    }

    // Return the displaced reference without requiring T to implement Clone.
    // A previously reported failure leaves the old lookahead intact.
    fn getNext(&mut self) -> TaskResult<Option<T>> {
        self.assertOpen()?;
        self.checkAndRethrow()?;
        let old = self.theNext.take();
        while !lock(&self.runnable.queue.items).is_empty() || !self.runnable.isDone() {
            self.theNext = self.runnable.queue.poll()?;
            self.checkAndRethrow()?;
            if self.theNext.is_some() {
                break;
            }
        }
        self.checkAndRethrow()?;
        Ok(old)
    }
    pub fn hasNext(&self) -> TaskResult<bool> {
        self.assertOpen()?;
        Ok(self.theNext.is_some())
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> TaskResult<T> {
        self.assertOpen()?;
        if !self.hasNext()? {
            return Err(Thrown::new("java.util.NoSuchElementException", None));
        }
        self.getNext()?
            .ok_or_else(|| Thrown::new("java.util.NoSuchElementException", None))
    }
    pub fn remove(&self) -> TaskResult<()> {
        Err(Thrown::new("java.lang.UnsupportedOperationException", None))
    }
    pub fn close(&mut self) -> TaskResult<()> {
        self.checkAndRethrow()?;
        self.assertOpen()?;
        self.runnable.closed.store(true, Ordering::Release);
        {
            let mut failure = lock(&self.runnable.failure);
            while !self.runnable.isDone() {
                if WorkerThread::interrupted() {
                    return Err(interrupted("Interrupted waiting on reader thread."));
                }
                failure = self
                    .runnable
                    .finished
                    .wait_timeout(failure, INTERRUPT_CHECK)
                    .unwrap_or_else(|e| e.into_inner())
                    .0;
            }
        }
        if let Some(handle) = self.join.take() {
            let _ = handle.join();
        }
        if let Some(ref source) = self.runnable.underlying {
            lock(source).close().map_err(ReaderError::original)?;
        }
        self.checkAndRethrow()?;
        let remaining = std::mem::take(&mut *lock(&self.runnable.queue.items));
        drop(remaining);
        Ok(())
    }
    fn assertOpen(&self) -> TaskResult<()> {
        if self.isClosed() {
            return Err(Thrown::new(RUNTIME, Some("AsyncIterator already closed.")));
        }
        Ok(())
    }
    fn checkAndRethrow(&self) -> TaskResult<()> {
        match &*lock(&self.runnable.failure) {
            None => Ok(()),
            Some(ReaderError::Runtime(t)) => Err(t.clone()),
            Some(ReaderError::Interrupted(t)) => {
                let mut message = JStr::from(t.class);
                if let Some(text) = &t.message {
                    message.push_str(": ");
                    message.push_jstr(text);
                }
                Err(Arc::new(Thrown {
                    class: RUNTIME,
                    message: Some(message),
                    cause: Some(t.clone()),
                }))
            }
        }
    }
    pub fn isClosed(&self) -> bool {
        self.runnable.closed.load(Ordering::Acquire)
    }
}

impl<T> Drop for AsyncIterator<T> {
    fn drop(&mut self) {
        // Explicit close alone invokes the underlying close callback.
        self.runnable.closed.store(true, Ordering::Release);
    }
}
