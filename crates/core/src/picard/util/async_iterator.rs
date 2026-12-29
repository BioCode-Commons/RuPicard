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

use crate::helpers::exceptions::{Outcome, caused, error, null, without_message};
use ruhtsjdk::htsjdk::samtools::util::CloseableIterator as HtsIterator;
use rupicard_jdk::java::lang::throwable::{JResult, ThrowableRef};
use std::{
    cell::RefCell,
    collections::VecDeque,
    ops::Deref,
    panic::{AssertUnwindSafe, catch_unwind},
    sync::{
        Arc, Condvar, Mutex, MutexGuard,
        atomic::{AtomicBool, AtomicI32, Ordering},
        mpsc,
    },
    thread::{self, JoinHandle},
    time::{Duration, Instant},
};

const RUNTIME: &str = "java.lang.RuntimeException";
const NPE: &str = "java.lang.NullPointerException";
const OFFER: Duration = Duration::from_secs(2);
const INTERRUPTED: &str = "java.lang.InterruptedException";
const POLL: Duration = Duration::from_secs(5);
const INTERRUPT_CHECK: Duration = Duration::from_millis(10);
static THREADS_CREATED: AtomicI32 = AtomicI32::new(0);

fn lock<T: ?Sized>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

struct ThreadState {
    name: String,
    interrupted: Mutex<bool>,
    wake: Condvar,
}

#[derive(Clone)]
pub struct WorkerThread(Arc<ThreadState>);

thread_local! {
    static CURRENT: RefCell<WorkerThread> = RefCell::new(WorkerThread::named(thread::current().name().unwrap_or("main").into()));
}

impl WorkerThread {
    fn named(name: String) -> Self {
        Self(Arc::new(ThreadState {
            name,
            interrupted: Mutex::new(false),
            wake: Condvar::new(),
        }))
    }
    pub fn current() -> Self {
        CURRENT.with_borrow(Clone::clone)
    }
    pub fn getName(&self) -> &str {
        &self.0.name
    }
    pub fn interrupt(&self) {
        *lock(&self.0.interrupted) = true;
        self.0.wake.notify_all();
    }
    pub fn isInterrupted(&self) -> bool {
        *lock(&self.0.interrupted)
    }
    pub fn interrupted() -> bool {
        CURRENT.with_borrow(|t| std::mem::take(&mut *lock(&t.0.interrupted)))
    }
    pub fn sleep(duration: Duration) -> JResult<()> {
        let t = Self::current();
        let flag = lock(&t.0.interrupted);
        let (mut flag, _) =
            t.0.wake
                .wait_timeout_while(flag, duration, |v| !*v)
                .unwrap_or_else(|e| e.into_inner());
        if std::mem::take(&mut *flag) {
            Err(error(INTERRUPTED, "sleep interrupted"))
        } else {
            Ok(())
        }
    }
}

/// Preserve the Java exception hierarchy even for user-defined classes.
#[derive(Clone, Debug)]
pub enum ReaderError {
    Error(ThrowableRef),
    Runtime(ThrowableRef),
    Checked(ThrowableRef),
    Interrupted(ThrowableRef),
}
pub type ReaderResult<T> = Result<T, ReaderError>;

impl ReaderError {
    fn original(self) -> ThrowableRef {
        match self {
            Self::Error(t) | Self::Runtime(t) | Self::Checked(t) | Self::Interrupted(t) => t,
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

/// Adapter for native RuHTSJDK iterators whose callbacks are infallible.
pub struct HtsSource<I>(pub I);
impl<I: HtsIterator + Send + 'static> CloseableIterator<I::Item> for HtsSource<I> {
    fn hasNext(&mut self) -> ReaderResult<bool> {
        Ok(self.0.hasNext())
    }
    fn next(&mut self) -> ReaderResult<Option<I::Item>> {
        Ok(self.0.next())
    }
    fn close(&mut self) -> ReaderResult<()> {
        self.0.close();
        Ok(())
    }
}

/// Reader threads may be left behind on process exit, like Java daemons.
#[derive(Clone)]
pub struct ReaderThread {
    worker: WorkerThread,
    name: Arc<str>,
}
impl Deref for ReaderThread {
    type Target = WorkerThread;
    fn deref(&self) -> &WorkerThread {
        &self.worker
    }
}
impl ReaderThread {
    pub fn getName(&self) -> &str {
        &self.name
    }
    pub fn isDaemon(&self) -> bool {
        true
    }
}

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
        let item = item.ok_or_else(|| ReaderError::Runtime(without_message(NPE).into()))?;
        while !closed.load(Ordering::Acquire) {
            let mut items = lock(&self.items);
            let start = Instant::now();
            loop {
                if WorkerThread::interrupted() {
                    return Err(ReaderError::Interrupted(
                        without_message(INTERRUPTED).into(),
                    ));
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
    fn poll(&self) -> Outcome<Option<T>> {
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

fn interrupted(message: &str) -> ThrowableRef {
    caused(error(RUNTIME, message), without_message(INTERRUPTED))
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
                    let source = self.underlying.as_ref().ok_or_else(|| {
                        ReaderError::Runtime(null(concat!(
                            "Cannot invoke \"htsjdk.samtools.util.CloseableIterator.hasNext()\" ",
                            "because \"this.this$0.underlyingIterator\" is null"
                        )).into())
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
        let failed = match result {
            Ok(failed) => failed,
            Err(payload) => {
                if let Some(e) = payload.downcast_ref::<ReaderError>() {
                    Some(e.clone())
                } else if let Some(e) = payload.downcast_ref::<ThrowableRef>() {
                    Some(ReaderError::Runtime(e.clone()))
                } else {
                    let message = payload
                        .downcast_ref::<&str>()
                        .copied()
                        .or_else(|| payload.downcast_ref::<String>().map(String::as_str));
                    let thrown =
                        message.map_or_else(|| without_message(RUNTIME), |m| error(RUNTIME, m));
                    Some(ReaderError::Runtime(thrown.into()))
                }
            }
        };
        let mut failure = lock(&self.failure);
        if failure.is_none() {
            *failure = failed;
        }
        self.done.store(true, Ordering::Release);
        self.finished.notify_all();
    }
}

pub struct AsyncIterator<T> {
    runnable: Arc<ReaderRunnable<T>>,
    reader: ReaderThread,
    join: Option<JoinHandle<()>>,
    theNext: Option<T>,
}
impl<T: Send + 'static> AsyncIterator<T> {
    pub const DEFAULT_QUEUE_SIZE: i32 = 2000;
    pub fn new(
        underlyingIterator: Option<SharedIterator<T>>,
        queueSize: i32,
        threadNamePrefix: Option<&str>,
    ) -> Outcome<Self> {
        if queueSize <= 0 {
            return Err(without_message("java.lang.IllegalArgumentException").into());
        }
        // The fixed 64-bit JVM reserves two header words for Object[].
        // ArrayBlockingQueue rejects impossible lengths before thread naming.
        if queueSize > i32::MAX - 2 {
            let message = "Requested array size exceeds VM limit";
            return Err(error("java.lang.OutOfMemoryError", message).into());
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
        let (started, worker) = mpsc::channel();
        // Native names cannot contain a NUL. Keep the original logical name.
        let join = thread::Builder::new()
            .name(name.replace('\0', "\u{fffd}"))
            .spawn(move || {
                let _ = started.send(WorkerThread::current());
                runner.run();
            })
            .map_err(|e| ThrowableRef::from(error("java.lang.OutOfMemoryError", e.to_string())))?;
        let worker = worker
            .recv()
            .map_err(|_| ThrowableRef::from(without_message("java.lang.InternalError")))?;
        let mut iterator = Self {
            runnable,
            reader: ReaderThread {
                worker,
                name: name.into(),
            },
            join: Some(join),
            theNext: None,
        };
        iterator.getNext()?;
        Ok(iterator)
    }

    // Return the displaced reference without requiring T to implement Clone.
    // A previously reported failure leaves the old lookahead intact.
    fn getNext(&mut self) -> Outcome<Option<T>> {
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
    pub fn hasNext(&self) -> Outcome<bool> {
        self.assertOpen()?;
        Ok(self.theNext.is_some())
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Outcome<T> {
        self.assertOpen()?;
        if !self.hasNext()? {
            return Err(without_message("java.util.NoSuchElementException").into());
        }
        self.getNext()?
            .ok_or_else(|| without_message("java.util.NoSuchElementException").into())
    }
    pub fn remove(&self) -> Outcome<()> {
        Err(without_message("java.lang.UnsupportedOperationException").into())
    }
    pub fn close(&mut self) -> Outcome<()> {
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
    fn assertOpen(&self) -> Outcome<()> {
        if self.isClosed() {
            return Err(error(RUNTIME, "AsyncIterator already closed.").into());
        }
        Ok(())
    }
    fn checkAndRethrow(&self) -> Outcome<()> {
        match &*lock(&self.runnable.failure) {
            None => Ok(()),
            Some(ReaderError::Runtime(t) | ReaderError::Error(t)) => Err(t.clone()),
            Some(ReaderError::Checked(t) | ReaderError::Interrupted(t)) => {
                Err(caused(error(RUNTIME, t.toString()), t.clone()))
            }
        }
    }
    pub fn reader(&self) -> ReaderThread {
        self.reader.clone()
    }
    pub fn isDone(&self) -> bool {
        self.runnable.isDone()
    }
    pub fn isClosed(&self) -> bool {
        self.runnable.closed.load(Ordering::Acquire)
    }
    pub fn queueSize(&self) -> i32 {
        lock(&self.runnable.queue.items).len() as i32
    }
}

impl<T> Drop for AsyncIterator<T> {
    fn drop(&mut self) {
        // Explicit close alone invokes the underlying close callback.
        self.runnable.closed.store(true, Ordering::Release);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::mpsc::{Receiver, Sender};

    const LIMIT: Duration = Duration::from_secs(5);

    fn wait_done<T: Send + 'static>(it: &AsyncIterator<T>) {
        let shared = &it.runnable;
        let status = lock(&shared.failure);
        let (status, _) = shared
            .finished
            .wait_timeout_while(status, LIMIT, |_| !shared.isDone())
            .unwrap();
        drop(status);
        assert!(it.isDone());
    }

    #[test]
    fn invalid_capacity_precedes_source_access() {
        for capacity in [i32::MAX - 1, i32::MAX] {
            let e = AsyncIterator::<usize>::new(None, capacity, None)
                .err()
                .unwrap();
            assert_eq!(e.class(), "java.lang.OutOfMemoryError");
            assert_eq!(
                e.getMessage().unwrap().to_string(),
                "Requested array size exceeds VM limit"
            );
        }
        for capacity in [i32::MIN, -1, 0] {
            let e = AsyncIterator::<usize>::new(None, capacity, None)
                .err()
                .unwrap();
            assert_eq!(e.class(), "java.lang.IllegalArgumentException");
            assert_eq!(e.getMessage(), None);
        }
        assert_eq!(AsyncIterator::<usize>::DEFAULT_QUEUE_SIZE, 2000);
    }

    struct Native {
        values: VecDeque<Arc<i32>>,
        closed_by: Option<thread::ThreadId>,
    }
    impl Iterator for Native {
        type Item = Arc<i32>;
        fn next(&mut self) -> Option<Self::Item> {
            self.values.pop_front()
        }
    }
    impl HtsIterator for Native {
        fn hasNext(&mut self) -> bool {
            !self.values.is_empty()
        }
        fn close(&mut self) {
            self.closed_by = Some(thread::current().id());
        }
    }

    #[test]
    fn ruhtsjdk_adapter_preserves_order_identity_and_explicit_close() {
        let values = (0..64).map(Arc::new).collect::<VecDeque<_>>();
        let source = Arc::new(Mutex::new(HtsSource(Native {
            values: values.clone(),
            closed_by: None,
        })));
        let mut it = AsyncIterator::new(Some(source.clone()), 64, None).unwrap();
        wait_done(&it);
        assert!(it.reader().getName().starts_with("null"));
        assert!(it.reader().isDaemon());
        assert_eq!(it.queueSize(), 63);
        for value in values {
            assert!(it.hasNext().unwrap());
            assert!(it.hasNext().unwrap());
            assert!(Arc::ptr_eq(&it.next().unwrap(), &value));
        }
        assert!(!it.hasNext().unwrap());
        assert_eq!(
            it.next().unwrap_err().class(),
            "java.util.NoSuchElementException"
        );
        assert!(lock(&source).0.closed_by.is_none());
        it.close().unwrap();
        assert_eq!(lock(&source).0.closed_by, Some(thread::current().id()));
        assert_eq!(it.close().unwrap_err().class(), RUNTIME);
        assert_eq!(it.hasNext().unwrap_err().class(), RUNTIME);
        assert_eq!(it.next().unwrap_err().class(), RUNTIME);
        assert_eq!(
            it.remove().unwrap_err().class(),
            "java.lang.UnsupportedOperationException"
        );
    }

    struct Gate {
        ready: Sender<()>,
        resume: Receiver<ReaderResult<bool>>,
        n: i32,
        closes: i32,
        close_err: Option<ReaderError>,
        null_item: bool,
    }

    impl CloseableIterator<i32> for Gate {
        fn hasNext(&mut self) -> ReaderResult<bool> {
            match self.n {
                0 => Ok(true),
                1 => {
                    self.ready.send(()).unwrap();
                    self.resume.recv_timeout(LIMIT).unwrap()
                }
                _ => Ok(false),
            }
        }
        fn next(&mut self) -> ReaderResult<Option<i32>> {
            self.n += 1;
            Ok(if self.null_item && self.n == 2 {
                None
            } else {
                Some(self.n)
            })
        }
        fn close(&mut self) -> ReaderResult<()> {
            self.closes += 1;
            self.close_err.clone().map_or(Ok(()), Err)
        }
    }

    type Fixture = (
        AsyncIterator<i32>,
        Arc<Mutex<Gate>>,
        Sender<ReaderResult<bool>>,
    );
    fn gate(null_item: bool) -> Fixture {
        let (ready, entered) = mpsc::channel();
        let (release, resume) = mpsc::channel();
        let source = Arc::new(Mutex::new(Gate {
            ready,
            resume,
            n: 0,
            closes: 0,
            close_err: None,
            null_item,
        }));
        let it = AsyncIterator::new(Some(source.clone()), 1, Some("async")).unwrap();
        entered.recv_timeout(LIMIT).unwrap();
        (it, source, release)
    }

    #[test]
    fn reader_errors_are_sticky_and_precede_close() {
        for (class, wrap) in [
            ("java.lang.AssertionError", false),
            ("java.io.IOException", true),
            ("java.lang.IllegalArgumentException", false),
        ] {
            let (mut it, source, release) = gate(false);
            let original = ThrowableRef::from(error(class, "late"));
            let fault = if wrap {
                ReaderError::Checked(original.clone())
            } else if class.ends_with("Error") {
                ReaderError::Error(original.clone())
            } else {
                ReaderError::Runtime(original.clone())
            };
            release.send(Err(fault)).unwrap();
            wait_done(&it);
            assert!(it.hasNext().unwrap());
            let first = it.next().unwrap_err();
            assert!(it.hasNext().unwrap());
            let again = it.close().unwrap_err();
            if wrap {
                assert_eq!(first.class(), RUNTIME);
                assert!(!first.ptr_eq(&again));
                assert!(first.getCause().unwrap().ptr_eq(&original));
                assert!(again.getCause().unwrap().ptr_eq(&original));
            } else {
                assert!(first.ptr_eq(&original));
                assert!(again.ptr_eq(&original));
            }
            assert!(!it.isClosed());
            assert_eq!(lock(&source).closes, 0);
        }
    }

    #[test]
    fn null_element_fails_in_offer_without_displacing_cached_item() {
        let (mut it, _, release) = gate(true);
        release.send(Ok(true)).unwrap();
        wait_done(&it);
        assert!(it.hasNext().unwrap());
        let error = it.next().unwrap_err();
        assert_eq!(error.class(), NPE);
        assert!(error.getMessage().is_none());
        assert!(it.hasNext().unwrap());
    }

    #[test]
    fn interrupt_during_poll_discards_lookahead() {
        let (mut it, source, release) = gate(false);
        WorkerThread::current().interrupt();
        let e = it.next().unwrap_err();
        assert_eq!(e.class(), RUNTIME);
        assert_eq!(e.getCause().unwrap().class(), INTERRUPTED);
        assert!(!WorkerThread::interrupted());
        assert!(!it.hasNext().unwrap());
        assert_eq!(
            it.next().unwrap_err().class(),
            "java.util.NoSuchElementException"
        );
        release.send(Ok(false)).unwrap();
        wait_done(&it);
        it.close().unwrap();
        assert_eq!(lock(&source).closes, 1);
    }

    #[test]
    fn interrupted_join_marks_closed_without_calling_source_close() {
        let (mut it, source, release) = gate(false);
        WorkerThread::current().interrupt();
        let e = it.close().unwrap_err();
        assert_eq!(e.getCause().unwrap().class(), INTERRUPTED);
        assert!(!WorkerThread::interrupted());
        assert!(it.isClosed());
        release.send(Ok(true)).unwrap();
        wait_done(&it);
        assert_eq!(it.queueSize(), 0);
        assert_eq!(lock(&source).n, 2);
        assert_eq!(lock(&source).closes, 0);
        assert_eq!(it.close().unwrap_err().class(), RUNTIME);
    }

    #[test]
    fn failure_during_join_is_checked_after_underlying_close() {
        let (it, source, release) = gate(false);
        let shared = it.runnable.clone();
        let handle = thread::spawn(move || {
            let mut it = it;
            it.close()
        });
        let start = Instant::now();
        while !shared.closed.load(Ordering::Acquire) {
            assert!(start.elapsed() < LIMIT);
            thread::yield_now();
        }
        let failure = ThrowableRef::from(without_message(RUNTIME));
        release
            .send(Err(ReaderError::Runtime(failure.clone())))
            .unwrap();
        assert!(handle.join().unwrap().unwrap_err().ptr_eq(&failure));
        assert_eq!(lock(&source).closes, 1);
    }

    #[test]
    fn failing_close_leaves_queue_intact() {
        let (mut it, source, release) = gate(false);
        release.send(Ok(true)).unwrap();
        wait_done(&it);
        let e = ThrowableRef::from(without_message("java.lang.IllegalStateException"));
        lock(&source).close_err = Some(ReaderError::Runtime(e.clone()));
        assert!(it.close().unwrap_err().ptr_eq(&e));
        assert!(it.isClosed());
        assert_eq!(it.queueSize(), 1);
        assert_eq!(lock(&source).closes, 1);
    }

    struct SelfInterrupt(i32);
    impl CloseableIterator<i32> for SelfInterrupt {
        fn hasNext(&mut self) -> ReaderResult<bool> {
            Ok(self.0 < 3)
        }
        fn next(&mut self) -> ReaderResult<Option<i32>> {
            self.0 += 1;
            if self.0 == 2 {
                WorkerThread::current().interrupt();
            }
            Ok(Some(self.0))
        }
        fn close(&mut self) -> ReaderResult<()> {
            Ok(())
        }
    }
    #[test]
    fn offer_interruption_drops_only_the_current_item() {
        let source = Arc::new(Mutex::new(SelfInterrupt(0)));
        let mut it = AsyncIterator::new(Some(source), 2, Some("test")).unwrap();
        wait_done(&it);
        assert_eq!(it.next().unwrap(), 1);
        assert_eq!(it.next().unwrap(), 3);
        assert!(!it.hasNext().unwrap());
        it.close().unwrap();
    }
}
