//! Port of `picard/util/ThreadPoolExecutorWithExceptions.java` (owner: U-BASE).
//! Fixed-size Picard executor with an unbounded FIFO work queue.
//!
//! A job may use WorkerThread::sleep or poll its interrupt flag when doing
//! interruptible work. Interrupts do not forcibly terminate Rust threads.
#![allow(non_snake_case)]

use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    cell::RefCell,
    collections::VecDeque,
    panic::{AssertUnwindSafe, catch_unwind},
    sync::{
        Arc, Condvar, Mutex, MutexGuard,
        atomic::{AtomicBool, AtomicI32, Ordering},
    },
    thread,
    time::{Duration, Instant},
};

const NULL: &str = "java.lang.NullPointerException";
const CANCEL: &str = "java.util.concurrent.CancellationException";
const EXECUTION: &str = "java.util.concurrent.ExecutionException";
pub(super) const INTERRUPTED: &str = "java.lang.InterruptedException";
const PICARD: &str = "picard.PicardException";
const INTERRUPT_CHECK: Duration = Duration::from_millis(16);
static NEXT_POOL: AtomicI32 = AtomicI32::new(1);

fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

fn error(class: &'static str) -> JavaException {
    JavaException {
        class,
        message: None,
    }
}

/// Worker failures have shared identity, a nullable UTF-16 message, and
/// an optional cause. A JavaException suffices for executor API errors.
pub type Throwable = Arc<Thrown>;
pub type TaskResult<T> = Result<T, Throwable>;
pub type Job = Box<dyn FnOnce() -> TaskResult<()> + Send + 'static>;

#[derive(Debug, PartialEq, Eq)]
pub struct Thrown {
    pub class: &'static str,
    pub message: Option<JStr>,
    pub cause: Option<Throwable>,
}

impl Thrown {
    #[allow(clippy::new_ret_no_self)]
    pub fn new(class: &'static str, message: Option<&str>) -> Throwable {
        Self::with_cause(class, message, None)
    }
    pub fn with_cause(
        class: &'static str,
        message: Option<&str>,
        cause: Option<Throwable>,
    ) -> Throwable {
        Arc::new(Self {
            class,
            message: message.map(JStr::from),
            cause,
        })
    }
    pub fn from_java(e: JavaException) -> Throwable {
        Arc::new(Self {
            class: e.class,
            message: e.message,
            cause: None,
        })
    }
    fn execution(cause: Throwable) -> Throwable {
        let mut text = JStr::from(cause.class);
        if let Some(msg) = &cause.message {
            text.push_str(": ");
            text.push_jstr(msg);
        }
        Arc::new(Self {
            class: EXECUTION,
            message: Some(text),
            cause: Some(cause),
        })
    }
}

fn invoke<T>(f: impl FnOnce() -> TaskResult<T>) -> TaskResult<T> {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(value) => value,
        Err(payload) => {
            if let Some(t) = payload.downcast_ref::<Throwable>() {
                return Err(t.clone());
            }
            let msg = payload
                .downcast_ref::<&str>()
                .copied()
                .or_else(|| payload.downcast_ref::<String>().map(String::as_str));
            Err(Thrown::new("java.lang.RuntimeException", msg))
        }
    }
}

struct ThreadState {
    name: String,
    handler: AtomicBool,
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
            handler: AtomicBool::new(false),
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
    pub fn getUncaughtExceptionHandler(&self) -> Option<Handler> {
        self.0.handler.load(Ordering::Acquire).then_some(Handler)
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
            Err(JavaException {
                class: INTERRUPTED,
                message: Some(JStr::from("sleep interrupted")),
            })
        } else {
            Ok(())
        }
    }
}

#[derive(Clone, Copy)]
pub struct Handler;

impl Handler {
    pub fn uncaughtException(
        &self,
        t1: Option<&WorkerThread>,
        e: Option<Throwable>,
    ) -> TaskResult<()> {
        let t1 = t1.ok_or_else(|| {
            Thrown::new(
                NULL,
                Some("Cannot invoke \"java.lang.Thread.getName()\" because \"t1\" is null"),
            )
        })?;
        let e = e.ok_or_else(|| {
            Thrown::new(
                NULL,
                Some("Cannot invoke \"java.lang.Throwable.getMessage()\" because \"e\" is null"),
            )
        })?;
        let mut msg = JStr::from("Uncaught exception in thread: ");
        msg.push_str(t1.getName());
        msg.push_str(" : ");
        if let Some(text) = &e.message {
            msg.push_jstr(text)
        } else {
            msg.push_str("null")
        };
        Err(Arc::new(Thrown {
            class: PICARD,
            message: Some(msg),
            cause: Some(e),
        }))
    }
}

/// The Future methods called by Picard's afterExecute hook.
pub trait FutureProbe {
    fn isDone(&self) -> TaskResult<bool>;
    fn get(&self) -> TaskResult<()>;
}

enum Outcome<T> {
    Pending,
    Running(WorkerThread),
    Finished(TaskResult<Arc<T>>),
    Cancelled,
}

struct Completion<T> {
    state: Mutex<Outcome<T>>,
    changed: Condvar,
}

pub struct TaskFuture<T>(Arc<Completion<T>>);
impl<T> Clone for TaskFuture<T> {
    fn clone(&self) -> Self {
        Self(self.0.clone())
    }
}
impl<T> TaskFuture<T> {
    fn pending() -> Self {
        Self(Arc::new(Completion {
            state: Mutex::new(Outcome::Pending),
            changed: Condvar::new(),
        }))
    }
    fn run(&self, job: impl FnOnce() -> TaskResult<T>) {
        {
            let mut state = lock(&self.0.state);
            if !matches!(*state, Outcome::Pending) {
                return;
            }
            *state = Outcome::Running(WorkerThread::current());
        }
        let result = invoke(job).map(Arc::new);
        let mut state = lock(&self.0.state);
        if matches!(*state, Outcome::Running(_)) {
            *state = Outcome::Finished(result);
            self.0.changed.notify_all();
        }
    }
    pub fn isDone(&self) -> bool {
        matches!(
            *lock(&self.0.state),
            Outcome::Cancelled | Outcome::Finished(_)
        )
    }
    pub fn isCancelled(&self) -> bool {
        matches!(*lock(&self.0.state), Outcome::Cancelled)
    }
    pub fn cancel(&self, mayInterruptIfRunning: bool) -> bool {
        let mut state = lock(&self.0.state);
        match &*state {
            Outcome::Pending => {}
            Outcome::Running(t) => {
                if mayInterruptIfRunning {
                    t.interrupt();
                }
            }
            _ => return false,
        }
        *state = Outcome::Cancelled;
        self.0.changed.notify_all();
        true
    }
    pub fn get(&self) -> TaskResult<Arc<T>> {
        let mut state = lock(&self.0.state);
        loop {
            match &*state {
                Outcome::Cancelled => return Err(Thrown::new(CANCEL, None)),
                Outcome::Finished(res) => return res.clone().map_err(Thrown::execution),
                _ => {}
            }
            if WorkerThread::interrupted() {
                return Err(Thrown::new(INTERRUPTED, None));
            }
            state = self
                .0
                .changed
                .wait_timeout(state, INTERRUPT_CHECK)
                .unwrap_or_else(|e| e.into_inner())
                .0;
        }
    }
}

impl<T> FutureProbe for TaskFuture<T> {
    fn isDone(&self) -> TaskResult<bool> {
        Ok(self.isDone())
    }
    fn get(&self) -> TaskResult<()> {
        self.get().map(drop)
    }
}

/// Jobs returned by shutdownNow are neither run nor cancelled automatically.
pub struct PendingTask {
    job: Job,
    future: Option<Box<dyn FutureProbe + Send>>,
}
impl PendingTask {
    pub fn is_future(&self) -> bool {
        self.future.is_some()
    }
    pub fn run(self) -> TaskResult<()> {
        invoke(self.job)
    }
}

#[derive(PartialEq, Eq)]
enum Phase {
    Running,
    Shutdown,
    Stop,
}

struct State {
    phase: Phase,
    core: i32,
    keep_alive: i64,
    queue: VecDeque<PendingTask>,
    workers: Vec<WorkerThread>,
    largest: i32,
    active: i32,
    completed: i64,
    next_worker: i32,
}
impl State {
    fn terminated(&self) -> bool {
        self.phase != Phase::Running && self.workers.is_empty() && self.queue.is_empty()
    }
    fn reject(&self, task: &PendingTask) -> JavaException {
        let state = if self.terminated() {
            "Terminated"
        } else {
            "Shutting down"
        };
        let kind = if task.is_future() {
            "java.util.concurrent.FutureTask"
        } else {
            "java.lang.Runnable"
        };
        // JVM identity hashes and generated lambda names have no Rust counterpart.
        let msg = format!(
            "Task {kind} rejected from picard.util.ThreadPoolExecutorWithExceptions[{state}, pool size = {}, active threads = {}, queued tasks = {}, completed tasks = {}]",
            self.workers.len(),
            self.active,
            self.queue.len(),
            self.completed
        );
        JavaException {
            class: "java.util.concurrent.RejectedExecutionException",
            message: Some(JStr::from(msg.as_str())),
        }
    }
}
struct Shared {
    pool_number: i32,
    max: i32,
    state: Mutex<State>,
    // An awaitTermination observer must never consume a queued task signal.
    work_ready: Condvar,
    termination: Condvar,
}
pub struct ThreadPoolExecutorWithExceptions {
    shared: Arc<Shared>,
    pub exception: Arc<Mutex<Option<Throwable>>>,
    owner: bool,
}
impl ThreadPoolExecutorWithExceptions {
    pub fn new(threads: i32) -> JResult<Self> {
        let pool_number = NEXT_POOL.fetch_add(1, Ordering::Relaxed);
        if threads <= 0 {
            return Err(error("java.lang.IllegalArgumentException"));
        }
        let state = State {
            phase: Phase::Running,
            core: threads,
            keep_alive: 0,
            queue: VecDeque::new(),
            workers: Vec::new(),
            largest: 0,
            active: 0,
            completed: 0,
            next_worker: 1,
        };
        Ok(Self {
            shared: Arc::new(Shared {
                pool_number,
                max: threads,
                state: Mutex::new(state),
                work_ready: Condvar::new(),
                termination: Condvar::new(),
            }),
            exception: Arc::new(Mutex::new(None)),
            owner: true,
        })
    }
    pub fn afterExecute(
        &self,
        r: Option<&dyn FutureProbe>,
        mut t: Option<Throwable>,
    ) -> TaskResult<()> {
        if t.is_none()
            && let Some(future) = r
        {
            let result = future
                .isDone()
                .and_then(|done| if done { future.get() } else { Ok(()) });
            if let Err(e) = result {
                match e.class {
                    CANCEL => t = Some(e),
                    EXECUTION => t = e.cause.clone(),
                    INTERRUPTED => WorkerThread::current().interrupt(),
                    _ => return Err(e),
                }
            }
        }
        if let Some(t) = t {
            *lock(&self.exception) = Some(t.clone());
            return Err(Arc::new(Thrown {
                class: PICARD,
                message: t.message.clone(),
                cause: Some(t),
            }));
        }
        Ok(())
    }
    pub fn beforeExecute(
        &self,
        t: Option<&WorkerThread>,
        _r: Option<&dyn FutureProbe>,
    ) -> TaskResult<()> {
        let thread=t.ok_or_else(||Thrown::new(NULL,Some("Cannot invoke \"java.lang.Thread.setUncaughtExceptionHandler(java.lang.Thread$UncaughtExceptionHandler)\" because \"t\" is null")))?;
        thread.0.handler.store(true, Ordering::Release);
        Ok(())
    }
    pub fn hasError(&self) -> bool {
        lock(&self.exception).is_some()
    }
    pub fn cleanUp(&self) {
        self.shutdownNow();
        let mut state = self.state();
        state.core = 0;
        state.keep_alive = 60;
    }
    pub fn exception(&self) -> Option<Throwable> {
        lock(&self.exception).clone()
    }
    fn state(&self) -> MutexGuard<'_, State> {
        lock(&self.shared.state)
    }
    pub fn getCorePoolSize(&self) -> i32 {
        self.state().core
    }
    pub fn getMaximumPoolSize(&self) -> i32 {
        self.shared.max
    }
    pub fn getKeepAliveSeconds(&self) -> i64 {
        self.state().keep_alive
    }
    pub fn getPoolSize(&self) -> i32 {
        self.state().workers.len() as i32
    }
    pub fn getLargestPoolSize(&self) -> i32 {
        self.state().largest
    }
    pub fn getActiveCount(&self) -> i32 {
        self.state().active
    }
    pub fn queueSize(&self) -> i32 {
        self.state().queue.len() as i32
    }
    pub fn getCompletedTaskCount(&self) -> i64 {
        self.state().completed
    }
    pub fn getTaskCount(&self) -> i64 {
        let state = self.state();
        state
            .completed
            .wrapping_add(i64::from(state.active))
            .wrapping_add(state.queue.len() as i64)
    }
    pub fn isShutdown(&self) -> bool {
        self.state().phase != Phase::Running
    }
    pub fn isTerminating(&self) -> bool {
        let state = self.state();
        state.phase != Phase::Running && !state.terminated()
    }
    pub fn isTerminated(&self) -> bool {
        self.state().terminated()
    }
    pub fn execute(&self, job: Option<Job>) -> JResult<()> {
        self.schedule(PendingTask {
            job: job.ok_or_else(|| error(NULL))?,
            future: None,
        })
    }
    pub fn submit(&self, job: Option<Job>) -> JResult<TaskFuture<()>> {
        self.submitValue(job.ok_or_else(|| error(NULL))?)
    }
    pub fn submitValue<T, F>(&self, job: F) -> JResult<TaskFuture<T>>
    where
        F: FnOnce() -> TaskResult<T> + Send + 'static,
        T: Send + Sync + 'static,
    {
        let future = TaskFuture::pending();
        let runner = future.clone();
        self.schedule(PendingTask {
            job: Box::new(move || {
                runner.run(job);
                Ok(())
            }),
            future: Some(Box::new(future.clone())),
        })?;
        Ok(future)
    }
    fn schedule(&self, task: PendingTask) -> JResult<()> {
        let mut state = self.state();
        if state.phase != Phase::Running {
            return Err(state.reject(&task));
        }
        if state.workers.len() < state.core as usize {
            return self.spawn(&mut state, Some(task));
        }
        state.queue.push_back(task);
        self.shared.work_ready.notify_one();
        Ok(())
    }
    pub fn prestartAllCoreThreads(&self) -> i32 {
        let mut state = self.state();
        let mut count = 0;
        while state.phase == Phase::Running && state.workers.len() < state.core as usize {
            if self.spawn(&mut state, None).is_err() {
                break;
            }
            count += 1;
        }
        count
    }
    fn spawn(&self, state: &mut State, first: Option<PendingTask>) -> JResult<()> {
        let name = format!(
            "pool-{}-thread-{}",
            self.shared.pool_number, state.next_worker
        );
        state.next_worker = state.next_worker.wrapping_add(1);
        let worker = WorkerThread::named(name.clone());
        let current = worker.clone();
        let handle = Self {
            shared: self.shared.clone(),
            exception: self.exception.clone(),
            owner: false,
        };
        thread::Builder::new()
            .name(name)
            .spawn(move || handle.run_worker(current, first))
            .map_err(|e| JavaException {
                class: "java.lang.OutOfMemoryError",
                message: Some(JStr::from(e.to_string().as_str())),
            })?;
        state.workers.push(worker);
        state.largest = state.largest.max(state.workers.len() as i32);
        Ok(())
    }
    fn run_task(&self, worker: &WorkerThread, task: PendingTask) -> TaskResult<()> {
        let future = task.future.as_deref().map(|r| r as &dyn FutureProbe);
        self.beforeExecute(Some(worker), future)?;
        // Java 17 runWorker catches failures from the first afterExecute too.
        // A failed Future thus triggers the hook twice, a throwing job once.
        let result = invoke(task.job).and_then(|()| self.afterExecute(future, None));
        if let Err(e) = result {
            self.afterExecute(future, Some(e.clone()))?;
            return Err(e);
        }
        Ok(())
    }
    fn run_worker(&self, worker: WorkerThread, mut first: Option<PendingTask>) {
        CURRENT.with_borrow_mut(|current| *current = worker.clone());
        let mut state = self.state();
        let failure = loop {
            if let Some(task) = first.take().or_else(|| state.queue.pop_front()) {
                state.active += 1;
                if state.phase != Phase::Stop {
                    WorkerThread::interrupted();
                }
                drop(state);
                let result = self.run_task(&worker, task);
                state = self.state();
                state.active -= 1;
                state.completed = state.completed.wrapping_add(1);
                if let Err(e) = result {
                    break Some(e);
                }
            } else if state.phase == Phase::Running {
                state = self
                    .shared
                    .work_ready
                    .wait(state)
                    .unwrap_or_else(|e| e.into_inner());
            } else {
                break None;
            }
        };
        state.workers.retain(|v| !Arc::ptr_eq(&v.0, &worker.0));
        if failure.is_some() && (state.phase == Phase::Running || !state.queue.is_empty()) {
            let _ = self.spawn(&mut state, None);
        }
        if state.terminated() {
            self.shared.termination.notify_all();
        }
        drop(state);
        if let Some(e) = failure
            && let Some(handler) = worker.getUncaughtExceptionHandler()
        {
            // A throw from an uncaught exception handler is ignored by the VM.
            let _ = handler.uncaughtException(Some(&worker), Some(e));
        }
    }
    pub fn shutdown(&self) {
        let mut state = self.state();
        if state.phase == Phase::Running {
            state.phase = Phase::Shutdown;
        }
        self.shared.work_ready.notify_all();
        if state.terminated() {
            self.shared.termination.notify_all();
        }
    }
    pub fn shutdownNow(&self) -> Vec<PendingTask> {
        let mut state = self.state();
        state.phase = Phase::Stop;
        for worker in &state.workers {
            worker.interrupt();
        }
        let pending = state.queue.drain(..).collect();
        self.shared.work_ready.notify_all();
        if state.terminated() {
            self.shared.termination.notify_all();
        }
        pending
    }
    pub fn awaitTermination(&self, timeout: Duration) -> JResult<bool> {
        let start = Instant::now();
        let mut state = self.state();
        while !state.terminated() {
            let remaining = timeout.saturating_sub(start.elapsed());
            if remaining.is_zero() {
                return Ok(false);
            }
            if WorkerThread::interrupted() {
                return Err(error(INTERRUPTED));
            }
            state = self
                .shared
                .termination
                .wait_timeout(state, remaining.min(INTERRUPT_CHECK))
                .unwrap_or_else(|e| e.into_inner())
                .0;
        }
        Ok(true)
    }
}
impl Drop for ThreadPoolExecutorWithExceptions {
    fn drop(&mut self) {
        if self.owner {
            self.shutdown();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::mpsc;

    type Pool = ThreadPoolExecutorWithExceptions;
    const LIMIT: Duration = Duration::from_secs(5);

    #[test]
    fn lazy_size_and_cleanup() {
        for invalid in [i32::MIN, -1, 0] {
            let e = Pool::new(invalid).err().unwrap();
            assert_eq!(e.class, "java.lang.IllegalArgumentException");
            assert!(e.message.is_none());
        }
        let pool = Pool::new(i32::MAX).unwrap();
        assert_eq!(pool.getPoolSize(), 0);
        assert_eq!(pool.getCorePoolSize(), i32::MAX);
        assert_eq!(pool.getKeepAliveSeconds(), 0);
        pool.cleanUp();
        pool.cleanUp();
        assert_eq!(pool.getMaximumPoolSize(), i32::MAX);
        assert_eq!(pool.getCorePoolSize(), 0);
        assert_eq!(pool.getKeepAliveSeconds(), 60);
        assert!(pool.isTerminated());
        assert_eq!(pool.execute(None).unwrap_err().class, NULL);
        assert_eq!(pool.submit(None).err().unwrap().class, NULL);
        assert_eq!(
            pool.execute(Some(Box::new(|| Ok(())))).unwrap_err().class,
            "java.util.concurrent.RejectedExecutionException"
        );
    }

    struct Fault(Throwable);
    impl FutureProbe for Fault {
        fn isDone(&self) -> TaskResult<bool> {
            Ok(true)
        }
        fn get(&self) -> TaskResult<()> {
            Err(self.0.clone())
        }
    }

    #[test]
    fn hooks_preserve_causes_and_interrupts() {
        let pool = Pool::new(1).unwrap();
        let t = WorkerThread::current();
        pool.beforeExecute(Some(&t), None).unwrap();
        let handler = t.getUncaughtExceptionHandler().unwrap();
        let original = Thrown::new("java.lang.Error", None);
        let thrown = handler
            .uncaughtException(Some(&t), Some(original.clone()))
            .unwrap_err();
        assert_eq!(thrown.class, PICARD);
        assert!(Arc::ptr_eq(thrown.cause.as_ref().unwrap(), &original));
        assert!(
            thrown
                .message
                .as_ref()
                .unwrap()
                .to_rust_string()
                .unwrap()
                .ends_with(" : null")
        );
        assert_eq!(
            handler.uncaughtException(None, None).unwrap_err().class,
            NULL
        );
        assert_eq!(pool.beforeExecute(None, None).unwrap_err().class, NULL);
        pool.afterExecute(Some(&Fault(Thrown::new(INTERRUPTED, None))), None)
            .unwrap();
        assert!(WorkerThread::interrupted());
        assert!(!pool.hasError());
        let failed = Fault(Thrown::execution(original.clone()));
        let outer = pool.afterExecute(Some(&failed), None).unwrap_err();
        assert_eq!(outer.class, PICARD);
        assert!(outer.message.is_none());
        assert!(Arc::ptr_eq(outer.cause.as_ref().unwrap(), &original));
        pool.afterExecute(Some(&Fault(Thrown::new(EXECUTION, None))), None)
            .unwrap();
        assert!(Arc::ptr_eq(&pool.exception().unwrap(), &original));
    }

    #[test]
    fn raw_failure_replaces_worker_and_keeps_queue() {
        let pool = Pool::new(1).unwrap();
        let original = Thrown::new("java.lang.IllegalStateException", Some("failed"));
        let failure = original.clone();
        let (send, recv) = mpsc::channel();
        pool.execute(Some(Box::new(move || {
            send.send(WorkerThread::current().getName().to_owned())
                .unwrap();
            Err(failure)
        })))
        .unwrap();
        let result = pool
            .submitValue(|| Ok(WorkerThread::current().getName().to_owned()))
            .unwrap();
        pool.shutdown();
        assert!(pool.awaitTermination(LIMIT).unwrap());
        assert_ne!(recv.recv_timeout(LIMIT).unwrap(), *result.get().unwrap());
        assert!(Arc::ptr_eq(&pool.exception().unwrap(), &original));
        assert_eq!(pool.getCompletedTaskCount(), 2);
        assert_eq!(pool.getLargestPoolSize(), 1);
    }

    #[test]
    fn submitted_failure_reenters_after_execute() {
        let pool = Pool::new(1).unwrap();
        let original = Thrown::new("java.lang.IllegalStateException", Some("bad"));
        let failure = original.clone();
        let future = pool.submit(Some(Box::new(move || Err(failure)))).unwrap();
        pool.shutdown();
        assert!(pool.awaitTermination(LIMIT).unwrap());
        let observed = future.get().unwrap_err();
        assert_eq!(observed.class, EXECUTION);
        assert!(Arc::ptr_eq(observed.cause.as_ref().unwrap(), &original));
        let saved = pool.exception().unwrap();
        assert_eq!(saved.class, PICARD);
        assert!(Arc::ptr_eq(saved.cause.as_ref().unwrap(), &original));
    }

    #[test]
    fn abrupt_stop_interrupts_and_returns_pending_tasks_in_order() {
        let pool = Pool::new(1).unwrap();
        let (send, recv) = mpsc::channel();
        let running = pool
            .submitValue(move || {
                send.send(()).unwrap();
                Ok(WorkerThread::sleep(LIMIT).unwrap_err())
            })
            .unwrap();
        recv.recv_timeout(LIMIT).unwrap();
        let pending = pool.submitValue(|| Ok(23)).unwrap();
        pool.execute(Some(Box::new(|| Ok(())))).unwrap();
        assert_eq!(pool.getTaskCount(), 3);
        let jobs = pool.shutdownNow();
        assert_eq!(jobs.len(), 2);
        assert!(jobs[0].is_future() && !jobs[1].is_future());
        assert!(pool.awaitTermination(LIMIT).unwrap());
        assert_eq!(running.get().unwrap().class, INTERRUPTED);
        assert_eq!(pool.getTaskCount(), 1);
        assert!(!pending.isDone());
        for task in jobs {
            task.run().unwrap();
        }
        assert_eq!(*pending.get().unwrap(), 23);
        assert_eq!(pool.getCompletedTaskCount(), 1);
    }

    #[test]
    fn cancelled_queued_future_still_passes_through_hooks() {
        let pool = Pool::new(1).unwrap();
        let (send, recv) = mpsc::channel();
        pool.execute(Some(Box::new(move || {
            recv.recv_timeout(LIMIT).unwrap();
            Ok(())
        })))
        .unwrap();
        let cancelled = pool.submitValue(|| Ok(1)).unwrap();
        assert!(cancelled.cancel(false));
        assert!(!cancelled.cancel(true));
        let last = pool.submitValue(|| Ok(42)).unwrap();
        pool.shutdown();
        send.send(()).unwrap();
        assert!(pool.awaitTermination(LIMIT).unwrap());
        assert_eq!(cancelled.get().unwrap_err().class, CANCEL);
        assert_eq!(pool.getCompletedTaskCount(), 3);
        assert_eq!(*last.get().unwrap(), 42);
        let saved = pool.exception().unwrap();
        assert_eq!(saved.class, PICARD);
        assert_eq!(saved.cause.as_ref().unwrap().class, CANCEL);
    }

    #[test]
    fn termination_observer_does_not_consume_work_notifications() {
        let pool = Arc::new(Pool::new(1).unwrap());
        let other = pool.clone();
        let observer = thread::spawn(move || other.awaitTermination(LIMIT).unwrap());
        assert_eq!(pool.prestartAllCoreThreads(), 1);
        assert_eq!(pool.prestartAllCoreThreads(), 0);
        for i in 0..64 {
            let (send, recv) = mpsc::channel();
            pool.execute(Some(Box::new(move || {
                send.send(i).unwrap();
                Ok(())
            })))
            .unwrap();
            assert_eq!(recv.recv_timeout(LIMIT).unwrap(), i);
        }
        pool.shutdown();
        assert!(observer.join().unwrap());
        assert_eq!(pool.getCompletedTaskCount(), 64);
    }
}
