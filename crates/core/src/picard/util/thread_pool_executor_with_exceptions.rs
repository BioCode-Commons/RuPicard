//! Port of `picard/util/ThreadPoolExecutorWithExceptions.java` (owner: U-BASE).
//! What the converters need of Picard's pool: the check of its size and the failure of a job with
//! its messages. The jobs run on other threads and have ended when their failures come here. So
//! the pool has no threads, and the calls that only concern these do nothing.
#![allow(non_snake_case)]

use crate::helpers::{exceptions, lifecycle::log, uncaught::describe};
use rupicard_jdk::java::lang::throwable::{JResult, ThrowableRef};
use std::sync::{Mutex, MutexGuard, PoisonError};

pub struct ThreadPoolExecutorWithExceptions {
    exception: Mutex<Option<ThrowableRef>>,
}

impl ThreadPoolExecutorWithExceptions {
    pub fn new(threads: i32) -> JResult<Self> {
        if threads <= 0 {
            let class = "java.lang.IllegalArgumentException";
            return Err(exceptions::without_message(class));
        }
        let exception = Mutex::default();
        Ok(Self { exception })
    }

    // Equivalence: EQP-FAILED-CONVERSIONS
    /// Record the failure of a job the way Java's executor does. It calls `afterExecute` for the
    /// exception of the job, and then again for the one that this callback throws. Each call logs
    /// its exception, and the second one is in Picard's final message.
    pub fn failed(&self, e: &ThrowableRef) {
        self.beforeExecute();
        let thrown = self.afterExecute(e);
        self.afterExecute(&thrown);
    }

    /// For a job that has failed with `t`. Returns the exception that Java throws here.
    pub fn afterExecute(&self, t: &ThrowableRef) -> ThrowableRef {
        *self.lock() = Some(t.clone());
        log("ThreadPoolExecutorWithExceptions")
            .errorWithThrowable(&describe(t), ["A thread failed:"]);
        ThrowableRef::with_cause("picard.PicardException", t.getMessage(), Some(t.clone()))
    }

    /// Java sets a handler for the exceptions of the thread. The handler throws, and the virtual
    /// machine ignores that.
    pub fn beforeExecute(&self) {}

    pub fn hasError(&self) -> bool {
        self.lock().is_some()
    }

    /// Java ends the idle threads.
    pub fn cleanUp(&self) {}

    pub fn exception(&self) -> Option<ThrowableRef> {
        self.lock().clone()
    }

    fn lock(&self) -> MutexGuard<'_, Option<ThrowableRef>> {
        self.exception
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type Pool = ThreadPoolExecutorWithExceptions;

    #[test]
    fn a_pool_needs_a_thread() {
        for threads in [i32::MIN, -1, 0] {
            let e = Pool::new(threads).err().unwrap();
            assert_eq!(e.class, "java.lang.IllegalArgumentException");
            assert!(e.message.is_none());
        }
        assert!(!Pool::new(i32::MAX).unwrap().hasError());
    }

    #[test]
    fn a_failure_is_wrapped_and_the_last_one_stays() {
        let pool = Pool::new(1).unwrap();
        let io = exceptions::error("java.io.EOFException", "no more");
        let error = exceptions::caused(exceptions::picard_error("read"), io);
        pool.failed(&error);
        assert!(pool.hasError());
        assert_eq!(
            describe(&pool.exception().unwrap()),
            "picard.PicardException: read\nCaused by: picard.PicardException: read\n\
             Caused by: java.io.EOFException: no more"
        );
        pool.failed(&exceptions::without_message("java.lang.Error").into());
        assert_eq!(
            describe(&pool.exception().unwrap()),
            "picard.PicardException\nCaused by: java.lang.Error"
        );
    }
}
