//! Port of `picard/util/ThreadPoolExecutorUtil.java` (owner: U-BASE).
//! Picard's polling and error shutdown policy for fixed worker pools.
#![allow(non_snake_case)]

use super::thread_pool_executor_with_exceptions::{INTERRUPTED, ThreadPoolExecutorWithExceptions};
use rupicard_jdk::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::time::Duration;

pub struct ThreadPoolExecutorUtil;

impl ThreadPoolExecutorUtil {
    /// Signed seconds also cover negative java.time.Duration values.
    pub fn await_seconds(
        executorName: Option<&str>,
        executorService: Option<&ThreadPoolExecutorWithExceptions>,
        seconds: Option<i64>,
    ) -> JResult<()> {
        Self::awaitThreadPoolTermination(
            executorName,
            executorService,
            seconds.map(|s| Duration::from_secs(s.max(0) as u64)),
        )
    }

    /// Duration.getSeconds discards fractional seconds. A nonpositive
    /// interval still tests for termination before examining the error.
    pub fn awaitThreadPoolTermination(
        _executorName: Option<&str>,
        executorService: Option<&ThreadPoolExecutorWithExceptions>,
        timeBetweenChecks: Option<Duration>,
    ) -> JResult<()> {
        let null = |msg: &str| JavaException {
            class: "java.lang.NullPointerException",
            message: Some(JStr::from(msg)),
        };
        let duration = timeBetweenChecks.ok_or_else(|| {
            null("Cannot invoke \"java.time.Duration.getSeconds()\" because \"timeBetweenChecks\" is null")
        })?;
        let timeout = Duration::from_secs(duration.as_secs());
        let service = executorService.ok_or_else(|| {
            null(concat!(
                "Cannot invoke \"picard.util.ThreadPoolExecutorWithExceptions.",
                "awaitTermination(long, java.util.concurrent.TimeUnit)\" ",
                "because \"executorService\" is null"
            ))
        })?;
        loop {
            match service.awaitTermination(timeout) {
                Ok(true) => return Ok(()),
                Ok(false) if service.hasError() => {
                    service.shutdownNow();
                    return Ok(());
                }
                Ok(false) => {
                    if timeout.is_zero() {
                        std::thread::yield_now();
                    }
                }
                Err(e) if e.class == INTERRUPTED => return Ok(()),
                Err(e) => return Err(e),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::thread_pool_executor_with_exceptions::{Thrown, WorkerThread};
    use super::*;
    type Util = ThreadPoolExecutorUtil;

    #[test]
    fn null_interval_is_evaluated_before_the_executor() {
        let err = Util::awaitThreadPoolTermination(None, None, None).unwrap_err();
        assert_eq!(err.class, "java.lang.NullPointerException");
        assert!(
            err.message
                .unwrap()
                .to_rust_string()
                .unwrap()
                .contains("getSeconds")
        );
    }

    #[test]
    fn interrupted_wait_returns_without_shutdown() {
        let executor = ThreadPoolExecutorWithExceptions::new(1).unwrap();
        WorkerThread::current().interrupt();
        Util::await_seconds(None, Some(&executor), Some(1)).unwrap();
        assert!(!WorkerThread::interrupted());
        assert!(!executor.isShutdown());
        executor.shutdown();
        WorkerThread::current().interrupt();
        Util::await_seconds(None, Some(&executor), Some(1)).unwrap();
        assert!(WorkerThread::interrupted());
    }

    #[test]
    fn fractional_and_negative_intervals_still_test_for_failure() {
        for fraction in [true, false] {
            let executor = ThreadPoolExecutorWithExceptions::new(1).unwrap();
            *executor.exception.lock().unwrap() = Some(Thrown::new("java.lang.Error", None));
            if fraction {
                Util::awaitThreadPoolTermination(
                    None,
                    Some(&executor),
                    Some(Duration::from_millis(1)),
                )
                .unwrap();
            } else {
                Util::await_seconds(None, Some(&executor), Some(i64::MIN)).unwrap();
            }
            assert!(executor.isTerminated());
            assert_eq!(executor.getCorePoolSize(), 1);
        }
    }
}
