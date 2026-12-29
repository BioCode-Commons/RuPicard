//! Port of `picard/util/ThreadPoolExecutorUtil.java` (owner: U-BASE).
#![allow(non_snake_case)]

use super::thread_pool_executor_with_exceptions::ThreadPoolExecutorWithExceptions;

pub struct ThreadPoolExecutorUtil;

impl ThreadPoolExecutorUtil {
    /// Picard waits for the jobs of the pool and prints every five minutes how many are left.
    /// Here the pool has none, see [`ThreadPoolExecutorWithExceptions`].
    pub fn awaitThreadPoolTermination(
        _executorName: &str,
        _executorService: &ThreadPoolExecutorWithExceptions,
    ) {
    }
}
