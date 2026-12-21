//! Port of `picard/vcf/processor/VariantAccumulatorExecutor.java` (owner: T27).
// Copyright (c) 2015 The Broad Institute. See licenses/picard-LICENSE.txt.

#![allow(non_snake_case)]

use super::variant_iterator_producer::{Readers, Threadsafe, VariantIteratorProducer};
use super::variant_processor::{Accumulator, AccumulatorGenerator};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    util::{atomic_iterator::AtomicIterator, iterators::atomic_iterator_of},
};
use std::{
    any::Any,
    convert::Infallible,
    fmt,
    panic::{AssertUnwindSafe, catch_unwind},
    rc::Rc,
    sync::{Arc, Mutex, MutexGuard, PoisonError},
    thread::{self, JoinHandle},
};

pub trait VariantAccumulatorExecutor<A: Accumulator<R>, R> {
    fn start(&mut self) -> NativeResult<()>;
    fn awaitCompletion(&mut self) -> NativeResult<()>;
    fn accumulators(&self) -> &[Arc<Mutex<A>>];
}

fn lock<T>(value: &Mutex<T>) -> MutexGuard<'_, T> {
    value.lock().unwrap_or_else(PoisonError::into_inner)
}

struct Dispatch {
    producer: Arc<Threadsafe>,
    segments: Box<dyn AtomicIterator<usize, Infallible> + Sync + Send>,
    open_query: Mutex<()>,
    children_errors: Mutex<Vec<String>>,
}

pub struct MultiThreadedChunkBased<A: Accumulator<R>, R> {
    dispatch: Arc<Dispatch>,
    accumulators: Vec<Arc<Mutex<A>>>,
    handles: Vec<JoinHandle<()>>,
    started: bool,
    shutdown: bool,
    num_threads: i32,
    accumulator_generator: Rc<dyn AccumulatorGenerator<A, R>>,
}

impl<A: Accumulator<R>, R> MultiThreadedChunkBased<A, R> {
    pub fn new(
        num_threads: i32,
        producer: Arc<Threadsafe>,
        accumulator_generator: impl AccumulatorGenerator<A, R> + 'static,
    ) -> NativeResult<Self> {
        Self::with_generator(num_threads, producer, Rc::new(accumulator_generator))
    }

    pub(super) fn with_generator(
        num_threads: i32,
        producer: Arc<Threadsafe>,
        accumulator_generator: Rc<dyn AccumulatorGenerator<A, R>>,
    ) -> NativeResult<Self> {
        if num_threads < 1 {
            return Err("java.lang.IllegalArgumentException".into());
        }
        let segments = atomic_iterator_of(producer.iterators().map(|index| Ok(Some(index))));
        Ok(Self {
            dispatch: Arc::new(Dispatch {
                producer,
                segments: Box::new(segments),
                open_query: Mutex::new(()),
                children_errors: Mutex::new(Vec::new()),
            }),
            accumulators: Vec::new(),
            handles: Vec::new(),
            started: false,
            shutdown: false,
            num_threads,
            accumulator_generator,
        })
    }
}

impl<A: Accumulator<R>, R> VariantAccumulatorExecutor<A, R> for MultiThreadedChunkBased<A, R> {
    fn start(&mut self) -> NativeResult<()> {
        self.started = true;
        for _ in 0..self.num_threads {
            let accumulator = Arc::new(Mutex::new(self.accumulator_generator.build()?));
            self.accumulators.push(Arc::clone(&accumulator));
            // On a second start(), Java builds and records one more accumulator
            // before submitting to the executor that has already shut down.
            if self.shutdown {
                return Err("java.util.concurrent.RejectedExecutionException".into());
            }
            let worker = Worker::new(accumulator);
            let dispatch = Arc::clone(&self.dispatch);
            let job = thread::Builder::new().spawn(move || worker.run::<R>(&dispatch))?;
            self.handles.push(job);
        }
        self.shutdown = true;
        Ok(())
    }

    fn accumulators(&self) -> &[Arc<Mutex<A>>] {
        &self.accumulators
    }

    fn awaitCompletion(&mut self) -> NativeResult<()> {
        if !self.started {
            return Err("java.lang.IllegalStateException: This method can be called only after the executor has been started.".into());
        }
        // Join every job, even when the first one failed. Repeated waits
        // observe the same list of errors in the order the workers reported.
        for job in self.handles.drain(..) {
            if let Err(error) = job.join() {
                lock(&self.dispatch.children_errors).push(panic_message(error.as_ref()));
            }
        }
        let errors = lock(&self.dispatch.children_errors);
        if !errors.is_empty() {
            return Err(MultiException::new(errors.clone()).into());
        }
        Ok(())
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MultiException {
    pub children_exceptions: Vec<String>,
}

impl MultiException {
    pub fn new(children_exceptions: Vec<String>) -> Self {
        Self {
            children_exceptions,
        }
    }

    pub fn getMessage(&self) -> String {
        format!(
            "Children threads encountered exceptions:\n{}",
            self.children_exceptions.join("\n\t")
        )
    }
}

impl fmt::Display for MultiException {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.getMessage())
    }
}

impl std::error::Error for MultiException {}

fn panic_message(error: &(dyn Any + Send)) -> String {
    if let Some(s) = error.downcast_ref::<String>() {
        s.clone()
    } else if let Some(s) = error.downcast_ref::<&str>() {
        s.to_string()
    } else {
        "worker panicked".to_owned()
    }
}

fn child_message(error: &dyn std::error::Error) -> String {
    // Source adapters can include the Java exception class for CLI display.
    // MultiException joins Throwable.getMessage(), excluding that class.
    let rendered = error.to_string();
    if let Some((class, message)) = rendered.split_once(": ")
        && (class.starts_with("java.")
            || class.starts_with("htsjdk.")
            || class.starts_with("picard."))
        && (class.ends_with("Exception") || class.ends_with("Error"))
    {
        return message.to_owned();
    }
    rendered
}

struct Worker<A> {
    processor: Arc<Mutex<A>>,
}

impl<A> Worker<A> {
    fn new(processor: Arc<Mutex<A>>) -> Self {
        Self { processor }
    }

    fn run<R>(self, dispatch: &Dispatch)
    where
        A: Accumulator<R>,
    {
        // Readers and all borrowed iterators stay on the thread that opened
        // them. Render failures here while their non-Send causes are available.
        let mut readers = Readers::default();
        let processing = catch_unwind(AssertUnwindSafe(|| -> NativeResult<()> {
            loop {
                let mut reader = {
                    // Java obtains the next lazy query under the atomic
                    // iterator's monitor. Record decoding can run in parallel.
                    let _guard = lock(&dispatch.open_query);
                    let Some(index) = dispatch.segments.next()? else {
                        break;
                    };
                    dispatch.producer.iteratorForSegment(&mut readers, index)?
                };
                while reader.hasNext()? {
                    let vc = reader.next()?;
                    lock(&self.processor).accumulate(vc)?;
                }
                reader.close()?;
                // Picard checks peer errors only after finishing this segment.
                if !lock(&dispatch.children_errors).is_empty() {
                    break;
                }
            }
            Ok(())
        }));
        let failure = match processing {
            Ok(Ok(())) => None,
            Ok(Err(error)) => Some(child_message(error.as_ref())),
            Err(error) => Some(panic_message(error.as_ref())),
        };
        if let Some(message) = failure {
            lock(&dispatch.children_errors).push(message);
            let _ = readers.close();
        } else if let Err(error) = readers.close() {
            lock(&dispatch.children_errors).push(child_message(error.as_ref()));
        }
    }
}
