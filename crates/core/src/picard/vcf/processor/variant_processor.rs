//! Port of `picard/vcf/processor/VariantProcessor.java` (owner: T27).
// Copyright (c) 2015 The Broad Institute. See licenses/picard-LICENSE.txt.

#![allow(non_snake_case)]

use super::variant_accumulator_executor::{MultiThreadedChunkBased, VariantAccumulatorExecutor};
use super::variant_iterator_producer::{Threadsafe, VariantIteratorProducer};
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{samtools::util::IntervalList, variant::variantcontext::VariantContext};
use rupicard_jdk::java::io::file::file_uri;
use std::{
    path::Path,
    rc::Rc,
    sync::{Arc, PoisonError},
};

/// The context belongs to the reader's worker. Only the accumulator itself
/// moves between threads. Its result is obtained after awaitCompletion.
pub trait Accumulator<R>: Send + 'static {
    fn accumulate(&mut self, vc: VariantContext) -> NativeResult<()>;
    fn result(&mut self) -> NativeResult<R>;
}

pub trait AccumulatorGenerator<A: Accumulator<R>, R> {
    fn build(&self) -> NativeResult<A>;
}

impl<A: Accumulator<R>, R, F: Fn() -> NativeResult<A>> AccumulatorGenerator<A, R> for F {
    fn build(&self) -> NativeResult<A> {
        self()
    }
}

pub trait ResultMerger<R> {
    fn merge(&self, results_to_reduce: Vec<R>) -> NativeResult<R>;
}

impl<R, F: Fn(Vec<R>) -> NativeResult<R>> ResultMerger<R> for F {
    fn merge(&self, results_to_reduce: Vec<R>) -> NativeResult<R> {
        self(results_to_reduce)
    }
}

pub struct VariantProcessor<R, A: Accumulator<R>> {
    merger: Rc<dyn ResultMerger<R>>,
    executor: Box<dyn VariantAccumulatorExecutor<A, R>>,
}

impl<R, A: Accumulator<R>> VariantProcessor<R, A> {
    pub fn new(
        merger: impl ResultMerger<R> + 'static,
        executor: impl VariantAccumulatorExecutor<A, R> + 'static,
    ) -> Self {
        Self {
            merger: Rc::new(merger),
            executor: Box::new(executor),
        }
    }

    pub fn process(&mut self) -> NativeResult<R> {
        self.executor.start()?;
        if let Err(error) = self.executor.awaitCompletion() {
            // A custom executor can signal Java interruption. Other exceptions
            // (including MultiException) must retain their original type.
            if exceptions::class_of(&*error) == Some("java.lang.InterruptedException") {
                let text = error.to_string();
                return Err(exceptions::error("java.lang.RuntimeException", text).into());
            }
            return Err(error);
        }
        let mut results = Vec::new();
        for accumulator in self.executor.accumulators() {
            let mut guard = accumulator.lock().unwrap_or_else(PoisonError::into_inner);
            results.push(guard.result()?);
        }
        self.merger.merge(results)
    }
}

pub struct Builder<A: Accumulator<R>, R> {
    accumulator_generator: Rc<dyn AccumulatorGenerator<A, R>>,
    reducer: Option<Rc<dyn ResultMerger<R>>>,
    intervals: Option<IntervalList>,
    inputs: Vec<String>,
    thread_count: i32,
}

impl<A: Accumulator<R>, R: 'static> Builder<A, R> {
    pub fn new(accumulator_generator: impl AccumulatorGenerator<A, R> + 'static) -> Self {
        Self {
            accumulator_generator: Rc::new(accumulator_generator),
            reducer: None,
            intervals: None,
            inputs: Vec::new(),
            thread_count: 1,
        }
    }

    pub fn multithreadingBy(&mut self, thread_count: i32) -> NativeResult<&mut Self> {
        if thread_count < 1 {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                "Multithreading value must exceed 0.",
            )
            .into());
        }
        self.thread_count = thread_count;
        Ok(self)
    }

    /// File... converts all inputs to PicardHtsPath before appending them.
    pub fn withInput(
        &mut self,
        vcfs: impl IntoIterator<Item = impl AsRef<Path>>,
    ) -> NativeResult<&mut Self> {
        let paths = vcfs
            .into_iter()
            .map(|f| Ok(file_uri(f.as_ref())?))
            .collect::<NativeResult<Vec<_>>>()?;
        Ok(self.withInputPaths(paths))
    }

    /// PicardHtsPath... retains the supplied order and any duplicate paths.
    pub fn withInputPaths(&mut self, vcfs: impl IntoIterator<Item = impl AsRef<str>>) -> &mut Self {
        self.inputs
            .extend(vcfs.into_iter().map(|path| path.as_ref().to_owned()));
        self
    }

    pub fn limitingProcessedRegionsTo(
        &mut self,
        intervals: &IntervalList,
    ) -> NativeResult<&mut Self> {
        if self.intervals.is_some() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "Already provided an interval list.",
            )
            .into());
        }
        self.intervals = Some(IntervalList::copyOf(intervals)?);
        Ok(self)
    }

    pub fn combiningResultsBy(
        &mut self,
        reducer: impl ResultMerger<R> + 'static,
    ) -> NativeResult<&mut Self> {
        if self.reducer.is_some() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "Already provided a reducer.",
            )
            .into());
        }
        self.reducer = Some(Rc::new(reducer));
        Ok(self)
    }

    pub fn generatingAccumulatorsBy(generator: impl AccumulatorGenerator<A, R> + 'static) -> Self {
        Self::new(generator)
    }

    pub fn build(&self) -> NativeResult<VariantProcessor<R, A>> {
        if self.inputs.is_empty() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "You need to provided some inputs before building.",
            )
            .into());
        }
        let merger = self.reducer.as_ref().ok_or_else(|| {
            exceptions::error(
                "java.lang.IllegalStateException",
                "You must provide a reducer before building.",
            )
        })?;
        let producer = self.composeVcfIteratorProducerFromBuilderArguments()?;
        let executor = MultiThreadedChunkBased::with_generator(
            self.thread_count,
            Arc::new(producer),
            Rc::clone(&self.accumulator_generator),
        )?;
        Ok(VariantProcessor {
            merger: Rc::clone(merger),
            executor: Box::new(executor),
        })
    }

    fn composeVcfIteratorProducerFromBuilderArguments(&self) -> NativeResult<Threadsafe> {
        match self.intervals.as_ref() {
            None => Threadsafe::byHundredMegabasePathChunks(self.inputs.clone()),
            Some(intervals) => {
                Threadsafe::byHundredMegabasePathChunksWithOnTheFlyFilteringByInterval(
                    self.inputs.clone(),
                    intervals,
                )
            }
        }
    }
}
