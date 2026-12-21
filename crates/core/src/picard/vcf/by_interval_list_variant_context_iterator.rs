//! Port of picard/vcf/ByIntervalListVariantContextIterator.java.
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::util::{Interval, IntervalList, IteratorError},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFFileReader, VCFReader},
    },
};
use std::{
    cell::RefCell,
    future::{Future, poll_fn},
    pin::Pin,
    rc::Rc,
    task::{Context, Poll, Waker},
};

/// A pinned producer owns one query at a time and borrows the reader for
/// exactly that query. Its only suspension point is a single ready record.
/// This avoids storing a self-reference or materializing a whole interval.
pub struct ByIntervalListVariantContextIterator<'a> {
    producer: Pin<Box<dyn Future<Output = NativeResult<()>> + 'a>>,
    pending: Rc<RefCell<Option<VariantContext>>>,
    done: bool,
}

#[allow(non_snake_case)]
impl<'a> ByIntervalListVariantContextIterator<'a> {
    pub fn new(reader: &'a mut VCFFileReader, intervals: &IntervalList) -> NativeResult<Self> {
        let intervals = intervals.uniqued()?;
        let pending = Rc::new(RefCell::new(None));
        let ready = Rc::clone(&pending);
        let producer = Box::pin(async move {
            let mut previous = None;
            for region in intervals.iterator() {
                let mut query = reader.query(
                    region.getContig().ok_or("no contig")?,
                    region.getStart(),
                    region.getEnd(),
                )?;
                for item in query.by_ref() {
                    let vc = item?;
                    if previous.is_some_and(|p| Self::overlapsInterval(&vc, p)) {
                        continue;
                    }
                    ready.replace(Some(vc));
                    poll_fn(|_| {
                        if ready.borrow().is_some() {
                            Poll::Pending
                        } else {
                            Poll::Ready(())
                        }
                    })
                    .await;
                }
                query.close();
                previous = Some(region);
            }
            Ok(())
        });
        let mut value = Self {
            producer,
            pending,
            done: false,
        };
        value.advance()?;
        Ok(value)
    }
    fn overlapsInterval(ctx: &VariantContext, interval: &Interval) -> bool {
        interval.getContig() == Some(ctx.getContig())
            && ctx.getStart() <= interval.getEnd()
            && ctx.getEnd() >= interval.getStart()
    }
    fn advance(&mut self) -> NativeResult<()> {
        if !self.done && self.pending.borrow().is_none() {
            let mut context = Context::from_waker(Waker::noop());
            if let Poll::Ready(outcome) = self.producer.as_mut().poll(&mut context) {
                self.done = true;
                outcome?;
            }
        }
        Ok(())
    }
    pub fn hasNext(&self) -> bool {
        self.pending.borrow().is_some()
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<VariantContext> {
        let record = self
            .pending
            .take()
            .ok_or(IteratorError::NoSuchElementException)?;
        self.advance()?;
        Ok(record)
    }
    pub fn remove(&self) -> NativeResult<()> {
        Err(IteratorError::UnsupportedOperationException(None).into())
    }
}
