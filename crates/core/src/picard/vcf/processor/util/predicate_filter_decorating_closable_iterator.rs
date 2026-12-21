//! Port of `picard/vcf/processor/util/PredicateFilterDecoratingClosableIterator.java` (owner: T27).
// Copyright (c) 2015 The Broad Institute. See licenses/picard-LICENSE.txt.

use std::fmt;

/// A fallible Java-style source. Item can itself be Option<T> for null elements.
/// Keep hasNext separate because probing, removal and close are observable.
#[allow(non_snake_case)]
pub trait CloseableSource {
    type Item;
    type Error;

    fn hasNext(&mut self) -> Result<bool, Self::Error>;
    fn next(&mut self) -> Result<Self::Item, Self::Error>;
    fn close(&mut self) -> Result<(), Self::Error>;
    fn remove(&mut self) -> Result<(), Self::Error>;
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum FilterError<E> {
    IllegalArgumentException(&'static str),
    NullPointerException(Option<&'static str>),
    IllegalStateException,
    NoSuchElementException,
    Source(E),
}

impl<E: fmt::Display> fmt::Display for FilterError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::IllegalArgumentException(message) => {
                write!(f, "java.lang.IllegalArgumentException: {message}")
            }
            Self::NullPointerException(Some(message)) => {
                write!(f, "java.lang.NullPointerException: {message}")
            }
            Self::NullPointerException(None) => f.write_str("java.lang.NullPointerException"),
            Self::IllegalStateException => f.write_str("java.lang.IllegalStateException"),
            Self::NoSuchElementException => f.write_str("java.util.NoSuchElementException"),
            Self::Source(error) => error.fmt(f),
        }
    }
}

impl<E: std::error::Error + 'static> std::error::Error for FilterError<E> {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        if let Self::Source(error) = self {
            Some(error)
        } else {
            None
        }
    }
}

enum State<T> {
    NotReady,
    Ready(T),
    Done,
    Failed,
}

pub struct PredicateFilterDecoratingClosableIterator<I: CloseableSource, P> {
    underlying_iterator: I,
    predicates: Vec<P>,
    state: State<I::Item>,
}

#[allow(non_snake_case)]
impl<I, P> PredicateFilterDecoratingClosableIterator<I, P>
where
    I: CloseableSource,
    P: FnMut(&I::Item) -> Result<bool, I::Error>,
{
    pub fn new(underlying_iterator: I, predicates: Vec<P>) -> Result<Self, FilterError<I::Error>> {
        if predicates.is_empty() {
            return Err(FilterError::IllegalArgumentException(
                "predicates must not be empty",
            ));
        }
        Ok(Self {
            underlying_iterator,
            predicates,
            state: State::NotReady,
        })
    }

    /// Explicit nulls at the API boundary, in the same order as the
    /// collection check and the calls to Guava Iterators.filter.
    pub fn new_nullable(
        underlying_iterator: Option<I>,
        predicates: Option<Vec<Option<P>>>,
    ) -> Result<Self, FilterError<I::Error>> {
        let predicates = predicates.ok_or(FilterError::NullPointerException(Some(
            r#"Cannot invoke "java.util.Collection.isEmpty()" because "predicates" is null"#,
        )))?;
        if predicates.is_empty() {
            return Err(FilterError::IllegalArgumentException(
                "predicates must not be empty",
            ));
        }
        let source = underlying_iterator.ok_or(FilterError::NullPointerException(None))?;
        let predicates = predicates
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or(FilterError::NullPointerException(None))?;
        Self::new(source, predicates)
    }

    pub fn hasNext(&mut self) -> Result<bool, FilterError<I::Error>> {
        match self.state {
            State::Ready(_) => return Ok(true),
            State::Done => return Ok(false),
            State::Failed => return Err(FilterError::IllegalStateException),
            State::NotReady => {}
        }
        // Guava's outer AbstractIterator is failed until computeNext returns.
        // Its single pending element survives repeated probes and delegate calls.
        self.state = State::Failed;
        'read: while self
            .underlying_iterator
            .hasNext()
            .map_err(FilterError::Source)?
        {
            let item = self
                .underlying_iterator
                .next()
                .map_err(FilterError::Source)?;
            for predicate in &mut self.predicates {
                if !predicate(&item).map_err(FilterError::Source)? {
                    continue 'read;
                }
            }
            self.state = State::Ready(item);
            return Ok(true);
        }
        self.state = State::Done;
        Ok(false)
    }

    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> Result<I::Item, FilterError<I::Error>> {
        if !self.hasNext()? {
            return Err(FilterError::NoSuchElementException);
        }
        let State::Ready(item) = std::mem::replace(&mut self.state, State::NotReady) else {
            unreachable!("a successful probe always retains the item");
        };
        Ok(item)
    }

    pub fn close(&mut self) -> Result<(), FilterError<I::Error>> {
        self.underlying_iterator
            .close()
            .map_err(FilterError::Source)
    }

    pub fn remove(&mut self) -> Result<(), FilterError<I::Error>> {
        self.underlying_iterator
            .remove()
            .map_err(FilterError::Source)
    }
}
