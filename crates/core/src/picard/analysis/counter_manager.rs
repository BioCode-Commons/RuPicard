//! Port of picard/analysis/CounterManager.java.
#![allow(non_snake_case)]

use crate::helpers::exceptions::error;
use rupicard_jdk::java::lang::throwable::JResult;
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
};

pub struct CounterManager {
    arrayLength: i32,
    readLength: i32,
    offset: Rc<Cell<i32>>,
    arrays: Vec<Counter>,
}

/// Clones represent the same registered counter and share its manager's offset.
#[derive(Clone)]
pub struct Counter {
    offset: Rc<Cell<i32>>,
    array: Rc<RefCell<Vec<i32>>>,
}

impl CounterManager {
    pub fn new(arrayLength: i32, readLength: i32) -> Self {
        Self {
            arrayLength,
            readLength,
            offset: Rc::new(Cell::new(0)),
            arrays: Vec::with_capacity(2),
        }
    }

    pub fn getOffset(&self) -> i32 {
        self.offset.get()
    }
    pub fn setOffset(&self, offset: i32) {
        self.offset.set(offset);
    }

    pub fn checkOutOfBounds(&self, locusPosition: i32) -> JResult<()> {
        let distance = locusPosition.wrapping_sub(self.getOffset());
        if distance.wrapping_add(self.readLength) >= self.arrayLength {
            if distance < self.arrayLength {
                self.rebase(locusPosition)?;
            } else {
                self.clear();
                self.setOffset(locusPosition);
            }
        }
        Ok(())
    }

    #[doc(hidden)]
    pub fn rebase(&self, locusPosition: i32) -> JResult<()> {
        if locusPosition < self.getOffset() {
            return Err(error(
                "java.lang.IllegalArgumentException",
                "Position in the reference sequence is lesser than offset.",
            ));
        }
        let skip = locusPosition.wrapping_sub(self.getOffset());
        // System.arraycopy checks the range only when at least one counter
        // exists. A manager without counters can move past the old window.
        for counter in &self.arrays {
            let mut array = counter.array.borrow_mut();
            if skip < 0 {
                return Err(error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!(
                        "arraycopy: source index {skip} out of bounds for int[{}]",
                        array.len()
                    ),
                ));
            }
            let retained = self.arrayLength.wrapping_sub(skip);
            if retained < 0 {
                return Err(error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("arraycopy: length {retained} is negative"),
                ));
            }
            array.copy_within(skip as usize.., 0);
            array[retained as usize..].fill(0);
        }
        self.setOffset(locusPosition);
        Ok(())
    }

    pub fn clear(&self) {
        for counter in &self.arrays {
            counter.array.borrow_mut().fill(0);
        }
        self.setOffset(0);
    }

    pub fn newCounter(&mut self) -> JResult<Counter> {
        let counter = Counter::new(self, self.arrayLength)?;
        self.arrays.push(counter.clone());
        Ok(counter)
    }
}

impl Counter {
    fn new(manager: &CounterManager, arrayLength: i32) -> JResult<Self> {
        if arrayLength < 0 {
            return Err(error(
                "java.lang.NegativeArraySizeException",
                arrayLength.to_string(),
            ));
        }
        if arrayLength > i32::MAX - 2 {
            return Err(error(
                "java.lang.OutOfMemoryError",
                "Requested array size exceeds VM limit",
            ));
        }
        Ok(Self {
            offset: manager.offset.clone(),
            array: Rc::new(RefCell::new(vec![0; arrayLength as usize])),
        })
    }

    pub fn increment(&self, index: i32) -> JResult<()> {
        self.checkIndex(index)?;
        let mut a = self.array.borrow_mut();
        let value = &mut a[index.wrapping_sub(self.offset.get()) as usize];
        *value = value.wrapping_add(1);
        Ok(())
    }
    pub fn get(&self, index: i32) -> JResult<i32> {
        self.checkIndex(index)?;
        Ok(self.array.borrow()[index.wrapping_sub(self.offset.get()) as usize])
    }
    // Equivalence: EQP-WGS-BATCHES
    /// Publish a completed slice, omitting the prefix dropped by rebase.
    pub(crate) fn restore(&self, start: i32, values: impl Iterator<Item = i32>) {
        let offset = self.offset.get();
        let skip = (offset - start).max(0) as usize;
        let first = (start - offset).max(0) as usize;
        let mut array = self.array.borrow_mut();
        for (slot, value) in array[first..].iter_mut().zip(values.skip(skip)) {
            *slot = value;
        }
    }
    fn checkIndex(&self, index: i32) -> JResult<()> {
        let i = index.wrapping_sub(self.offset.get());
        if i < 0 || i as usize >= self.array.borrow().len() {
            return Err(error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "The requested index {index} is out of counter bounds. Possible cause of exception can be wrong READ_LENGTH parameter (much smaller than actual read length)"
                ),
            ));
        }
        Ok(())
    }
}
