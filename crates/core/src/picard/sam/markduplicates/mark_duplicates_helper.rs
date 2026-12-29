//! Port of `picard/sam/markduplicates/MarkDuplicatesHelper.java` (owner: T15).
/*
 * The MIT License
 *
 * Copyright (c) 2009-2022 The Broad Institute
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

use super::util::disk_based_read_ends_for_mark_duplicates_map::Record;
use crate::helpers::exceptions::Outcome;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{cell::RefCell, rc::Rc};

/// A helper may return a plain or barcoded end and retain a reference to it.
/// The score hook receives the same object, including updates by the caller.
pub type SharedReadEnds = Rc<RefCell<Record>>;

/// Dispatch shared by standard and flow-based duplicate marking. Null handling
/// and scoring belong to the selected implementation.
#[allow(non_snake_case)]
pub trait MarkDuplicatesHelper {
    fn generateDuplicateIndexes(
        &mut self,
        use_barcodes: bool,
        index_optical_duplicates: bool,
    ) -> Outcome<()>;

    fn buildReadEnds(
        &mut self,
        header: Option<&SAMFileHeader>,
        index: i64,
        rec: Option<Rc<RefCell<SAMRecord>>>,
        use_barcodes: bool,
    ) -> Outcome<Option<SharedReadEnds>>;

    fn getReadDuplicateScore(
        &mut self,
        rec: Option<Rc<RefCell<SAMRecord>>>,
        paired_ends: Option<SharedReadEnds>,
    ) -> JResult<i16>;
}
