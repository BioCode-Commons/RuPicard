//! Port of `picard/analysis/WgsMetricsProcessor.java` (owner: T19).

/*
 * The MIT License
 *
 * Copyright (c) 2016 The Broad Institute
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

use crate::picard::filter::{
    counting_filter::CountingFilter, counting_paired_filter::CountingPairedFilter,
};
use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
use rupicard_jdk::java::lang::throwable::{JResult, ThrowableRef};
use std::{cell::RefCell, rc::Rc};

/// Preserve shared file and filter identity, including a filter supplied twice.
pub type WgsMetricFile = Rc<RefCell<MetricsFile<i32>>>;
pub type WgsFilter = Rc<RefCell<dyn CountingFilter>>;
pub type WgsPairFilter = Rc<RefCell<CountingPairedFilter>>;

#[allow(non_snake_case)]
pub trait WgsMetricsProcessor {
    fn processFile(&mut self) -> Result<(), ThrowableRef>;

    fn addToMetricsFile(
        &mut self,
        file: Option<WgsMetricFile>,
        include_bq_histogram: bool,
        dupe_filter: Option<WgsFilter>,
        adapter_filter: Option<WgsFilter>,
        mapq_filter: Option<WgsFilter>,
        pair_filter: Option<WgsPairFilter>,
    ) -> JResult<()>;
}
