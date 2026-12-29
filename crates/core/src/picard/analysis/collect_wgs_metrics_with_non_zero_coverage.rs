/*
 * The MIT License
 *
 * Copyright (c) 2016 Nils Homer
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

#![allow(non_snake_case)]

use super::{
    abstract_wgs_metrics_collector::WgsIntervals,
    collect_wgs_metrics::{CollectWgsMetrics, WgsMode},
    wgs_metrics::WgsMetrics,
};
use crate::helpers::{
    exceptions::{self, error, null},
    lifecycle,
};
use ruhtsjdk::htsjdk::samtools::util::Histogram;
use rupicard_jdk::java::lang::throwable::JResult;

const CLASS: &str =
    "picard.analysis.CollectWgsMetricsWithNonZeroCoverage$WgsMetricsWithNonZeroCoverage";
pub struct WgsMetricsWithNonZeroCoverage {
    pub base: WgsMetrics,
    pub CATEGORY: Option<Category>,
}
impl Default for WgsMetricsWithNonZeroCoverage {
    fn default() -> Self {
        Self::new()
    }
}
impl WgsMetricsWithNonZeroCoverage {
    pub fn new() -> Self {
        Self {
            base: WgsMetrics {
                metric_class: Some(CLASS),
                ..WgsMetrics::new()
            },
            CATEGORY: None,
        }
    }
    #[allow(clippy::too_many_arguments)]
    pub fn withHistograms(
        intervals: Option<&WgsIntervals>,
        highQualityDepthHistogram: Option<Histogram<i32>>,
        unfilteredDepthHistogram: Option<Histogram<i32>>,
        adapter: f64,
        mapq: f64,
        dupes: f64,
        pairing: f64,
        baseq: f64,
        overlap: f64,
        capping: f64,
        total: f64,
        coverageCap: i32,
        unfilteredBaseQHistogram: Option<Histogram<i32>>,
        sampleSize: i32,
    ) -> JResult<Self> {
        let mut base = WgsMetrics::withHistograms(
            intervals,
            highQualityDepthHistogram,
            unfilteredDepthHistogram,
            adapter,
            mapq,
            dupes,
            pairing,
            baseq,
            overlap,
            capping,
            total,
            coverageCap,
            unfilteredBaseQHistogram,
            sampleSize,
        )?;
        base.metric_class = Some(CLASS);
        Ok(Self {
            base,
            CATEGORY: None,
        })
    }
}
impl CollectWgsMetricsWithNonZeroCoverage {
    #[allow(clippy::too_many_arguments)]
    pub fn generateWgsMetrics(
        intervals: Option<&WgsIntervals>,
        highQualityDepthHistogram: Option<Histogram<i32>>,
        unfilteredDepthHistogram: Option<Histogram<i32>>,
        adapter: f64,
        mapq: f64,
        dupes: f64,
        pairing: f64,
        baseq: f64,
        overlap: f64,
        capping: f64,
        total: f64,
        coverageCap: i32,
        unfilteredBaseQHistogram: Option<Histogram<i32>>,
        sampleSize: i32,
    ) -> JResult<WgsMetrics> {
        WgsMetricsWithNonZeroCoverage::withHistograms(
            intervals,
            highQualityDepthHistogram,
            unfilteredDepthHistogram,
            adapter,
            mapq,
            dupes,
            pairing,
            baseq,
            overlap,
            capping,
            total,
            coverageCap,
            unfilteredBaseQHistogram,
            sampleSize,
        )
        .map(|metric| metric.base)
    }
}
use super::{
    abstract_wgs_metrics_collector::{WgsPolicy, bump},
    collect_wgs_metrics::{WgsLocus, WgsMetricsCollector},
    wgs_metrics_processor::{WgsFilter, WgsMetricFile, WgsPairFilter},
    wgs_metrics_processor_impl::{WgsCollector, WgsHistograms},
};
use crate::picard::{cmdline::command_line_program::NativeResult, util::r_executor::RExecutor};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader,
    metrics::{MetricBase, MetricField},
    reference::ReferenceSequence,
    util::{AbstractLocusInfo, EdgingRecordAndOffset, EdgingRecordType, IOUtil},
};
use rupicard_jdk::java::lang::j_str::JStr;
use std::{cell::RefCell, path::PathBuf, rc::Rc, time::SystemTime};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(non_camel_case_types)]
pub enum Category {
    WHOLE_GENOME,
    NON_ZERO_REGIONS,
}

impl WgsMetricsWithNonZeroCoverage {
    pub fn metric(&self) -> MetricBase {
        let header = MetricField::new(
            "CATEGORY",
            self.CATEGORY.map(|c| format!("{c:?}")).unwrap_or_default(),
        );
        MetricBase::withFields(
            CLASS,
            std::iter::once(header).chain(self.base.metric().fields().iter().cloned()),
        )
    }
}
pub struct CollectWgsMetricsWithNonZeroCoverage {
    pub base: WgsPolicy,
    pub CHART_OUTPUT: Option<PathBuf>,
    collector: Option<WgsMetricsWithNonZeroCoverageCollector>,
    samReader: Option<FactorySamReader<'static>>,
}
impl CollectWgsMetricsWithNonZeroCoverage {
    pub fn from_policy(mut policy: CollectWgsMetrics, chart: Option<PathBuf>) -> Self {
        policy.mode = WgsMode::NonZero;
        Self {
            base: Rc::new(RefCell::new(policy)),
            CHART_OUTPUT: chart,
            collector: None,
            samReader: None,
        }
    }
    pub fn customCommandLineValidation(
        &self,
    ) -> crate::picard::cmdline::command_line_program::NativeResult<Option<Vec<String>>> {
        if self.CHART_OUTPUT.is_none() {
            return Ok(None);
        }
        let executor = RExecutor::default();
        if executor.runningInGatkLiteDocker()? {
            return Ok(Some(vec!["The histogram file cannot be written because it requires R, which is not available in the GATK Lite Docker image.".into()]));
        }
        if let Err(e) = executor.executeFromClasspath(
            Some(&JStr::from("picard/analysis/checkRInstallation.R")),
            Some(&[]),
        ) {
            if exceptions::is_subclass(e.class(), "htsjdk.samtools.SAMException") {
                return Ok(Some(vec![
                    "R is not installed on this machine. It is required for creating the chart."
                        .into(),
                ]));
            }
            return Err(e.into());
        }
        Ok(None)
    }
    pub fn getSamReader(&mut self) -> NativeResult<&mut FactorySamReader<'static>> {
        if self.samReader.is_none() {
            self.samReader = Some(self.base.borrow_mut().getSamReader()?);
        }
        Ok(self.samReader.as_mut().expect("initialized reader"))
    }
    pub fn doWork(mut self, command: &str, started: SystemTime) -> NativeResult<i32> {
        if let Some(chart) = &self.CHART_OUTPUT {
            IOUtil::assertFileIsWritable(chart)?;
        }
        IOUtil::assertFileIsReadableNullable(self.base.borrow().INPUT.as_deref())?;
        self.getSamReader()?;
        // Picard creates this collector before the parent assigns INTERVALS.
        let policy = self.base.clone();
        let cap = policy.borrow().COVERAGE_CAP;
        let intervals = Rc::new(RefCell::new(policy.borrow().getIntervalsToExamine()?));
        self.collector = Some(WgsMetricsWithNonZeroCoverageCollector::new(
            Some(policy.clone()),
            cap,
            Some(intervals),
        )?);
        let reader = self.samReader.take();
        let collector = self.getCollector(cap, None)?;
        CollectWgsMetrics::run_policy(policy.clone(), reader, Some(collector), command, started)?;
        if let Some(chart) = &self.CHART_OUTPUT {
            let cfg = policy.borrow();
            let groups = cfg.getSamFileHeader()?.getReadGroups();
            let subtitle = if let [group] = groups {
                group.getLibrary().unwrap_or_default()
            } else {
                ""
            };
            let collector = self.collector.as_ref().expect("initialized collector");
            if collector.areHistogramsEmpty()? {
                lifecycle::log("CollectWgsMetricsWithNonZeroCoverage")
                    .warn(["No valid bases found in input file. No plot will be produced."]);
            } else {
                let output =
                    IOUtil::absolutePath(cfg.OUTPUT.as_ref().ok_or("Missing required OUTPUT")?)?;
                let chart = IOUtil::absolutePath(chart)?;
                let name = cfg
                    .INPUT
                    .as_ref()
                    .and_then(|p| p.file_name())
                    .ok_or("Missing required INPUT")?;
                let args = [
                    Some(JStr::from(output.to_string_lossy().as_ref())),
                    Some(JStr::from(chart.to_string_lossy().replace('%', "%%"))),
                    Some(JStr::from(name.to_string_lossy().as_ref())),
                    Some(JStr::from(subtitle)),
                ];
                let status = RExecutor::default().executeFromClasspath(
                    Some(&JStr::from("picard/analysis/wgsHistogram.R")),
                    Some(&args),
                )?;
                if status != 0 {
                    return Err(error(
                        "picard.PicardException",
                        format!("R script wgsHistogram.R failed with return code {status}"),
                    )
                    .into());
                }
            }
        }
        Ok(0)
    }
    pub fn getCollector(
        &mut self,
        coverageCap: i32,
        _intervals: Option<WgsIntervals>,
    ) -> JResult<&mut WgsMetricsWithNonZeroCoverageCollector> {
        let collector = self.collector.as_mut().ok_or_else(|| {
            null("Cannot read field \"coverageCap\" because \"this.collector\" is null")
        })?;
        let cap = collector.ordinary.base.coverageCap;
        if coverageCap != cap {
            return Err(error(
                "java.lang.IllegalArgumentException",
                format!(
                    "coverageCap has to be the same as the internal coverageCap, found {coverageCap} and {cap}"
                ),
            ));
        }
        Ok(collector)
    }
}
pub struct WgsMetricsWithNonZeroCoverageCollector {
    pub ordinary: WgsMetricsCollector,
    pub highQualityDepthHistogram: Option<Histogram<i32>>,
    pub highQualityDepthHistogramNonZero: Option<Histogram<i32>>,
}
impl WgsMetricsWithNonZeroCoverageCollector {
    pub fn new(
        metrics: Option<WgsPolicy>,
        coverageCap: i32,
        intervals: Option<WgsIntervals>,
    ) -> JResult<Self> {
        Ok(Self {
            ordinary: WgsMetricsCollector::new(metrics, coverageCap, intervals)?,
            highQualityDepthHistogram: None,
            highQualityDepthHistogramNonZero: None,
        })
    }
    pub fn addToMetricsFile(
        &mut self,
        file: Option<WgsMetricFile>,
        includeBQHistogram: bool,
        dupe: Option<WgsFilter>,
        adapter: Option<WgsFilter>,
        mapq: Option<WgsFilter>,
        pair: Option<WgsPairFilter>,
    ) -> JResult<()> {
        self.ordinary.base.check_histograms()?;
        self.highQualityDepthHistogram = Some(self.getDepthHistogram());
        self.highQualityDepthHistogramNonZero = Some(self.getDepthHistogramNonZero());
        let base = &mut self.ordinary.base;
        let whole = WgsMetricsWithNonZeroCoverage {
            base: base.getMetrics(dupe.clone(), adapter.clone(), mapq.clone(), pair.clone())?,
            CATEGORY: Some(Category::WHOLE_GENOME),
        };
        // The parent computes optional sensitivity after this mutation, using the same arrays.
        base.highQualityDepthHistogramArray[0] = 0;
        base.unfilteredDepthHistogramArray[0] = 0;
        let non_zero = WgsMetricsWithNonZeroCoverage {
            base: base.getMetrics(dupe, adapter, mapq, pair)?,
            CATEGORY: Some(Category::NON_ZERO_REGIONS),
        };
        let file=file.ok_or_else(||null("Cannot invoke \"htsjdk.samtools.metrics.MetricsFile.addMetric(htsjdk.samtools.metrics.MetricBase)\" because \"file\" is null"))?;
        {
            let mut f = file.borrow_mut();
            f.addMetric(whole.metric());
            f.addMetric(non_zero.metric());
            f.addHistogram(Histogram::copyOf(
                self.highQualityDepthHistogram
                    .as_ref()
                    .expect("whole histogram"),
            ));
            f.addHistogram(Histogram::copyOf(
                self.highQualityDepthHistogramNonZero
                    .as_ref()
                    .expect("nonzero histogram"),
            ));
        }
        if includeBQHistogram {
            base.addBaseQHistogram(&file)
        }
        Ok(())
    }
    pub fn getDepthHistogram(&self) -> Histogram<i32> {
        let base = &self.ordinary.base;
        base.getHistogram(
            &base.highQualityDepthHistogramArray,
            "coverage",
            "count_WHOLE_GENOME",
        )
    }
    pub fn getDepthHistogramNonZero(&self) -> Histogram<i32> {
        let mut hist = Histogram::withLabels("coverage", "count_NON_ZERO_REGIONS");
        for (i, &count) in self
            .ordinary
            .base
            .highQualityDepthHistogramArray
            .iter()
            .enumerate()
            .skip(1)
        {
            hist.incrementBy(i as i32, count as f64)
        }
        hist
    }
    pub fn areHistogramsEmpty(&self) -> JResult<bool> {
        Ok(self.highQualityDepthHistogram.as_ref().ok_or_else(||null("Cannot invoke \"htsjdk.samtools.util.Histogram.isEmpty()\" because \"this.highQualityDepthHistogram\" is null"))?.isEmpty()||
           self.highQualityDepthHistogramNonZero.as_ref().ok_or_else(||null("Cannot invoke \"htsjdk.samtools.util.Histogram.isEmpty()\" because \"this.highQualityDepthHistogramNonZero\" is null"))?.isEmpty())
    }
}

trait NonZeroLocus {
    fn collect_into(
        &self,
        ordinary: &mut WgsMetricsCollector,
        r: Option<&ReferenceSequence>,
        n: bool,
    ) -> JResult<()>;
}
impl NonZeroLocus for WgsLocus {
    fn collect_into(
        &self,
        ordinary: &mut WgsMetricsCollector,
        r: Option<&ReferenceSequence>,
        n: bool,
    ) -> JResult<()> {
        ordinary.addInfo(Some(self), r, n)
    }
}
impl NonZeroLocus for AbstractLocusInfo<EdgingRecordAndOffset> {
    fn collect_into(
        &self,
        ordinary: &mut WgsMetricsCollector,
        _r: Option<&ReferenceSequence>,
        n: bool,
    ) -> JResult<()> {
        if n {
            return Ok(());
        }
        // Picard's nonzero collector always uses the ordinary collector, even for a fast iterator.
        // Java only attempts the incompatible cast when it encounters an actual offset.
        if let Some(edge) = self.getRecordAndOffsets().first() {
            let kind = match edge.getType() {
                EdgingRecordType::BEGIN => "Start",
                EdgingRecordType::END => "End",
            };
            let source =
                format!("htsjdk.samtools.util.EdgingRecordAndOffset${kind}EdgingRecordAndOffset");
            let target = "htsjdk.samtools.util.SamLocusIterator$RecordAndOffset";
            return Err(error(
                "java.lang.ClassCastException",
                format!(
                    "class {source} cannot be cast to class {target} ({source} and {target} are in unnamed module of loader 'app')"
                ),
            ));
        }
        bump(&mut ordinary.base.highQualityDepthHistogramArray, 0)?;
        bump(&mut ordinary.base.unfilteredDepthHistogramArray, 0)
    }
}
impl<L: NonZeroLocus> WgsCollector<L> for WgsMetricsWithNonZeroCoverageCollector {
    fn reference_base_n(&mut self, pos: i32, r: Option<&ReferenceSequence>) -> JResult<bool> {
        self.ordinary.base.isReferenceBaseN(pos, r)
    }
    fn add_info(&mut self, info: &L, r: Option<&ReferenceSequence>, n: bool) -> JResult<()> {
        info.collect_into(&mut self.ordinary, r, n)
    }
    fn time_to_stop(&mut self, n: i64) -> JResult<bool> {
        Ok(self.ordinary.base.isTimeToStop(n))
    }
    fn set_counter(&mut self, n: i64) -> JResult<()> {
        self.ordinary.base.setCounter(n);
        Ok(())
    }
    fn finish_batches(&mut self) {
        self.ordinary.base.finish_batches();
    }
    fn histograms(&self) -> WgsHistograms<'_> {
        self.ordinary.base.histograms()
    }
    fn write_metrics(
        &mut self,
        f: Option<WgsMetricFile>,
        b: bool,
        d: Option<WgsFilter>,
        a: Option<WgsFilter>,
        m: Option<WgsFilter>,
        p: Option<WgsPairFilter>,
    ) -> JResult<()> {
        self.addToMetricsFile(f, b, d, a, m, p)
    }
}
