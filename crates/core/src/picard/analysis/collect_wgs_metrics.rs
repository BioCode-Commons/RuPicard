//! CollectWgsMetrics, whole reference, ordinary locus iterator.
use std::{cell::Cell, rc::Rc};

use super::abstract_wgs_metrics_collector::filters;
use super::single_pass_sam_program::boolean;
use super::wgs_metrics::{COLUMNS, Counts};
use super::wgs_metrics_processor_impl::{LocusLog, Progress};
use crate::helpers::hts_pipeline2::locus_error;
use crate::helpers::{
    hts_records::{self, exception, field},
    hts_wgs::Metrics,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception_from;
use ruhtsjdk::htsjdk::samtools::{
    SAMException,
    reference::ReferenceSequenceFileWalker,
    util::{SamLocusIterator, SequenceUtil},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};

pub(super) const CLASS: &str = "picard.analysis.CollectWgsMetrics";

#[derive(Default)]
pub struct CollectWgsMetrics;

impl<T: Transport> Program<T> for CollectWgsMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run(clp, Report::Single("picard.analysis.WgsMetrics"))
    }
}

fn integer<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<i32, Fault> {
    match field(clp, CLASS, key)? {
        Value::Int(v) => Ok(v),
        other => Err(Fault::Internal(format!("{key} is {other:?}"))),
    }
}

fn ref_error<T: Transport>(ch: &mut Channel<T>, err: SAMException) -> Fault {
    // ReferenceSequenceFileFactory.loadDictionary discards the codec's
    // exception type. For malformed LN, ask Integer.valueOf for the same
    // token observed with and without the FASTA index.
    if let Some(value) = err
        .getMessage()
        .and_then(|s| s.strip_prefix("For input string: \""))
        .and_then(|s| s.strip_suffix('"'))
        && let Err(fault) =
            runtime::parse_number(ch, runtime::Number::Integer, &JavaString::of(value))
    {
        return fault;
    }
    exception(ch, err.getClassName(), err.getMessage().map(str::to_owned))
}

pub(super) enum Report {
    Single(&'static str),
    NonZero,
}

pub(super) fn run<T: Transport>(clp: &mut Clp<'_, T>, report: Report) -> Result<i32, Fault> {
    // Preflight has opened INPUT and REFERENCE_SEQUENCE for reading.
    let input = hts_records::file(clp, CLASS, "INPUT")?;
    let output = JavaString::of(&hts_records::file(clp, CLASS, "OUTPUT")?);
    let reference = clp
        .reference_sequence
        .clone()
        .ok_or_else(|| Fault::Internal("missing reference".into()))?;
    let cap = integer(clp, "COVERAGE_CAP")?;
    let policy = hts_records::common(clp)?.validation_stringency;
    // The nonzero variant opens the reads and constructs the collector
    // before the superclass checks its output. Reuse both objects below.
    let (early_reader, early_counts) = if matches!(report, Report::NonZero) {
        (
            Some(hts_records::pipeline_reader(clp.ch, &input, &policy)?),
            Some(Counts::new(clp.ch, cap)?),
        )
    } else {
        (None, None)
    };
    bytes::assert_file_is_writable(clp.ch, &output)?;
    let sensitivity = match field(clp, CLASS, "THEORETICAL_SENSITIVITY_OUTPUT")? {
        Value::File(path) => {
            bytes::assert_file_is_writable(clp.ch, &path)?;
            Some(path)
        }
        Value::Null => None,
        v => return Err(Fault::Internal(format!("sensitivity output {v:?}"))),
    };
    let mut accumulation = integer(clp, "LOCUS_ACCUMULATION_CAP")?;
    if accumulation < cap {
        let message = runtime::format(
            clp.ch,
            "Setting the LOCUS_ACCUMULATION_CAP to be equal to the COVERAGE_CAP (%d) because it should not be lower",
            &[Value::Int(cap)],
        )?;
        runtime::log(clp.ch, CLASS, Level::Warning, None, &[Value::Str(message)])?;
        accumulation = cap;
    }
    let mut progress = Progress::new(clp.ch)?;
    let mut walker = ReferenceSequenceFileWalker::fromFile(reference.to_string_lossy())
        .map_err(|e| ref_error(clp.ch, e))?;
    let mut reader = match early_reader {
        Some(reader) => reader,
        None => hts_records::pipeline_reader(clp.ch, &input, &policy)?,
    };
    let log = LocusLog::new();
    let iterator = SamLocusIterator::new(&mut reader);
    log.replay(clp.ch)?;
    let mut iter = iterator.map_err(|e| locus_error(clp.ch, e))?;
    iter.setMaxReadsToAccumulatePerLocus(accumulation)
        .and_then(|_| iter.setEmitUncoveredLoci(true))
        .and_then(|_| iter.setQualityScoreCutoff(0))
        .map_err(|e| locus_error(clp.ch, e))?;
    let dict = iter.getHeader().getSequenceDictionary();
    if !dict.isEmpty()
        && let Err(err) =
            SequenceUtil::assertSequenceDictionariesEqual(dict, walker.getSequenceDictionary())
    {
        let cause = exception(clp.ch, err.className(), Some(err.getMessage()));
        if let Fault::Thrown(token) = cause {
            let reads = runtime::file_absolute_path(clp.ch, &JavaString::of(&input))?;
            let fasta = runtime::file_absolute_path(clp.ch, &reference)?;
            let message = runtime::format(
                clp.ch,
                "Sequence dictionary for (%s) does not match sequence dictionary for (%s)",
                &[Value::Str(reads), Value::Str(fasta)],
            )?;
            return Err(picard_exception_from(clp.ch, &message, &token));
        }
        return Err(cause);
    }

    let excluded = Rc::new(Cell::new([0; 4]));
    let min_mapq = integer(clp, "MINIMUM_MAPPING_QUALITY")?;
    let paired = !boolean(clp, CLASS, "COUNT_UNPAIRED")?;
    iter.setSamFilters(Some(filters(clp.ch, min_mapq, paired, excluded.clone())?));
    iter.setMappingQualityScoreCutoff(0);
    iter.setIncludeNonPfReads(false);

    let mut counts = match early_counts {
        Some(counts) => counts,
        None => Counts::new(clp.ch, cap)?,
    };
    let min_q = integer(clp, "MINIMUM_BASE_QUALITY")?;
    let Value::Long(stop) = field(clp, CLASS, "STOP_AFTER")? else {
        return Err(Fault::Internal("missing STOP_AFTER".into()));
    };
    loop {
        let next = iter.hasNext();
        log.replay(clp.ch)?;
        if !next.map_err(|e| locus_error(clp.ch, e))? {
            break;
        }
        let info = iter
            .next()
            .ok_or_else(|| Fault::Internal("locus disappeared".into()))?
            .map_err(|e| locus_error(clp.ch, e))?;
        let seq = walker
            .get(info.getSequenceIndex())
            .map_err(|e| ref_error(clp.ch, e))?;
        let offset = (info.getPosition() - 1) as usize;
        let bases = seq.getBases();
        // A reference can be shorter than its dictionary says.
        let base = bases.get(offset).ok_or_else(|| {
            let message = format!("Index {offset} out of bounds for length {}", bases.len());
            exception(
                clp.ch,
                "java.lang.ArrayIndexOutOfBoundsException",
                Some(message),
            )
        })?;
        if SequenceUtil::isNoCall(*base) {
            continue;
        }
        counts.add(clp.ch, &info, min_q)?;
        if progress.record(clp.ch, &info, stop)? {
            break;
        }
    }
    drop(log);
    counts.excluded[..4].copy_from_slice(&excluded.get());
    let samples = integer(clp, "SAMPLE_SIZE")?;
    let with_bq = boolean(clp, CLASS, "INCLUDE_BQ_HISTOGRAM")?;
    match report {
        Report::NonZero => super::collect_wgs_metrics_with_non_zero_coverage::report(
            clp,
            &output,
            &mut counts,
            samples,
            with_bq,
        )?,
        Report::Single(bean) => {
            let row = counts.metrics(clp.ch, samples)?;
            let mut metrics = Metrics::open(clp, &output)?;
            metrics.bean(bean, COLUMNS)?;
            metrics.row(row)?;
            let mut labels = String::from("coverage\thigh_quality_coverage_count");
            if with_bq {
                labels.push_str("\tunfiltered_baseq_count");
            }
            metrics.histogram(&labels)?;
            for i in 0..counts
                .high
                .len()
                .max(if with_bq { counts.baseq.len() } else { 0 })
            {
                let mut row = vec![
                    Value::Int(i as i32),
                    Value::Long(counts.high.get(i).copied().unwrap_or(0)),
                ];
                if with_bq {
                    row.push(Value::Long(counts.baseq.get(i).copied().unwrap_or(0)));
                }
                metrics.row(row)?;
            }
            metrics.finish(true)?;
        }
    }
    if let Some(path) = sensitivity {
        let Value::List(values) = field(clp, CLASS, "ALLELE_FRACTION")? else {
            return Err(Fault::Internal("missing fractions".into()));
        };
        let fractions = values
            .iter()
            .map(|v| match v {
                Value::Double(bits) => Ok(f64::from_bits(*bits)),
                _ => Err(Fault::Internal("invalid fraction".into())),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let message = runtime::format(
            clp.ch,
            "Calculating theoretical sentitivity at %d allele fractions.",
            &[Value::Int(fractions.len() as i32)],
        )?;
        runtime::log(clp.ch, CLASS, Level::Info, None, &[Value::Str(message)])?;
        counts.sensitivity_file(clp, &path, samples, &fractions)?;
    }
    Ok(0)
}
