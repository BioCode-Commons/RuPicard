//! SinglePassSamProgram with an empty output collection. The metrics
//! path is opened only in finish(), even when it is not writable.
use crate::helpers::{
    hts_records::{self, Progress, field},
    hts_wgs::{Metrics, caps},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMRecordError, SamReader, SortOrder};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    functions::{self, Function},
    runtime::{self, Level},
};
use std::collections::BTreeMap;

const CLASS: &str = "picard.sam.markduplicates.CollectDuplicateMetrics";
const SINGLE: &str = "picard.analysis.SinglePassSamProgram";
const UNKNOWN: &str = "Unknown Library";
const COLUMNS: &str = concat!(
    "LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\t",
    "UNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\tREAD_PAIR_OPTICAL_DUPLICATES\t",
    "PERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE"
);

#[derive(Default)]
pub struct CollectDuplicateMetrics;

#[derive(Default)]
struct Library {
    unpaired: i64,
    paired: i64,
    secondary: i64,
    unmapped: i64,
    single_dups: i64,
    pair_dups: i64,
    size: Option<i64>,
}

impl Library {
    fn count(&mut self, rec: &SAMRecord) -> Result<(), SAMRecordError> {
        if rec.getReadUnmappedFlag() {
            self.unmapped = self.unmapped.wrapping_add(1);
        } else if rec.isSecondaryOrSupplementary() {
            self.secondary = self.secondary.wrapping_add(1);
        } else if !rec.getReadPairedFlag() || rec.getMateUnmappedFlag()? {
            self.unpaired = self.unpaired.wrapping_add(1);
            self.single_dups = self
                .single_dups
                .wrapping_add(i64::from(rec.getDuplicateReadFlag()));
        } else {
            self.paired = self.paired.wrapping_add(1);
            self.pair_dups = self
                .pair_dups
                .wrapping_add(i64::from(rec.getDuplicateReadFlag()));
        }
        Ok(())
    }

    fn row(&self, name: JavaString) -> [Value; 10] {
        let pct = if self.unpaired.wrapping_add(self.paired) == 0 {
            0.
        } else {
            self.single_dups
                .wrapping_add(self.pair_dups.wrapping_mul(2)) as f64
                / self.unpaired.wrapping_add(self.paired.wrapping_mul(2)) as f64
        };
        [
            Value::Str(name),
            Value::Long(self.unpaired),
            Value::Long(self.paired),
            Value::Long(self.secondary),
            Value::Long(self.unmapped),
            Value::Long(self.single_dups),
            Value::Long(self.pair_dups),
            Value::Long(0),
            Value::double(pct),
            self.size.map_or(Value::Null, Value::Long),
        ]
    }
}

// DuplicationMetrics.estimateLibrarySize. Advance all active libraries
// together so each dependent step requests a column of Math.exp values.
struct Estimate {
    index: usize,
    pairs: f64,
    unique: f64,
    low: f64,
    high: f64,
}

fn estimate<T: Transport>(
    ch: &mut Channel<T>,
    libs: &mut [(JavaString, Library)],
) -> Result<Vec<[Value; 2]>, Fault> {
    let limits = caps(ch)?;
    let mut active = Vec::new();
    for (index, (_, lib)) in libs.iter_mut().enumerate() {
        lib.paired /= 2;
        lib.pair_dups /= 2;
        // At m=1 and positive unique count, f is exp(-pairs/unique)
        // and never negative. All-duplicate pairs yield size zero.
        if lib.paired > 0 && lib.pair_dups > 0 {
            let unique = lib.paired - lib.pair_dups;
            if unique == 0 {
                lib.size = Some(0);
            } else {
                active.push(Estimate {
                    index,
                    pairs: lib.paired as f64,
                    unique: unique as f64,
                    low: 1.,
                    high: 100.,
                });
            }
        }
    }
    let mut search: Vec<usize> = (0..active.len()).collect();
    while !search.is_empty() {
        let exponents: Vec<_> = search
            .iter()
            .map(|&i| {
                let s = &active[i];
                -s.pairs / (s.high * s.unique)
            })
            .collect();
        let values = functions::math(ch, &limits, Function::Exp, &exponents)?;
        let mut more = Vec::new();
        for (i, exp) in search.into_iter().zip(values) {
            let s = &mut active[i];
            if s.unique / (s.high * s.unique) - 1. + exp > 0. {
                s.high *= 10.;
                more.push(i);
            }
        }
        search = more;
    }
    let mut evaluate = |xs: &[f64], states: &[Estimate]| {
        let exponents: Vec<_> = states.iter().zip(xs).map(|(s, &x)| -s.pairs / x).collect();
        functions::math(ch, &limits, Function::Exp, &exponents)
    };
    for _ in 0..40 {
        if active.is_empty() {
            break;
        }
        let xs: Vec<_> = active
            .iter()
            .map(|s| (s.low + s.high) / 2. * s.unique)
            .collect();
        let values = evaluate(&xs, &active)?;
        let mut more = Vec::new();
        for ((mut s, x), exp) in active.into_iter().zip(xs).zip(values) {
            let u = s.unique / x - 1. + exp;
            let mid = (s.low + s.high) / 2.;
            if u == 0. {
                libs[s.index].1.size = Some((s.unique * (s.low + s.high) / 2.) as i64);
                continue;
            }
            if u > 0. {
                s.low = mid;
            } else if u < 0. {
                s.high = mid;
            }
            more.push(s);
        }
        active = more;
    }
    for s in active {
        libs[s.index].1.size = Some((s.unique * (s.low + s.high) / 2.) as i64);
    }
    let mut roi = Vec::new();
    if let [(_, lib)] = libs
        && let Some(n) = lib.size
    {
        let exponents: Vec<_> = (1..=100)
            .map(|x| -(f64::from(x) * lib.paired as f64) / n as f64)
            .collect();
        let values = functions::math(ch, &limits, Function::Exp, &exponents)?;
        let unique = (lib.paired - lib.pair_dups) as f64;
        for (x, exp) in (1..=100).zip(values) {
            let key = runtime::to_string(ch, &Value::double(f64::from(x)))?;
            roi.push([
                Value::Str(key),
                Value::double(n as f64 * (1. - exp) / unique),
            ]);
        }
    }
    Ok(roi)
}

impl<T: Transport> Program<T> for CollectDuplicateMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = hts_records::file(clp, SINGLE, "INPUT")?;
        let output = JavaString::of(&hts_records::file(clp, CLASS, "METRICS_FILE")?);
        let Value::Bool(assume) = field(clp, SINGLE, "ASSUME_SORTED")? else {
            return Err(Fault::Internal("missing ASSUME_SORTED".into()));
        };
        let Value::Long(stop) = field(clp, SINGLE, "STOP_AFTER")? else {
            return Err(Fault::Internal("missing STOP_AFTER".into()));
        };
        let policy = hts_records::common(clp)?.validation_stringency;
        let mut reader = hts_records::pipeline_reader(clp.ch, &input, &policy)?;
        let header = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
        let sort = header.getSortOrder();
        if sort != SortOrder::coordinate {
            if !assume {
                let absolute = runtime::file_absolute_path(clp.ch, &JavaString::of(&input))?;
                let message = format!(
                    "File {absolute} should be coordinate sorted but the header says the sort order is {sort}. If you believe the file to be coordinate sorted you may pass ASSUME_SORTED=true"
                );
                return Err(picard_exception(clp.ch, &JavaString::of(&message)));
            }
            let text = format!(
                "File reports sort order '{sort}', assuming it's coordinate sorted anyway."
            );
            runtime::log(clp.ch, SINGLE, Level::Warning, None, &[Value::str(&text)])?;
        }
        let mut libraries = BTreeMap::<String, Library>::new();
        for group in header.getReadGroups() {
            libraries
                .entry(group.getLibrary().unwrap_or(UNKNOWN).to_owned())
                .or_default();
        }
        let mut progress = Progress::new(clp.ch)?;
        let records = reader
            .iterator()
            .map_err(|e| hts_records::read_error(clp.ch, e))?;
        for result in records {
            let rec = result.map_err(|e| hts_records::read_error(clp.ch, e))?;
            let mut fail = |e: SAMRecordError| {
                hts_records::exception(
                    clp.ch,
                    e.className(),
                    e.getMessageOrNull().map(str::to_owned),
                )
            };
            let name = rec
                .getReadGroup()
                .map_err(&mut fail)?
                .and_then(|g| g.getLibrary())
                .unwrap_or(UNKNOWN);
            let lib = match libraries.get_mut(name) {
                Some(lib) => lib,
                None => libraries.entry(name.to_owned()).or_default(),
            };
            lib.count(&rec).map_err(fail)?;
            progress.record(clp.ch, SINGLE, "Processed", &rec)?;
            if stop > 0 && progress.count >= stop {
                break;
            }
        }
        let _ = reader.close();
        // The TreeMap order is Java String's natural UTF-16 order.
        let mut rows: Vec<_> = libraries
            .into_iter()
            .map(|(k, v)| (JavaString::of(&k), v))
            .collect();
        rows.sort_by(|a, b| a.0.0.cmp(&b.0.0));
        let roi = estimate(clp.ch, &mut rows)?;
        let mut out = Metrics::open(clp, &output)?;
        if !rows.is_empty() {
            out.bean("picard.sam.DuplicationMetrics", COLUMNS)?;
            for (name, lib) in rows {
                out.row(lib.row(name))?;
            }
        }
        let hist = !roi.is_empty();
        if hist {
            out.typed_histogram("java.lang.Double", "BIN\tCoverageMult")?;
            for row in roi {
                out.row(row)?;
            }
        }
        out.finish(hist)?;
        Ok(0)
    }
}
