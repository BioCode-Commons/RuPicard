//! Port of `picard/analysis/CollectJumpingLibraryMetrics.java` (owner: T30).

use super::directed::insert_size_metrics_collector::Sizes;
use crate::helpers::hts_metrics2::{Report, pair_error};
use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::{
    PairOrientation, SAMRecord, SamPairError, SamPairUtil, SamReader, SortOrder,
};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    bytes,
    functions::{self, Function},
    runtime,
};

const CLASS: &str = "picard.analysis.CollectJumpingLibraryMetrics";
const COLUMNS: &str = concat!(
    "JUMP_PAIRS\tJUMP_DUPLICATE_PAIRS\tJUMP_DUPLICATE_PCT\tJUMP_LIBRARY_SIZE\tJUMP_MEAN_INSERT_SIZE\tJUMP_STDEV_INSERT_SIZE\t",
    "NONJUMP_PAIRS\tNONJUMP_DUPLICATE_PAIRS\tNONJUMP_DUPLICATE_PCT\tNONJUMP_LIBRARY_SIZE\tNONJUMP_MEAN_INSERT_SIZE\tNONJUMP_STDEV_INSERT_SIZE\t",
    "CHIMERIC_PAIRS\tFRAGMENTS\tPCT_JUMPS\tPCT_NONJUMPS\tPCT_CHIMERAS"
);

#[derive(Default)]
pub struct CollectJumpingLibraryMetrics;

#[derive(Default)]
struct Pairs {
    pairs: i32,
    duplicates: i32,
    sizes: Sizes,
}

#[derive(Default)]
struct Library {
    out: Pairs,
    inward: Pairs,
    fragments: i32,
    chimeras: i32,
}

fn fraction(n: i32, total: f64) -> Value {
    Value::double(if total == 0. {
        0.
    } else {
        f64::from(n) / total
    })
}

impl Pairs {
    fn columns<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        tail: i32,
    ) -> Result<[Value; 6], Fault> {
        let size = if self.pairs > 0 && self.duplicates > 0 {
            estimate(
                ch,
                caps,
                self.pairs.into(),
                self.pairs.wrapping_sub(self.duplicates).into(),
            )?
            .unwrap_or_default()
        } else {
            0
        };
        let mut sizes = self.sizes.histogram();
        sizes.trimByTailLimit(tail).map_err(Fault::Internal)?;
        let mean = sizes.getMean().map_err(Fault::Internal)?;
        let diffs: Vec<_> = sizes.keySet().map(|&k| f64::from(k) - mean).collect();
        let squares = functions::pow_to(ch, caps, &diffs, 2.)?;
        let mut count = 0.;
        let mut total = 0.;
        for (b, sq) in sizes.values().zip(squares) {
            count += b.getValue();
            total += b.getValue() * sq;
        }
        Ok([
            Value::Long(self.pairs.into()),
            Value::Long(self.duplicates.into()),
            fraction(self.duplicates, self.pairs.into()),
            Value::Long(size),
            Value::double(mean),
            Value::double((total / (count - 1.)).sqrt()),
        ])
    }
}

// Same Picard calculation as the private MarkDuplicates helper.
// DuplicationMetrics.estimateLibrarySize. Each bisection step depends on
// the previous JVM result. The independent ROI values above go in one batch.
fn estimate<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    pairs: i64,
    unique: i64,
) -> Result<Option<i64>, Fault> {
    if pairs <= 0 || pairs <= unique {
        return Ok(None);
    }
    let c = unique as f64;
    let mut f = |x: f64| -> Result<f64, Fault> {
        Ok(c / x - 1. + functions::math(ch, caps, Function::Exp, &[-(pairs as f64) / x])?[0])
    };
    let (mut lo, mut hi) = (1., 100.);
    if f(c)? < 0. {
        let msg = runtime::format(
            ch,
            "Invalid values for pairs and unique pairs: %d, %d",
            &[Value::Long(pairs), Value::Long(unique)],
        )?;
        return Err(hts::exception(
            ch,
            "java.lang.IllegalStateException",
            Some(msg.to_string_lossy()),
        ));
    }
    while f(hi * c)? > 0. {
        hi *= 10.;
    }
    for _ in 0..40 {
        let r = (lo + hi) / 2.;
        let u = f(r * c)?;
        if u == 0. {
            break;
        }
        if u > 0. {
            lo = r
        } else if u < 0. {
            hi = r
        }
    }
    Ok(Some((c * (lo + hi) / 2.) as i64))
}

impl Library {
    // The first pass stops at the first unplaced first end, even if its mate
    // is mapped. The second pass counts such a fragment and keeps going.
    fn visit(
        &mut self,
        rec: &SAMRecord,
        min: i32,
        cutoff: Option<f64>,
    ) -> Result<bool, SamPairError> {
        if !rec.getFirstOfPairFlag()? {
            return Ok(true);
        }
        if rec.getReadUnmappedFlag() {
            if cutoff.is_some() && !rec.getMateUnmappedFlag()? {
                self.fragments = self.fragments.wrapping_add(1);
                return Ok(true);
            }
            return Ok(rec.getReferenceIndex()? != -1);
        }
        if rec.getMateUnmappedFlag()? {
            self.fragments = self.fragments.wrapping_add(1);
            return Ok(true);
        }
        if rec.getIntegerAttribute("MQ")?.is_some_and(|mq| mq < min)
            || rec.getMappingQuality() < min
        {
            return Ok(true);
        }
        let size = rec.getInferredInsertSize().wrapping_abs();
        if cutoff.is_some_and(|max| f64::from(size) > max)
            || rec.getMateNegativeStrandFlag()? == rec.getReadNegativeStrandFlag()
            || rec.getMateReferenceIndex()? != rec.getReferenceIndex()?
        {
            self.chimeras = self.chimeras.wrapping_add(1);
            return Ok(true);
        }
        let group = if SamPairUtil::getPairOrientation(rec)? == PairOrientation::RF {
            &mut self.out
        } else if cutoff.is_some() {
            &mut self.inward
        } else {
            return Ok(true);
        };
        group.pairs = group.pairs.wrapping_add(1);
        group.duplicates = group
            .duplicates
            .wrapping_add(i32::from(rec.getDuplicateReadFlag()));
        group.sizes.increment(size);
        Ok(true)
    }
}

impl<T: Transport> Program<T> for CollectJumpingLibraryMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let Value::List(inputs) = hts::field(clp, CLASS, "INPUT")? else {
            return Err(Fault::Internal("missing inputs".into()));
        };
        let output = JavaString::of(&hts::file(clp, CLASS, "OUTPUT")?);
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let mut int = |k| match hts::field(clp, CLASS, k)? {
            Value::Int(n) => Ok(n),
            _ => Err(Fault::Internal(format!("missing {k}"))),
        };
        let min = int("MINIMUM_MAPPING_QUALITY")?;
        let tail = int("TAIL_LIMIT")?;
        let chimera = int("CHIMERA_KB_MIN")?;
        let policy = hts::common(clp)?.validation_stringency;
        let mut cutoff = None;
        let mut data = Library::default();
        let limit = 50000 / inputs.len() as i32;
        for pass in 0..2 {
            for input in &inputs {
                let Value::File(path) = input else {
                    return Err(Fault::Internal("non-file input".into()));
                };
                let mut reader = hts::pipeline_reader(clp.ch, &path.to_string_lossy(), &policy)?;
                if pass == 1
                    && reader
                        .getFileHeader()
                        .is_some_and(|h| h.getSortOrder() != SortOrder::coordinate)
                {
                    let name = bytes::file_name(clp.ch, path)?;
                    return Err(picard_exception(
                        clp.ch,
                        &JavaString::of(&format!(
                            "SAM file must {name} must be sorted in coordintate order"
                        )),
                    ));
                }
                let start = data.out.pairs;
                for record in reader.iterator().map_err(|e| hts::read_error(clp.ch, e))? {
                    let rec = record.map_err(|e| hts::read_error(clp.ch, e))?;
                    if !data
                        .visit(&rec, min, cutoff)
                        .map_err(|e| pair_error(clp.ch, e))?
                        || (pass == 0 && data.out.pairs.wrapping_sub(start) >= limit)
                    {
                        break;
                    }
                }
                let _ = reader.close();
            }
            if pass == 0 {
                let sizes = data.out.sizes.histogram();
                let mode = if sizes.isEmpty() {
                    0.
                } else {
                    sizes.getMode().map_err(Fault::Internal)?
                };
                cutoff = Some(mode.max(f64::from(chimera)));
                data = Library::default();
            }
        }
        let caps = caps(runtime::memory(clp.ch)?.max)?;
        let mut row = data.out.columns(clp.ch, &caps, tail)?.to_vec();
        row.extend(data.inward.columns(clp.ch, &caps, tail)?);
        let total =
            f64::from(data.out.pairs.wrapping_add(data.inward.pairs)) + f64::from(data.chimeras);
        row.extend([
            Value::Long(data.chimeras.into()),
            Value::Long(data.fragments.into()),
            fraction(data.out.pairs, total),
            fraction(data.inward.pairs, total),
            fraction(data.chimeras, total),
        ]);
        let mut report = Report::default();
        report.rows.push(row);
        report.write(
            clp,
            &output,
            "picard.analysis.JumpingLibraryMetrics",
            COLUMNS,
            "",
        )?;
        Ok(0)
    }
}
