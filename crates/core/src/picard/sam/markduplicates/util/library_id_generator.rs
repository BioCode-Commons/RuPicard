//! Port of `picard/sam/markduplicates/util/LibraryIdGenerator.java` (owner: T15).

use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SAMRecordError};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    bytes,
    functions::{self, Function},
    runtime,
};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufWriter, Write};

const UNKNOWN: &str = "Unknown Library";
const COLUMNS: &str = "LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\tUNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\tREAD_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE";

#[derive(Default)]
struct Metrics {
    id: Option<i16>,
    single: i64,
    paired: i64,
    secondary: i64,
    unmapped: i64,
    single_duplicates: i64,
    paired_duplicates: i64,
}

type Histogram = BTreeMap<i32, f64>;

#[derive(Default)]
pub(crate) struct Libraries {
    metrics: BTreeMap<String, Metrics>,
    next_id: i16,
    optical: BTreeMap<i16, i64>,
    sets: Histogram,
    optical_sets: Histogram,
    non_optical_sets: Histogram,
}

fn library(rec: &SAMRecord) -> Result<&str, SAMRecordError> {
    Ok(rec
        .getReadGroup()?
        .and_then(|rg| rg.getLibrary())
        .unwrap_or(UNKNOWN))
}

impl Libraries {
    pub fn new(header: &SAMFileHeader) -> Self {
        let mut result = Self::default();
        for rg in header.getReadGroups() {
            result
                .metrics
                .entry(rg.getLibrary().unwrap_or(UNKNOWN).to_owned())
                .or_default();
        }
        result
    }

    fn row(&mut self, name: &str) -> &mut Metrics {
        if !self.metrics.contains_key(name) {
            self.metrics.insert(name.to_owned(), Metrics::default());
        }
        self.metrics.get_mut(name).unwrap()
    }

    pub fn id(&mut self, rec: &SAMRecord) -> Result<i16, SAMRecordError> {
        let name = library(rec)?;
        if let Some(id) = self.row(name).id {
            return Ok(id);
        }
        self.next_id = self.next_id.wrapping_add(1);
        self.row(name).id = Some(self.next_id);
        Ok(self.next_id)
    }

    pub fn count_set(&mut self, library: i16, size: i32, optical: i32) {
        *self.sets.entry(size).or_default() += 1.;
        if size > optical {
            *self.non_optical_sets.entry(size - optical).or_default() += 1.;
        }
        if optical > 0 {
            *self.optical_sets.entry(optical + 1).or_default() += 1.;
            *self.optical.entry(library).or_default() += i64::from(optical);
        }
    }

    pub fn optical_count(&self) -> i64 {
        self.optical.values().sum()
    }

    pub fn record(&mut self, rec: &SAMRecord, duplicate: bool) -> Result<(), SAMRecordError> {
        let m = self.row(library(rec)?);
        if rec.getReadUnmappedFlag() {
            m.unmapped += 1;
        } else if rec.isSecondaryOrSupplementary() {
            m.secondary += 1;
        } else if !rec.getReadPairedFlag() || rec.getMateUnmappedFlag()? {
            m.single += 1;
            m.single_duplicates += i64::from(duplicate);
        } else {
            m.paired += 1;
            m.paired_duplicates += i64::from(duplicate);
        }
        Ok(())
    }

    pub fn write<T: Transport>(
        self,
        clp: &mut Clp<'_, T>,
        caps: &Caps,
        path: &str,
    ) -> Result<(), Fault> {
        let mut rows = vec![];
        let mut coverage = Histogram::new();
        // TreeMap<String, ...> uses UTF-16 order, independent of id assignment.
        let mut sorted: Vec<_> = self.metrics.iter().collect();
        sorted.sort_by(|a, b| a.0.encode_utf16().cmp(b.0.encode_utf16()));
        for (name, m) in sorted {
            let optical =
                m.id.and_then(|id| self.optical.get(&id).copied())
                    .unwrap_or(0);
            let pairs = m.paired / 2;
            let duplicates = m.paired_duplicates / 2;
            let unique = pairs - duplicates;
            let size = estimate(clp.ch, caps, pairs - optical, unique)?;
            let percent = if m.single + pairs == 0 {
                0.
            } else {
                (m.single_duplicates + 2 * duplicates) as f64 / (m.single + 2 * pairs) as f64
            };
            let fraction = decimal(clp.ch, percent)?;
            let estimate = match size {
                Some(n) => runtime::to_string(clp.ch, &Value::Long(n))?,
                None => JavaString::of(""),
            };
            rows.push(runtime::format(
                clp.ch,
                "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%s\t%s\n",
                &[
                    Value::Str(JavaString::of(name)),
                    Value::Long(m.single),
                    Value::Long(pairs),
                    Value::Long(m.secondary),
                    Value::Long(m.unmapped),
                    Value::Long(m.single_duplicates),
                    Value::Long(duplicates),
                    Value::Long(optical),
                    Value::Str(fraction),
                    Value::Str(estimate),
                ],
            )?);
            if self.metrics.len() == 1
                && let Some(n) = size
            {
                let x: Vec<_> = (1..=100)
                    .map(|i| -(f64::from(i) * pairs as f64) / n as f64)
                    .collect();
                for (i, exp) in (1..=100).zip(functions::math(clp.ch, caps, Function::Exp, &x)?) {
                    coverage.insert(i, n as f64 * (1. - exp) / unique as f64);
                }
            }
        }

        let mut out = BufWriter::new(create(clp.ch, path)?);
        for header in clp.default_headers() {
            writeln!(out, "## htsjdk.samtools.metrics.StringHeader\n# {header}")
                .map_err(write_error)?;
        }
        writeln!(out).map_err(write_error)?;
        if !rows.is_empty() {
            writeln!(
                out,
                "## METRICS CLASS\tpicard.sam.DuplicationMetrics\n{COLUMNS}"
            )
            .map_err(write_error)?;
            for row in rows {
                write!(out, "{row}").map_err(write_error)?;
            }
        }
        writeln!(out).map_err(write_error)?;
        let columns = [
            ("CoverageMult", &coverage),
            ("all_sets", &self.sets),
            ("optical_sets", &self.optical_sets),
            ("non_optical_sets", &self.non_optical_sets),
        ];
        if !self.sets.is_empty() || !coverage.is_empty() {
            let mut keys = BTreeSet::new();
            write!(
                out,
                "## HISTOGRAM\tjava.lang.Double\n{}",
                if coverage.is_empty() {
                    "set_size"
                } else {
                    "BIN"
                }
            )
            .map_err(write_error)?;
            for (label, bins) in columns {
                if !bins.is_empty() {
                    write!(out, "\t{label}").map_err(write_error)?;
                    keys.extend(bins.keys().copied());
                }
            }
            writeln!(out).map_err(write_error)?;
            let mut formatted = BTreeMap::new();
            for k in keys {
                let key = runtime::to_string(clp.ch, &Value::double(f64::from(k)))?;
                write!(out, "{key}").map_err(write_error)?;
                for (_, bins) in columns {
                    if !bins.is_empty() {
                        let v = *bins.get(&k).unwrap_or(&0.);
                        let text = match formatted.entry(v.to_bits()) {
                            std::collections::btree_map::Entry::Occupied(e) => e.into_mut(),
                            std::collections::btree_map::Entry::Vacant(e) => {
                                e.insert(decimal(clp.ch, v)?)
                            }
                        };
                        write!(out, "\t{text}").map_err(write_error)?;
                    }
                }
                writeln!(out).map_err(write_error)?;
            }
        }
        writeln!(out).map_err(write_error)?;
        out.flush().map_err(write_error)
    }
}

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

// Same HALF_DOWN adjustment as single_pass_sam_program::Metrics (private).
fn decimal<T: Transport>(ch: &mut Channel<T>, value: f64) -> Result<JavaString, Fault> {
    let number = if (value * 128.) % 2. == 1. {
        value.next_down()
    } else {
        value
    };
    runtime::decimal_format(ch, "0.######", number)
}

fn create<T: Transport>(ch: &mut Channel<T>, path: &str) -> Result<File, Fault> {
    match File::create(path) {
        Ok(file) => Ok(file),
        Err(err) => {
            let path = JavaString::of(path);
            match bytes::write_text(ch, bytes::Write::FileWriter, &path, &[]) {
                Err(Fault::Thrown(ioe))
                    if runtime::token_instanceof(ch, ioe.id, "java.io.IOException")? =>
                {
                    let mut msg = JavaString::of("Could not write metrics to file: ");
                    msg.0.extend(runtime::file_absolute_path(ch, &path)?.0);
                    Err(throwable(
                        ch,
                        "htsjdk.samtools.SAMException",
                        Some(&msg),
                        Some(&ioe),
                    ))
                }
                Err(other) => Err(other),
                Ok(()) => Err(Fault::Internal(format!("metrics open changed after {err}"))),
            }
        }
    }
}

fn write_error(e: std::io::Error) -> Fault {
    Fault::Internal(format!("writing open metrics file: {e}"))
}
