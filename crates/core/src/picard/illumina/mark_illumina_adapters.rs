//! Port of `picard/illumina/MarkIlluminaAdapters.java` (owner: T04).

use std::borrow::Cow;
use std::fs::File;
use std::io::{BufWriter, Write};

use ruhtsjdk::htsjdk::samtools::util::{Histogram, SequenceUtil};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMTagValue, SamReader, SortOrder};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::functions::{Container, Key, Order, Step};
use rupicard_spi::{bytes, runtime};

use crate::helpers::{hts_fastq as fq, hts_records as hts};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::{picard_exception, throwable};

const CLASS: &str = "picard.illumina.MarkIlluminaAdapters";
const THRESHOLD: &str = "PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN";

#[derive(Clone, Copy, Debug, Default)]
pub struct MarkIlluminaAdapters;

// IlluminaUtil.IlluminaAdapterPair in declaration order of the command's
// defaults, after AdapterMarker truncates to 30 bases. INDEXED and DUAL_INDEXED
// coincide at this length. All three use the same final 30 bases at the 5' end.
const THREE: [&[u8]; 2] = [
    b"AGATCGGAAGAGCACACGTCTGAACTCCAG",
    b"AGATCGGAAGAGCGGTTCAGCAGGAATGCC",
];
const FIVE: &str = "CTCTTTCCCTACACGACGCTCTTCCGATCT";

struct Marker {
    adapters: Vec<&'static [u8]>,
    five: String,
    threshold: usize,
    hits: Vec<usize>,
}

fn bases(rec: &SAMRecord) -> Cow<'_, [u8]> {
    let src = rec.getReadBases().unwrap_or_default();
    if rec.getReadNegativeStrandFlag() {
        let mut copy = src.to_vec();
        SequenceUtil::reverseComplementInPlace(&mut copy);
        Cow::Owned(copy)
    } else {
        Cow::Borrowed(src)
    }
}

// ClippingUtility.findIndexOfClipSequence at the two default error rates.
fn find(read: &[u8], adapter: &[u8], minimum: usize) -> Option<usize> {
    (0..=read.len().checked_sub(minimum)?).rev().find(|&start| {
        let length = (read.len() - start).min(adapter.len());
        let allowed = (length as f64 * 0.10) as usize;
        let mut differences = 0;
        for (&a, &b) in adapter.iter().zip(&read[start..]) {
            if !SequenceUtil::isNoCall(a) && !SequenceUtil::basesEqual(a, b) {
                differences += 1;
                if differences > allowed {
                    return false;
                }
            }
        }
        true
    })
}

fn mark<T: Transport>(
    ch: &mut Channel<T>,
    read: &mut SAMRecord,
    offset: Option<usize>,
) -> Result<(), Fault> {
    read.setAttribute(
        "XT",
        offset.map(|i| SAMTagValue::Integer((i as i32).wrapping_add(1))),
    )
    .map_err(|e| hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned)))
}

impl Marker {
    // Picard's reverse TreeMap overwrites a tie with the last key
    // visited in seenCounts. Only one adapter is kept on these routes.
    fn retained<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        adapter: &[u8],
    ) -> Result<bool, Fault> {
        if self.threshold == 0 {
            return Ok(true);
        }
        let id = usize::from(adapter == THREE[1]);
        self.hits.push(id);
        if self.hits.len() < self.threshold {
            return Ok(true);
        }

        // Picard 3.5.0 TruncatedAdapterPair.hashCode(), observed for
        // exactly THREE and FIVE with rust-tests/cmds/fastq/AdapterKeys.java.
        const HASH: [i32; 2] = [-1_612_455_250, -1_304_105_748];
        let mut counts = [0; 2];
        let steps: Vec<_> = self
            .hits
            .iter()
            .map(|&i| {
                counts[i] += 1;
                Step::Put(Key::Ticket {
                    id: i as i32,
                    hash: HASH[i],
                })
            })
            .collect();
        let caps = hts::order_caps(ch)?;
        let mut map = Order::new(Container::DefaultingMap);
        let answer = map.after(ch, &caps, &steps);
        map.release(ch)?;
        let winner = answer?
            .into_iter()
            .map(|i| self.hits[i as usize])
            .max_by_key(|&i| counts[i])
            .ok_or_else(|| Fault::Internal("empty adapter order".into()))?;
        self.adapters = vec![THREE[winner]];
        self.threshold = 0;
        // fixAlreadySeenReads only affects the current record or pair.
        // Prior records have already been written and counted synchronously.
        Ok(id == winner)
    }

    fn single<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        read: &mut SAMRecord,
    ) -> Result<(), Fault> {
        let hit = {
            let sequence = bases(read);
            self.adapters
                .iter()
                .find_map(|&a| find(&sequence, a, 12).map(|i| (a, i)))
        };
        if let Some((adapter, i)) = hit {
            mark(ch, read, Some(i))?;
            if !self.retained(ch, adapter)? {
                mark(ch, read, None)?;
            }
        }
        Ok(())
    }

    fn paired<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        first: &mut SAMRecord,
        second: &mut SAMRecord,
    ) -> Result<(), Fault> {
        let mut matched = None;
        // Accept a one-sided hit of twice the minimum length provisionally.
        // A later match at the same offset on both ends takes precedence.
        for &adapter in &self.adapters {
            let a = find(&bases(first), adapter, 6);
            let b = find(&bases(second), self.five.as_bytes(), 6);
            match (a, b) {
                (Some(i), Some(j)) if i == j => {
                    mark(ch, first, Some(i))?;
                    mark(ch, second, Some(i))?;
                    matched = Some(adapter);
                    break;
                }
                (Some(i), None) | (None, Some(i)) => {
                    let length = if a.is_some() {
                        first.getReadLength()
                    } else {
                        second.getReadLength()
                    };
                    if length.wrapping_sub(i as i32) >= 12 {
                        for read in [&mut *first, &mut *second] {
                            if read.getReadBases().unwrap_or_default().len() > i {
                                mark(ch, read, Some(i))?;
                            }
                        }
                        matched = Some(adapter);
                    }
                }
                _ => (),
            }
        }
        if let Some(adapter) = matched
            && !self.retained(ch, adapter)?
        {
            mark(ch, first, None)?;
            mark(ch, second, None)?;
        }
        Ok(())
    }
}

// The collector's Metrics helper is private to analysis. This one histogram
// has integral bins and counts, formatted in batches by the front JVM.
fn metrics<T: Transport>(
    clp: &mut Clp<'_, T>,
    path: &JavaString,
    hist: &Histogram<i32>,
) -> Result<(), Fault> {
    let file = match File::create(path.to_string_lossy()) {
        Ok(file) => file,
        Err(_) => match bytes::write_text(clp.ch, bytes::Write::FileWriter, path, &[]) {
            Err(Fault::Thrown(cause))
                if runtime::token_instanceof(clp.ch, cause.id, "java.io.IOException")? =>
            {
                let absolute = runtime::file_absolute_path(clp.ch, path)?;
                let text = JavaString::of(&format!("Could not write metrics to file: {absolute}"));
                let fault = throwable(
                    clp.ch,
                    "htsjdk.samtools.SAMException",
                    Some(&text),
                    Some(&cause),
                );
                runtime::token_release(clp.ch, cause.id)?;
                return Err(fault);
            }
            Err(e) => return Err(e),
            Ok(()) => {
                return Err(Fault::Internal(
                    "failed metrics create succeeded on retry".into(),
                ));
            }
        },
    };
    let mut out = BufWriter::new(file);
    let error = |e: std::io::Error| Fault::Internal(format!("writing open metrics file: {e}"));
    for header in clp.default_headers() {
        writeln!(out, "## htsjdk.samtools.metrics.StringHeader\n# {header}").map_err(error)?;
    }
    writeln!(out, "\n").map_err(error)?;
    if !hist.isEmpty() {
        writeln!(
            out,
            "## HISTOGRAM\tjava.lang.Integer\nclipped_bases\tread_count"
        )
        .map_err(error)?;
        let mut args = Vec::new();
        let mut bins = hist.values().peekable();
        while let Some(bin) = bins.next() {
            args.push(Value::Int(*bin.getId()));
            args.push(Value::Long(bin.getValue() as i64));
            if args.len() >= 512 || bins.peek().is_none() {
                let text = runtime::format(clp.ch, &"%d\t%d\n".repeat(args.len() / 2), &args)?;
                write!(out, "{text}").map_err(error)?;
                args.clear();
            }
        }
    }
    writeln!(out).map_err(error)?;
    out.flush().map_err(error)
}

impl<T: Transport> Program<T> for MarkIlluminaAdapters {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let input = hts::file(clp, CLASS, "INPUT")?;
        let path = JavaString::of(&hts::file(clp, CLASS, "METRICS")?);
        let output = match hts::field(clp, CLASS, "OUTPUT")? {
            Value::File(p) => Some(p.to_string()),
            Value::Null => None,
            _ => return Err(Fault::Internal("invalid OUTPUT".into())),
        };
        let mut marker = Marker {
            adapters: THREE.to_vec(),
            five: SequenceUtil::reverseComplement(FIVE),
            threshold: fq::number(clp, CLASS, THRESHOLD)?
                .ok_or_else(|| Fault::Internal("missing pruning threshold".into()))?
                as usize,
            hits: Vec::new(),
        };
        let ch = &mut *clp.ch;
        bytes::assert_file_is_writable(ch, &path)?;
        let mut reader = hts::pipeline_reader(ch, &input, &opts.validation_stringency)?;
        let order = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing header".into()))?
            .getSortOrder();
        let mut writer = if let Some(out) = &output {
            bytes::assert_file_is_writable(ch, &JavaString::of(out))?;
            let mut bam = hts::writer(ch, &reader, out, &opts)?;
            bam.begin_pipeline(&opts);
            Some(bam)
        } else {
            None
        };
        let mut hist = Histogram::<i32>::withLabels("clipped_bases", "read_count");
        let run = (|| {
            let mut progress = hts::Progress::new(ch)?;
            let mut iter = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
            while let Some(next) = iter.next() {
                let mut rec = next.map_err(|e| hts::read_error(ch, e))?;
                let mut other = if rec.getReadPairedFlag() {
                    iter.next()
                        .transpose()
                        .map_err(|e| hts::read_error(ch, e))?
                } else {
                    None
                };
                mark(ch, &mut rec, None)?;
                if rec.getReadPairedFlag() {
                    if order != SortOrder::queryname {
                        return Err(picard_exception(
                            ch,
                            &JavaString::of("Input file must be sorted by queryname"),
                        ));
                    }
                    let name = rec.getReadName().unwrap_or_default();
                    let Some(mate) = &mut other else {
                        return Err(picard_exception(
                            ch,
                            &JavaString::of(&format!("Missing mate pair for paired read: {name}")),
                        ));
                    };
                    mark(ch, mate, None)?;
                    let mate_name = mate.getReadName().unwrap_or_default();
                    if name != mate_name {
                        return Err(picard_exception(
                            ch,
                            &JavaString::of(&format!(
                                "Adjacent reads expected to be mate-pairs have different names: {name}, {mate_name}"
                            )),
                        ));
                    }
                    if rec
                        .getFirstOfPairFlag()
                        .map_err(|e| fq::record_error(ch, e))?
                        && mate
                            .getSecondOfPairFlag()
                            .map_err(|e| fq::record_error(ch, e))?
                    {
                        marker.paired(ch, &mut rec, mate)?;
                    } else if rec
                        .getSecondOfPairFlag()
                        .map_err(|e| fq::record_error(ch, e))?
                        && mate
                            .getFirstOfPairFlag()
                            .map_err(|e| fq::record_error(ch, e))?
                    {
                        marker.paired(ch, mate, &mut rec)?;
                    } else {
                        return Err(picard_exception(
                            ch,
                            &JavaString::of(&format!(
                                "Two reads with same name but not correctly marked as 1st/2nd of pair: {name}"
                            )),
                        ));
                    }
                } else {
                    marker.single(ch, &mut rec)?;
                }
                for read in std::iter::once(&mut rec).chain(other.as_mut()) {
                    if let (Some(out), Some(w)) = (&output, &mut writer) {
                        progress.sync_before_record(ch, w, out)?;
                    }
                    progress.record(ch, CLASS, "Read", read)?;
                    if let (Some(out), Some(w)) = (&output, &mut writer) {
                        w.add(ch, read, out)?;
                    }
                    if let Some(point) = read.getIntegerAttribute("XT").map_err(|e| {
                        hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
                    })? {
                        hist.increment(read.getReadLength().wrapping_sub(point).wrapping_add(1));
                    }
                }
            }
            Ok(())
        })();
        let run = match (&output, &mut writer) {
            (Some(out), Some(w)) => w
                .finish_pipeline(ch, out, run)
                .and_then(|()| w.close(ch, out)),
            _ => run,
        };
        if let Err(e) = run {
            if let Some(w) = writer {
                w.abandon(ch)?;
            }
            return Err(e);
        }
        metrics(clp, &path, &hist)?;
        let _ = reader.close();
        Ok(0)
    }
}
