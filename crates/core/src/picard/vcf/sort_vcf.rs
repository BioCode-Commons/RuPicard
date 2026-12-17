//! Port of `picard/vcf/SortVcf.java` (owner: T05).

use crate::helpers::hts_pipeline2::{Codec as SpillCodec, VcfSpill, spill};
use crate::helpers::{
    hts_records::{common, exception},
    hts_vcf::{self, read_error, unmapped},
    hts_vcf2::{self, Progress, header_error},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use ruhtsjdk::htsjdk::{
    samtools::util::{SortingCollection, SortingCollectionCodec, SortingError},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFHeader, VCFRecordCodec},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::runtime;
use std::{
    cell::RefCell,
    io::{self, Read, Write},
    sync::Arc,
};

const CLASS: &str = "picard.vcf.SortVcf";
const ARG: &str = "java.lang.IllegalArgumentException";

#[derive(Clone)]
struct Row {
    vc: VariantContext,
    qual: Option<String>,
}

// SortingCollection spills headerless VCF. Keep VCFRecordCodec's 4.2
// decoder. Supply JVM QUAL text to the spill *before* it is parsed again.
#[derive(Clone)]
struct Spill {
    codec: VcfSpill,
    header: Arc<VCFHeader>,
    strict: bool,
}
#[derive(Debug)]
struct Missing(String);
impl std::fmt::Display for Missing {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for Missing {}

impl SortingCollectionCodec<Row> for Spill {
    fn encode(&mut self, row: &Row, stream: &mut dyn Write) -> io::Result<()> {
        if self.strict
            && let Some(msg) = hts_vcf2::missing(&row.vc, &self.header)
                .map_err(|f| io::Error::other(format!("{f:?}")))?
        {
            return Err(io::Error::other(Missing(msg.to_string_lossy())));
        }
        let Some(q) = &row.qual else {
            return self.codec.encode(&row.vc, stream);
        };
        let mut buf = Vec::new();
        self.codec.encode(&row.vc, &mut buf)?;
        let mut tabs = buf
            .iter()
            .enumerate()
            .filter_map(|(i, b)| (*b == b'\t').then_some(i));
        let (Some(left), Some(right)) = (tabs.nth(4), tabs.next()) else {
            return Err(io::Error::other("missing spill QUAL"));
        };
        stream.write_all(&buf[..=left])?;
        stream.write_all(q.as_bytes())?;
        stream.write_all(&buf[right..])
    }
    fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<Row>> {
        Ok(self.codec.decode(stream)?.map(|vc| Row { vc, qual: None }))
    }
}

fn sorting_error<T: Transport>(ch: &mut Channel<T>, e: SortingError) -> Fault {
    if let SortingError::RuntimeIOException(ref io) = e
        && let Some(missing) = io.get_ref().and_then(|e| e.downcast_ref::<Missing>())
    {
        return exception(
            ch,
            "java.lang.IllegalStateException",
            Some(missing.0.clone()),
        );
    }
    spill(ch, &e, SpillCodec::Vcf).unwrap_or_else(|| unmapped(e))
}

fn prepare<T: Transport>(
    ch: &mut Channel<T>,
    batch: Vec<VariantContext>,
) -> Result<Vec<Row>, Fault> {
    let args: Vec<_> = batch
        .iter()
        .filter(|v| v.hasLog10PError())
        .map(|v| Value::Double(v.getPhredScaledQual().to_bits()))
        .collect();
    let formatted = if args.is_empty() {
        String::new()
    } else {
        runtime::format_us(ch, &"%.2f\t".repeat(args.len()), &args)?.to_string_lossy()
    };
    let mut fields = formatted.split_terminator('\t');
    batch
        .into_iter()
        .map(|vc| {
            let qual = if vc.hasLog10PError() {
                let q = fields
                    .next()
                    .ok_or_else(|| Fault::Internal("short QUAL batch".into()))?;
                Some(q.strip_suffix(".00").unwrap_or(q).to_owned())
            } else {
                None
            };
            Ok(Row { vc, qual })
        })
        .collect()
}

#[derive(Default)]
pub struct SortVcf;
impl<T: Transport> Program<T> for SortVcf {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let inputs = hts_vcf2::inputs(clp, CLASS)?;
        let output = hts_vcf::file(clp, CLASS, "OUTPUT")?;
        let args = common(clp)?;
        let limit = args
            .max_records_in_ram
            .ok_or_else(|| Fault::Internal("missing MAX_RECORDS_IN_RAM".into()))?;
        let mut dict = hts_vcf2::dictionary(clp, CLASS)?;
        let mut readers = Vec::new();
        let mut headers = Vec::new();
        let mut samples = Vec::new();
        for path in &inputs {
            let reader = hts_vcf::Variants::open(clp.ch, path)?;
            let mut header = reader.header().clone();
            if let Some(d) = header
                .getSequenceDictionary()
                .map_err(unmapped)?
                .filter(|d| !d.isEmpty())
            {
                if let Some(ref existing) = dict {
                    existing.assertSameDictionary(&d).map_err(unmapped)?;
                } else {
                    dict = Some(d);
                }
            } else if let Some(ref d) = dict {
                header.setSequenceDictionary(d).map_err(unmapped)?;
            } else {
                let name = runtime::file_absolute_path(clp.ch, path)?.to_string_lossy();
                let msg = format!(
                    "Sequence dictionary was missing or empty for the VCF: {name} Please add a sequence dictionary to this VCF or specify SEQUENCE_DICTIONARY."
                );
                return Err(exception(clp.ch, ARG, Some(msg)));
            }
            let names = header.getSampleNamesInOrder().unwrap_or_default();
            if samples.is_empty() {
                samples.extend_from_slice(names);
            } else if samples != names {
                let name = runtime::file_absolute_path(clp.ch, path)?.to_string_lossy();
                return Err(exception(
                    clp.ch,
                    ARG,
                    Some(format!(
                        "Input file {name} has sample names that don't match the other files."
                    )),
                ));
            }
            readers.push(reader);
            headers.push(header);
        }
        let header = Arc::new(hts_vcf2::merged(clp.ch, &mut headers, samples)?);
        let mut read = Progress::new(clp.ch, CLASS, 25000, "read")?;
        let codec = Spill {
            codec: VcfSpill::new(
                VCFRecordCodec::withMissingFields(header.clone(), true).map_err(unmapped)?,
            ),
            header: header.clone(),
            strict: args.validation_stringency == "STRICT",
        };
        let order = header
            .getVCFRecordComparator()
            .map_err(|e| header_error(clp.ch, e))?;
        // SortingCollection accepts an infallible comparator. Capture a
        // comparison failure at the call which actually sorts or merges.
        let failed = RefCell::new(None);
        let compare = |a: &Row, b: &Row| {
            order.compare(&a.vc, &b.vc).unwrap_or_else(|e| {
                failed.replace(Some(e));
                0
            })
        };
        let check = |ch: &mut Channel<T>| match failed.take() {
            Some(e) => Err(header_error(ch, e)),
            None => Ok(()),
        };
        let dirs = clp.tmp_dir.iter().map(JavaString::to_string_lossy);
        let mut sorter = SortingCollection::newInstanceFromPaths(codec, compare, limit, dirs)
            .map_err(unmapped)?;
        for (i, (path, reader)) in inputs.iter().zip(&mut readers).enumerate() {
            let msg = JavaString::of(&format!("Reading entries from input file {}", i + 1));
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Info,
                None,
                &[Value::Str(msg)],
            )?;
            clp.ch.flush()?;
            let mut it = reader.iterator().map_err(|e| read_error(clp.ch, path, e))?;
            loop {
                let mut batch = Vec::new();
                let mut error = None;
                for row in it.by_ref().take(512) {
                    match row {
                        Ok(v) => batch.push(v),
                        Err(e) => {
                            error = Some(e);
                            break;
                        }
                    }
                }
                let n = batch.len();
                for row in prepare(clp.ch, batch)? {
                    let chrom = row.vc.getContig().to_owned();
                    let pos = row.vc.getStart();
                    let result = sorter.add(row);
                    check(clp.ch)?;
                    result.map_err(|e| sorting_error(clp.ch, e))?;
                    read.advance(clp.ch, 1, &chrom, pos)?;
                }
                if let Some(e) = error {
                    return Err(read_error(clp.ch, path, e));
                }
                if n < 512 {
                    break;
                }
            }
            drop(it);
            reader.close().map_err(|e| read_error(clp.ch, path, e))?;
        }
        let mut wrote = Progress::new(clp.ch, CLASS, 25000, "wrote")?;
        let dict = header.getSequenceDictionary().map_err(unmapped)?;
        let mut out = crate::helpers::hts_vcfindex::writer(clp.ch, &output, &args, dict)?;
        let result = (|| {
            out.header(clp.ch, &header)?;
            let iter = sorter.iterator();
            check(clp.ch)?;
            let mut iter = iter.map_err(|e| sorting_error(clp.ch, e))?;
            loop {
                let mut batch = Vec::new();
                let mut error = None;
                for row in iter.by_ref().take(wrote.remaining().min(512)) {
                    if let Err(e) = check(clp.ch) {
                        error = Some(e);
                        break;
                    }
                    match row {
                        Ok(r) => batch.push(r.vc),
                        Err(e) => {
                            error = Some(sorting_error(clp.ch, e));
                            break;
                        }
                    }
                }
                if let Some(last) = batch.last() {
                    let n = batch.len();
                    let chrom = last.getContig().to_owned();
                    let pos = last.getStart();
                    hts_vcf2::records(
                        clp.ch,
                        &inputs[0],
                        &mut batch.into_iter().map(Ok),
                        &header,
                        &mut out,
                        None,
                    )?;
                    wrote.advance(clp.ch, n, &chrom, pos)?;
                } else if error.is_none() {
                    break;
                }
                if let Some(e) = error {
                    return Err(e);
                }
            }
            Ok(())
        })();
        out.finish(clp.ch, result)?;
        Ok(0)
    }
}
