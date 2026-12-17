//! Plain VCF adapters for commands which call clearOptions(), or multiplex
//! more than one stream. Keep encoding and QUAL batches in hts_vcf.
use crate::helpers::hts_records;
use crate::helpers::hts_vcf::{self, Output, unmapped};
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContext, vcf::VCFHeader};
use ruhtsjdk::htsjdk::{
    samtools::{SAMSequenceDictionary, SamReaderFactory},
    variant::vcf::{VCFHeaderLine, VCFHeaderLineError, VCFUtils},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::io;

/// VariantContextWriterBuilder.build uses Files.newOutputStream. The
/// BufferedWriter service reaches that same open (observed on denied paths).
/// Only request it after a failed create. Never reopen a successful output.
pub(crate) fn output<'a, T: Transport>(
    ch: &mut Channel<T>,
    path: &'a JavaString,
) -> Result<Output<'a>, Fault> {
    hts_vcf::output(path).map_err(|original| {
        match bytes::write_text(ch, bytes::Write::BufferedWriter, path, &[]) {
            Err(Fault::Thrown(cause)) => {
                let msg = JavaString::of(&format!("File not found: {}", path.to_string_lossy()));
                throwable(
                    ch,
                    "htsjdk.samtools.util.RuntimeIOException",
                    Some(&msg),
                    Some(&cause),
                )
            }
            Err(f) => f,
            Ok(()) => original,
        }
    })
}

// VCFEncoder checks FILTER before INFO, and skips lazy genotype text.
// If more than one key is missing we cannot select the first without
// the original JVM collection. Never use the Rust map's iteration order.
pub(crate) fn missing(
    vc: &VariantContext,
    header: &VCFHeader,
) -> Result<Option<JavaString>, Fault> {
    let mut filters = vc.getFilters().iter().filter(|f| !header.hasFilterLine(f));
    let mut info = vc.getAttributes().keys().filter(|f| !header.hasInfoLine(f));
    let (field, key, ambiguous) = if let Some(f) = filters.next() {
        ("FILTER", f.clone(), filters.next().is_some())
    } else if let Some(f) = info.next() {
        ("INFO", f.clone(), info.next().is_some())
    } else if !vc.getGenotypes().isLazyWithData() {
        let Some(f) = vc
            .calcVCFGenotypeKeys(header)
            .map_err(unmapped)?
            .into_iter()
            .find(|f| !header.hasFormatLine(f))
        else {
            return Ok(None);
        };
        ("FORMAT", f, false)
    } else {
        return Ok(None);
    };
    if ambiguous {
        return Err(Fault::Internal(format!(
            "JVM order needed for missing {field} keys"
        )));
    }
    Ok(Some(JavaString::of(&format!(
        "Key {key} found in VariantContext field {field} at {}:{} but this key isn't defined in the VCFHeader.  We require all VCFs to have complete VCF headers by default.",
        vc.getContig(),
        vc.getStart()
    ))))
}

pub(crate) fn records<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    it: &mut dyn Iterator<Item = io::Result<VariantContext>>,
    header: &VCFHeader,
    out: &mut Output<'_>,
    progress: Option<hts_vcf::Progress>,
) -> Result<(), Fault> {
    let mut error = None;
    let mut checked = it.map_while(|row| {
        if let Ok(vc) = &row {
            match missing(vc, header) {
                Ok(None) => (),
                e => {
                    error = Some(e);
                    return None;
                }
            }
        }
        Some(row)
    });
    hts_vcf::records(ch, input, &mut checked, header, out, progress, Ok)?;
    match error.transpose()?.flatten() {
        Some(s) => Err(throwable(
            ch,
            "java.lang.IllegalStateException",
            Some(&s),
            None,
        )),
        None => Ok(()),
    }
}

/// AbstractProgressLogger when the count includes records skipped by a
/// writer, or spans multiple writers. The JVM supplies time and formatting.
pub(crate) struct Progress {
    start: i64,
    last: Option<i64>,
    count: i64,
    frequency: i64,
    class: &'static str,
    verb: &'static str,
}
impl Progress {
    pub(crate) fn new<T: Transport>(
        ch: &mut Channel<T>,
        class: &'static str,
        frequency: i64,
        verb: &'static str,
    ) -> Result<Self, Fault> {
        Ok(Self {
            start: runtime::now(ch)?.0,
            last: None,
            count: 0,
            frequency,
            class,
            verb,
        })
    }
    pub(crate) fn remaining(&self) -> usize {
        (self.frequency - self.count % self.frequency) as usize
    }
    pub(crate) fn advance<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        n: usize,
        chrom: &str,
        pos: i32,
    ) -> Result<(), Fault> {
        debug_assert!(n <= self.remaining());
        self.count = self.count.wrapping_add(n as i64);
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        if self.count % self.frequency != 0 {
            return Ok(());
        }
        let now = runtime::now(ch)?.0;
        let s = now.wrapping_sub(self.start) / 1000;
        let period = now.wrapping_sub(self.last.replace(now).unwrap_or(now)) / 1000;
        let line = runtime::format(
            ch,
            "%s %,13d records.  Elapsed time: %02d:%02d:%02ds.  Time for last %,d: %,4ds.  Last read position: %s:%,d",
            &[
                Value::Str(JavaString::of(self.verb)),
                Value::Long(self.count),
                Value::Long(s / 3600),
                Value::Long(s / 60 % 60),
                Value::Long(s % 60),
                Value::Long(self.frequency),
                Value::Long(period),
                Value::Str(JavaString::of(chrom)),
                Value::Int(pos),
            ],
        )?;
        runtime::log(
            ch,
            self.class,
            runtime::Level::Info,
            None,
            &[Value::Str(line)],
        )?;
        ch.flush()
    }
}

pub(crate) fn inputs<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
) -> Result<Vec<JavaString>, Fault> {
    let Value::List(values) = hts_records::field(clp, class, "INPUT")? else {
        return Err(Fault::Internal("missing INPUT".into()));
    };
    values
        .into_iter()
        .map(|v| match v {
            Value::HtsPath { raw, .. } => PicardHtsPath::new(raw).to_file(clp.ch),
            Value::File(path) => Ok(path),
            _ => Err(Fault::Internal("bad INPUT path".into())),
        })
        .collect()
}

/// Optional SAM header dictionary. Only .dict paths pass these rules.
pub(crate) fn dictionary<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
) -> Result<Option<SAMSequenceDictionary>, Fault> {
    let path = match hts_records::field(clp, class, "SEQUENCE_DICTIONARY")? {
        Value::Null => return Ok(None),
        Value::HtsPath { raw, .. } => PicardHtsPath::new(raw).to_file(clp.ch)?,
        Value::File(path) => path,
        _ => return Err(Fault::Internal("bad SEQUENCE_DICTIONARY".into())),
    };
    let h = SamReaderFactory::makeDefault()
        .getFileHeaderPath(path.to_string_lossy())
        .map_err(unmapped)?;
    Ok(Some(h.getSequenceDictionary().clone()))
}

pub(crate) fn comments<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<Vec<VCFHeaderLine>, Fault> {
    let Value::List(values) = hts_records::field(clp, class, "COMMENT")? else {
        return Err(Fault::Internal("missing COMMENT".into()));
    };
    values
        .into_iter()
        .map(|v| match v {
            Value::Str(s) => VCFHeaderLine::new(key, s.to_string_lossy()).map_err(unmapped),
            _ => Err(Fault::Internal("bad COMMENT".into())),
        })
        .collect()
}

pub(crate) fn header_error<T: Transport>(ch: &mut Channel<T>, e: VCFHeaderLineError) -> Fault {
    hts_records::exception(ch, e.className(), Some(e.getMessage()))
}

/// Merge declarations in input order, keeping Picard’s selected samples.
pub(crate) fn merged<T: Transport>(
    ch: &mut Channel<T>,
    headers: &mut [VCFHeader],
    samples: Vec<String>,
) -> Result<VCFHeader, Fault> {
    let meta = VCFUtils::smartMergeHeaders(headers, false)
        .map_err(|e| hts_records::exception(ch, e.className(), Some(e.getMessage())))?;
    VCFHeader::fromMetaDataAndSamples(meta, samples).map_err(|e| header_error(ch, e))
}
