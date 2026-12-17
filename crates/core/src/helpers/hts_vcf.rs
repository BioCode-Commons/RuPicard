//! Shared adapters for plain, unindexed VCF. Record coding and header
//! ordering are RuHTSJDK's. The JVM formats QUAL in bounded groups.
use crate::picard::cmdline::command_line_program::Clp;
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::{
    tribble::TribbleException,
    variant::{
        variantcontext::{
            VariantContext,
            writer::{VCFWriter, VariantContextWriter},
        },
        vcf::{VCFCodecError, VCFHeader},
    },
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::runtime;
use std::error::Error;
use std::fs::File;
use std::io::{self, BufWriter, Write};

pub(crate) fn file<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    field: &str,
) -> Result<JavaString, Fault> {
    match arguments::field_get(clp.ch, Target::Object(clp.carrier), class, field)? {
        Value::File(path) => Ok(path),
        v => Err(Fault::Internal(format!("{field} is {v:?}"))),
    }
}

// The whole-file Tribble iterator sets the input source on a codec exception.
// The library can instead carry it inside an I/O error from advancing the cursor.
pub(crate) fn read_error<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    error: io::Error,
) -> Fault {
    const TRIBBLE: &str = "htsjdk.tribble.TribbleException";
    let mut cause: Option<&dyn Error> = error.get_ref().map(|e| e as &dyn Error);
    while let Some(e) = cause {
        if let Some(codec) = e.downcast_ref::<VCFCodecError>()
            && codec.className() == TRIBBLE
            && let Some(message) = codec.getMessage()
        {
            let uri = match runtime::hts_path_uri_string(ch, input) {
                Ok(Some(s)) => s,
                Ok(None) => return Fault::Internal("missing input URI".into()),
                Err(f) => return f,
            };
            let mut text = JavaString::of(&format!("{message}, for input source: "));
            text.0.extend(uri.0);
            return throwable(ch, TRIBBLE, Some(&text), None);
        }
        if let Some(t) = e.downcast_ref::<TribbleException>()
            && t.getClassName() == TRIBBLE
            && t.getCause().is_none()
        {
            return throwable(ch, TRIBBLE, Some(&JavaString::of(&t.getMessage())), None);
        }
        cause = match e.downcast_ref::<io::Error>().and_then(io::Error::get_ref) {
            Some(inner) => Some(inner),
            None => e.source(),
        };
    }
    Fault::Internal(format!("unmapped VCF read error: {error:?}"))
}

pub(crate) fn unmapped(e: impl std::fmt::Display) -> Fault {
    Fault::Internal(format!("unmapped VCF error: {e}"))
}

// AbstractProgressLogger.record(String, int). No read name is recorded.
pub(crate) struct Progress {
    class: &'static str,
    frequency: i64,
    count: i64,
    start: i64,
    last: Option<i64>,
}

impl Progress {
    pub(crate) fn new<T: Transport>(
        ch: &mut Channel<T>,
        class: &'static str,
        frequency: i64,
    ) -> Result<Self, Fault> {
        Ok(Self {
            class,
            frequency,
            count: 0,
            start: runtime::now(ch)?.0,
            last: None,
        })
    }

    fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        chrom: &str,
        pos: i32,
    ) -> Result<(), Fault> {
        self.count = self.count.wrapping_add(1);
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        if self.count % self.frequency != 0 {
            return Ok(());
        }
        let now = runtime::now(ch)?.0;
        let seconds = now.wrapping_sub(self.start) / 1000;
        let period = now.wrapping_sub(self.last.replace(now).unwrap_or(now)) / 1000;
        let line = runtime::format(
            ch,
            "Processed %,13d records.  Elapsed time: %02d:%02d:%02ds.  Time for last %,d: %,4ds.  Last read position: %s:%,d",
            &[
                Value::Long(self.count),
                Value::Long(seconds / 3600),
                Value::Long(seconds / 60 % 60),
                Value::Long(seconds % 60),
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

// Plain text VCF keeps INFO and extended FORMAT values as text (HTSJDK
// AbstractVCFCodec). For QUAL use VCFEncoder.java's %.2f and trim only .00.
// Routes exclude locales with a different decimal separator.
fn emit<T: Transport>(
    ch: &mut Channel<T>,
    out: &mut Output<'_>,
    buf: &[u8],
    rows: &[(usize, Option<f64>, String, i32)],
    progress: &mut Option<Progress>,
) -> Result<(), Fault> {
    let args: Vec<_> = rows
        .iter()
        .filter_map(|r| r.1.map(|x| Value::Double(x.to_bits())))
        .collect();
    let qualities = if args.is_empty() {
        String::new()
    } else {
        runtime::format(ch, &"%.2f\t".repeat(args.len()), &args)?.to_string_lossy()
    };
    let mut fields = qualities.split_terminator('\t');
    let mut start = 0;
    let mut line = Vec::new();
    for (end, qual, chrom, pos) in rows {
        let raw = &buf[start..*end];
        start = *end;
        let bytes = if qual.is_some() {
            let text = fields
                .next()
                .ok_or_else(|| Fault::Internal("short QUAL batch".into()))?;
            let mut tabs = raw
                .iter()
                .enumerate()
                .filter_map(|(i, b)| (*b == b'\t').then_some(i));
            let (Some(left), Some(right)) = (tabs.nth(4), tabs.next()) else {
                return Err(Fault::Internal("missing QUAL field".into()));
            };
            line.clear();
            line.extend_from_slice(&raw[..=left]);
            line.extend_from_slice(text.strip_suffix(".00").unwrap_or(text).as_bytes());
            line.extend_from_slice(&raw[right..]);
            &line
        } else {
            raw
        };
        out.file
            .write_all(bytes)
            .map_err(|e| output_error(ch, out.path, "Unable to write the VCF object to ", e))?;
        if let Some(p) = progress {
            p.record(ch, chrom, *pos)?;
        }
    }
    Ok(())
}

/// A record at a time into RuHTSJDK's in-memory writer, then a batch of
/// formatted qualities. On an error return every successful preceding row
/// to the output buffer before raising the error.
pub(crate) fn records<T: Transport>(
    ch: &mut Channel<T>,
    input: &JavaString,
    it: &mut dyn Iterator<Item = io::Result<VariantContext>>,
    header: &VCFHeader,
    out: &mut Output<'_>,
    mut progress: Option<Progress>,
    mut transform: impl FnMut(VariantContext) -> Result<VariantContext, Fault>,
) -> Result<(), Fault> {
    let mut buf = Vec::new();
    let mut rows = Vec::new();
    loop {
        buf.clear();
        rows.clear();
        let mut writer =
            VCFWriter::new(None, &mut buf, None, false, false, true, false).map_err(unmapped)?;
        writer.setHeader(header).map_err(unmapped)?;
        let result = (|| {
            while rows.len() < 512 && writer.getPosition() < 1024 * 1024 {
                let Some(row) = it.next() else {
                    return Ok(true);
                };
                let vc = transform(row.map_err(|e| read_error(ch, input, e))?)?;
                let q = vc.hasLog10PError().then(|| vc.getPhredScaledQual());
                let pos = vc.getStart();
                let chrom = vc.getContig().to_owned();
                writer.add(vc).map_err(unmapped)?;
                rows.push((writer.getPosition() as usize, q, chrom, pos));
            }
            Ok::<_, Fault>(false)
        })();
        drop(writer);
        emit(ch, out, &buf, &rows, &mut progress)?;
        if result? {
            break;
        }
    }
    Ok(())
}

pub(crate) fn write_header(out: &mut Output<'_>, header: &VCFHeader) -> Result<(), Fault> {
    let mut writer =
        VCFWriter::new(None, &mut out.file, None, false, false, true, false).map_err(unmapped)?;
    writer.writeHeader(header).map_err(unmapped)
}

/// VariantContextWriterBuilder defaults to Defaults.BUFFER_SIZE. A command
/// which exits before writer.close() must discard the unflushed tail.
pub(crate) struct Output<'a> {
    path: &'a JavaString,
    file: BufWriter<File>,
}

pub(crate) fn output(path: &JavaString) -> Result<Output<'_>, Fault> {
    let f = File::create(path.to_string_lossy()).map_err(unmapped)?;
    Ok(Output {
        path,
        file: BufWriter::with_capacity(128 * 1024, f),
    })
}

impl Output<'_> {
    pub(crate) fn finish<T: Transport>(
        mut self,
        ch: &mut Channel<T>,
        result: Result<(), Fault>,
    ) -> Result<(), Fault> {
        let result = result.and_then(|()| {
            self.file
                .flush()
                .map_err(|e| output_error(ch, self.path, "Unable to close index for ", e))
        });
        let _ = self.file.into_parts();
        result
    }
}

fn output_error<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    prefix: &str,
    error: io::Error,
) -> Fault {
    if error.kind() != io::ErrorKind::FileTooLarge {
        return unmapped(error);
    }
    let uri = match runtime::hts_path_uri_string(ch, path) {
        Ok(Some(s)) => s,
        Ok(None) => return Fault::Internal("missing output URI".into()),
        Err(f) => return f,
    };
    let mut message = JavaString::of(prefix);
    message.0.extend(uri.0);
    let cause = throwable(
        ch,
        "java.io.IOException",
        Some(&JavaString::of("File too large")),
        None,
    );
    match cause {
        Fault::Thrown(t) => throwable(
            ch,
            "htsjdk.samtools.util.RuntimeIOException",
            Some(&message),
            Some(&t),
        ),
        other => other,
    }
}
