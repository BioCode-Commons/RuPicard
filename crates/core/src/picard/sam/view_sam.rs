//! Port of `picard/sam/ViewSam.java` (owner: T01).
use crate::helpers::{hts_records as hts, hts_records2 as bam};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMTagValue, SAMTextHeaderCodec, SamInputResource, SamReader, SamReaderFactory,
    ValidationStringency, util::AsciiWriter,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;
use std::cell::Cell;
use std::io::{self, Write};

const CLASS: &str = "picard.sam.ViewSam";

#[derive(Default)]
pub struct ViewSam;

// Picard only flushes the writer on success. RuHTSJDK's AsciiWriter also
// drains on drop, so discard that last partial buffer on a read exception.
#[derive(Default)]
struct Output {
    discard: Cell<bool>,
}

impl Write for &Output {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if !self.discard.get() {
            // A full AsciiWriter block can end in the middle of a line.
            // Commit that suffix even if the next record throws.
            let mut out = io::stdout().lock();
            out.write_all(bytes)?;
            out.flush()?;
        }
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        io::stdout().flush()
    }
}

// Keep the library's SAM field order and non-floating fields. Fill the
// gaps for f and B:f from boxed Float values in the number text service.
#[derive(Default)]
struct Batch {
    text: String,
    gaps: Vec<usize>,
    values: Vec<Value>,
    records: usize,
}

impl Batch {
    fn float(&mut self, f: f32) {
        self.gaps.push(self.text.len());
        self.values.push(Value::Float(f.to_bits()));
    }

    fn push<T: Transport>(&mut self, ch: &mut Channel<T>, rec: &SAMRecord) -> Result<(), Fault> {
        let line = rec.getSAMString().map_err(|e| bam::record_error(ch, e))?;
        for (index, field) in line.split('\t').enumerate() {
            if index != 0 {
                self.text.push('\t');
            }
            if index >= 11
                && field
                    .get(2..)
                    .is_some_and(|f| f.starts_with(":f:") || f.starts_with(":B:f,"))
            {
                let tag = &field[..2];
                let value = rec.getAttribute(tag).map_err(|e| {
                    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
                })?;
                match value {
                    Some(SAMTagValue::Float(f)) => {
                        self.text.push_str(&field[..5]);
                        self.float(*f);
                    }
                    Some(SAMTagValue::FloatArray(fs)) => {
                        self.text.push_str(&field[..6]);
                        for f in fs.toVec() {
                            self.text.push(',');
                            self.float(f);
                        }
                    }
                    _ => return Err(Fault::Internal("inconsistent float tag".into())),
                }
            } else {
                self.text.push_str(field);
            }
        }
        if !line.ends_with('\n') {
            self.text.push('\n');
        }
        self.records += 1;
        Ok(())
    }

    fn send<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        writer: &mut AsciiWriter<&Output>,
    ) -> Result<bool, Fault> {
        let mut gaps = self.gaps.iter();
        let mut start = 0;
        for chunk in self.values.chunks(4096) {
            let floats = runtime::format(ch, &"%s\n".repeat(chunk.len()), chunk)?.to_string_lossy();
            if floats.lines().count() != chunk.len() {
                return Err(Fault::Internal("incomplete float text batch".into()));
            }
            for (value, &end) in floats.lines().zip(&mut gaps) {
                if writer.writeString(&self.text[start..end]).is_err()
                    || writer.writeString(value).is_err()
                {
                    return Ok(false);
                }
                start = end;
            }
        }
        let ok = writer.writeString(&self.text[start..]).is_ok();
        self.text.clear();
        self.gaps.clear();
        self.values.clear();
        self.records = 0;
        Ok(ok)
    }
}

fn selected<T: Transport>(
    clp: &mut Clp<'_, T>,
    key: &str,
    negative: &str,
) -> Result<Option<bool>, Fault> {
    let Value::Enum { name, .. } = hts::field(clp, CLASS, key)? else {
        return Err(Fault::Internal(format!("missing {key}")));
    };
    let name = name.to_string_lossy();
    Ok((name != "All").then_some(name == negative))
}

impl<T: Transport> Program<T> for ViewSam {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        if bam::flag(clp, CLASS, "HEADER_ONLY")? && bam::flag(clp, CLASS, "RECORDS_ONLY")? {
            return Ok(Some(vec![Some(JavaString::of(
                "Cannot specify both HEADER_ONLY=true and RECORDS_ONLY=true.",
            ))]));
        }
        Ok(None)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let Value::Str(input) = hts::field(clp, CLASS, "INPUT")? else {
            return Err(Fault::Internal("missing INPUT".into()));
        };
        let header_only = bam::flag(clp, CLASS, "HEADER_ONLY")?;
        let records_only = bam::flag(clp, CLASS, "RECORDS_ONLY")?;
        let unmapped = selected(clp, "ALIGNMENT_STATUS", "Unaligned")?;
        let failed = selected(clp, "PF_STATUS", "NonPF")?;
        let ch = &mut *clp.ch;
        let mut reader = SamReaderFactory::makeDefault()
            .setValidationStringency(
                ValidationStringency::valueOf(&opts.validation_stringency)
                    .map_err(Fault::Internal)?,
            )
            .openResource(SamInputResource::of(&input.to_string_lossy()))
            .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
        let header = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
        let mut iter = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
        let out = Output::default();
        let mut writer = AsciiWriter::new(&out);
        if !records_only {
            // HTSJDK 5's deprecated getTextHeader always returns null.
            let mut text = Vec::new();
            SAMTextHeaderCodec::new()
                .encodeWithVersion(&mut text, &header, true)
                .map_err(|e| Fault::Internal(e.to_string()))?;
            let text = String::from_utf8(text).map_err(|e| Fault::Internal(e.to_string()))?;
            if writer
                .writeString(&text)
                .and_then(|_| writer.flush())
                .is_err()
            {
                out.discard.set(true);
                return Ok(1);
            }
        }
        if !header_only {
            let limit = caps(runtime::memory(ch)?.max)?;
            let mut batch = Batch::default();
            for item in iter.by_ref() {
                let rec = match item {
                    Ok(rec) => rec,
                    Err(e) => {
                        batch.send(ch, &mut writer)?;
                        out.discard.set(true);
                        return Err(hts::read_error(ch, e));
                    }
                };
                if unmapped.is_some_and(|x| x != rec.getReadUnmappedFlag())
                    || failed.is_some_and(|x| x != rec.getReadFailsVendorQualityCheckFlag())
                {
                    continue;
                }
                if let Err(e) = batch.push(ch, &rec) {
                    batch.send(ch, &mut writer)?;
                    out.discard.set(true);
                    return Err(e);
                }
                if (batch.records >= limit.records as usize
                    || batch.text.len() >= limit.bytes as usize
                    || batch.values.len() >= 4096)
                    && !batch.send(ch, &mut writer)?
                {
                    out.discard.set(true);
                    return Ok(1);
                }
            }
            if !batch.send(ch, &mut writer)? {
                out.discard.set(true);
                return Ok(1);
            }
        }
        if writer.flush().is_err() {
            out.discard.set(true);
            return Ok(1);
        }
        iter.close();
        Ok(0)
    }
}
