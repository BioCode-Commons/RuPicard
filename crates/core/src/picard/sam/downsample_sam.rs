//! Port of `picard/sam/DownsampleSam.java` (owner: T03).
use crate::helpers::{hts_records as hts, hts_records3 as records, hts_sort::info};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use ruhtsjdk::htsjdk::samtools::{
    SamInputResource, SamReader, SamReaderFactory, ValidationStringency,
};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::collections::BTreeSet;

const CLASS: &str = "picard.sam.DownsampleSam";

#[derive(Default)]
pub struct DownsampleSam;

fn path<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<JavaString, Fault> {
    let Value::HtsPath { raw, .. } = hts::field(clp, CLASS, key)? else {
        return Err(Fault::Internal(format!("missing path {key}")));
    };
    PicardHtsPath::new(raw).to_file(clp.ch)
}

impl<T: Transport> Program<T> for DownsampleSam {
    // The anonymous reference collection reserves -R for RANDOM_SEED. Its
    // REFERENCE_SEQUENCE field defaults to null and is outside these rules.
    fn reference_hts_path(
        &mut self,
        _clp: &mut Clp<'_, T>,
    ) -> Result<Option<PicardHtsPath>, Fault> {
        Ok(None)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let input = path(clp, "INPUT")?.to_string_lossy();
        let output = path(clp, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let output = output.to_string_lossy();
        let Value::Double(probability) = hts::field(clp, CLASS, "PROBABILITY")? else {
            return Err(Fault::Internal("missing PROBABILITY".into()));
        };
        let Value::Int(seed) = hts::field(clp, CLASS, "RANDOM_SEED")? else {
            return Err(Fault::Internal("missing RANDOM_SEED".into()));
        };
        let Value::Double(accuracy) = hts::field(clp, CLASS, "ACCURACY")? else {
            return Err(Fault::Internal("missing ACCURACY".into()));
        };
        let templates = match f64::from_bits(accuracy) {
            0.0001 => 10_000,
            0.5 => 2,
            _ => return Err(Fault::Internal("unadmitted accuracy".into())),
        };
        let (keep, warning) = match f64::from_bits(probability) {
            1.0 => (
                true,
                "Running DownsampleSam with PROBABILITY=1! This will likely just recreate the input file.",
            ),
            0.0 => (
                false,
                "Running DownsampleSam with PROBABILITY=0! This will create an empty file.",
            ),
            _ => return Err(Fault::Internal("unadmitted probability".into())),
        };
        runtime::log(
            clp.ch,
            CLASS,
            runtime::Level::Warning,
            None,
            &[Value::Str(JavaString::of(warning))],
        )?;
        clp.ch.flush()?;
        let mut reader = SamReaderFactory::makeDefault()
            .setValidationStringency(
                ValidationStringency::valueOf(&opts.validation_stringency)
                    .map_err(Fault::Internal)?,
            )
            .openResource(SamInputResource::ofPath(input))
            .map_err(|e| hts::exception(clp.ch, e.className(), e.getMessage()))?;
        let mut header = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?
            .tryClone()
            .map_err(|e| hts::write_error(clp.ch, e.into(), &output))?;
        let mut pg = records::program(clp, &header, "DownsampleSam")?;
        let ch = &mut *clp.ch;
        let text = runtime::to_string(ch, &Value::Int(seed))?;
        pg.setAttribute("rs", Some(&text.to_string_lossy()));
        header
            .addProgramRecord(pg)
            .map_err(|e| hts::exception(ch, "java.lang.IllegalArgumentException", Some(e)))?;
        let mut writer = hts::writer_with_header(ch, header.into(), &output, &opts)?;
        let mut seen = 0i64;
        let mut accepted = 0i64;
        let result = (|| {
            let mut progress = records::Progress::new(ch, CLASS, "Wrote")?;
            let mut iter = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
            // At the HighAccuracy endpoints either every template survives
            // the shuffle or none does. Membership alone fixes the chunk
            // boundaries. HTSJDK fetches the next accepted record before
            // handing the last one back, including across chunks.
            let mut names = BTreeSet::new();
            let mut pending = None;
            let mut chunk = Vec::new();
            let mut emit = |ch: &mut rupicard_boundary::channel::Channel<T>, mut rec| {
                writer.add(ch, &mut rec, &output)?;
                accepted = accepted.wrapping_add(1);
                progress.record(ch, &rec)
            };
            loop {
                let target = names.len() + templates;
                while names.len() < target {
                    let Some(item) = iter.next() else { break };
                    let rec = item.map_err(|e| hts::read_error(ch, e))?;
                    names.insert(rec.getReadName().map(str::to_owned));
                    seen = seen.wrapping_add(1);
                    if keep {
                        chunk.push(rec);
                    }
                }
                for rec in chunk.drain(..) {
                    if let Some(prev) = pending.replace(rec) {
                        emit(ch, prev)?;
                    }
                }
                if names.len() < target {
                    break;
                }
            }
            if let Some(last) = pending {
                emit(ch, last)?;
            }
            writer.close(ch, &output)
        })();
        if let Err(e) = result {
            writer.abandon(ch)?;
            return Err(e);
        }
        let _ = reader.close();
        info(ch, CLASS, "Finished downsampling.")?;
        let fraction = runtime::decimal_format(ch, "0.00%", accepted as f64 / seen as f64)?;
        info(
            ch,
            CLASS,
            &format!("Kept {accepted} out of {seen} reads ({fraction})."),
        )?;
        Ok(0)
    }
}
