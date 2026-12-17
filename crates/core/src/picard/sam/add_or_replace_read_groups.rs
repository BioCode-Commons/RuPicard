//! Port of `picard/sam/AddOrReplaceReadGroups.java` (owner: T02).

use ruhtsjdk::htsjdk::samtools::{SAMReadGroupRecord, SAMTag, SAMTagValue, SamReader, SortOrder};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

use crate::helpers::{hts_records as hts, hts_records2 as bam};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.sam.AddOrReplaceReadGroups";

#[derive(Default)]
pub struct AddOrReplaceReadGroups;

fn text<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<Option<String>, Fault> {
    match hts::field(clp, CLASS, key)? {
        Value::Null => Ok(None),
        Value::Str(s) => s
            .to_string_exact()
            .map(Some)
            .ok_or_else(|| Fault::Internal(format!("invalid {key}"))),
        _ => Err(Fault::Internal(format!("expected String for {key}"))),
    }
}

impl<T: Transport> Program<T> for AddOrReplaceReadGroups {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let mut errors = Vec::new();
        for key in [
            "RGID", "RGLB", "RGPL", "RGPU", "RGSM", "RGCN", "RGDS", "RGKS", "RGFO", "RGPG", "RGPM",
        ] {
            if let Some(s) = text(clp, key)?
                && (s.is_empty() || !s.bytes().all(|b| (32..=126).contains(&b)))
            {
                errors.push(Some(JavaString::of(&format!(
                    "The values of tags in a SAM header must adhere to the regular expression '^[ -~]+$',but the value provided for {key}, '{s}', doesn't."
                ))));
            }
        }
        Ok((!errors.is_empty()).then_some(errors))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        // This command declares INPUT as a String. Preflight admits local paths only.
        let input = text(clp, "INPUT")?.ok_or_else(|| Fault::Internal("missing INPUT".into()))?;
        let output = hts::file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &JavaString::of(&output))?;
        let mut reader = hts::open(clp.ch, &input, &opts.validation_stringency)?;
        let id = text(clp, "RGID")?.ok_or_else(|| Fault::Internal("missing RGID".into()))?;
        let mut group = SAMReadGroupRecord::new(&id);
        // Keep insertion order for the encoded @RG line. RGDT is outside the rules.
        group.setLibrary(text(clp, "RGLB")?.as_deref());
        group.setPlatform(text(clp, "RGPL")?.as_deref());
        group.setSample(text(clp, "RGSM")?.as_deref());
        group.setPlatformUnit(text(clp, "RGPU")?.as_deref());
        group.setSequencingCenter(text(clp, "RGCN")?.as_deref());
        group.setDescription(text(clp, "RGDS")?.as_deref());
        if let Value::Int(size) = hts::field(clp, CLASS, "RGPI")? {
            group.setPredictedMedianInsertSize(Some(size));
        }
        group.setProgramGroup(text(clp, "RGPG")?.as_deref());
        group.setPlatformModel(text(clp, "RGPM")?.as_deref());
        group.setKeySequence(text(clp, "RGKS")?.as_deref());
        group.setFlowOrder(text(clp, "RGFO")?.as_deref());
        let msg = runtime::format(
            clp.ch,
            "Created read-group ID=%s PL=%s LB=%s SM=%s%n",
            &[
                Some(id.as_str()),
                group.getPlatform(),
                group.getLibrary(),
                group.getSample(),
            ]
            .map(|v| v.map_or(Value::Null, |s| Value::Str(JavaString::of(s)))),
        )?;
        runtime::log(
            clp.ch,
            CLASS,
            runtime::Level::Info,
            None,
            &[Value::Str(msg)],
        )?;
        clp.ch.flush()?;

        let original = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
        let mut header = original
            .tryClone()
            .map_err(|e| hts::exception(clp.ch, e.className(), Some(e.getMessage())))?;
        header.setReadGroups([group]);
        if let Value::Enum { name, .. } = hts::field(clp, CLASS, "SORT_ORDER")? {
            header.setSortOrder(
                SortOrder::valueOf(&name.to_string_lossy()).map_err(Fault::Internal)?,
            );
        }
        let presorted = header.getSortOrder() == original.getSortOrder();
        let ch = &mut *clp.ch;
        let mut writer = bam::writer(ch, header.into(), &output, &opts, presorted, true)?;
        let copy = (|| {
            let mut progress = hts::Progress::new(ch)?;
            for record in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let mut read = record.map_err(|e| hts::read_error(ch, e))?;
                read.setAttribute(SAMTag::RG, SAMTagValue::String(id.clone()))
                    .map_err(|e| bam::record_error(ch, e.into()))?;
                writer
                    .addAlignment(read.clone())
                    .map_err(|e| hts::write_error(ch, e, &output))?;
                progress.record(ch, CLASS, "Processed", &read)?;
            }
            Ok(())
        })();
        if let Err(e) = copy {
            std::mem::forget(writer);
            return Err(e);
        }
        let _ = reader.close();
        writer
            .close()
            .map_err(|e| hts::write_error(ch, e, &output))?;
        Ok(0)
    }
}
