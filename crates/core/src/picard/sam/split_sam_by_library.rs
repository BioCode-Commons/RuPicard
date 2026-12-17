//! Port of `picard/sam/SplitSamByLibrary.java` (owner: T02).
//!
//! Requires a preflight proving BAM content and at most one distinct
//! non-null library. Do not register until that check exists. With one
//! library neither of the two Java maps has an observable iteration order.

use ruhtsjdk::htsjdk::samtools::{SamReader, util::IOUtil};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

use crate::helpers::{hts_records as hts, hts_records2 as bam};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.sam.SplitSamByLibrary";
#[derive(Default)]
pub struct SplitSamByLibrary;

impl<T: Transport> Program<T> for SplitSamByLibrary {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let input = hts::file(clp, CLASS, "INPUT")?;
        let directory = hts::file(clp, CLASS, "OUTPUT")?;
        let ch = &mut *clp.ch;
        let parent = JavaString::of(&directory);
        if std::fs::metadata(&directory)
            .map_err(|e| Fault::Internal(e.to_string()))?
            .permissions()
            .readonly()
        {
            let uri = runtime::hts_path_uri_string(ch, &parent)?
                .ok_or_else(|| Fault::Internal("missing directory URI".into()))?;
            return Err(hts::exception(
                ch,
                "htsjdk.samtools.SAMException",
                Some(format!("Directory exists but is not writable: {uri}")),
            ));
        }

        let mut reader = hts::open(ch, &input, &opts.validation_stringency)?;
        if reader
            .r#type()
            .map_err(|e| hts::read_error(ch, e))?
            .fileExtension()
            != "bam"
        {
            return Err(Fault::Internal("expected BAM after preflight".into()));
        }
        let header = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
        let mut unknown_header = header
            .tryClone()
            .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
        unknown_header.setReadGroups([]);
        let mut library = None;
        let mut groups = Vec::new();
        for group in header.getReadGroups() {
            if let Some(name) = group.getLibrary() {
                if library.replace(name).is_some_and(|other| other != name) {
                    return Err(Fault::Internal("multiple libraries after preflight".into()));
                }
                groups.push(group.clone());
            } else {
                unknown_header.addReadGroup(group.clone()).map_err(|m| {
                    hts::exception(ch, "java.lang.IllegalArgumentException", Some(m))
                })?;
            }
        }
        let Some(name) = library else {
            let path = runtime::file_absolute_path(ch, &JavaString::of(&input))?;
            runtime::log(
                ch,
                CLASS,
                runtime::Level::Error,
                None,
                &[
                    Value::Str(JavaString::of(
                        "No individual libraries are specified in the header of ",
                    )),
                    Value::Str(path),
                ],
            )?;
            ch.flush()?;
            let _ = reader.close();
            return Ok(2);
        };
        let mut library_header = header
            .tryClone()
            .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
        library_header.setReadGroups(groups);
        let filename = format!("{}.bam", IOUtil::makeFileNameSafe(name));
        let output = bytes::file_child(ch, Some(&parent), &JavaString::of(&filename))?
            .to_string_exact()
            .ok_or_else(|| Fault::Internal("invalid output path".into()))?;
        let mut writer = bam::writer(ch, library_header.into(), &output, &opts, true, true)?;
        let mut unknown = None;
        let mut unknown_header = Some(unknown_header);
        let split = (|| {
            for record in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let read = record.map_err(|e| hts::read_error(ch, e))?;
                if read
                    .getReadGroup()
                    .map_err(|e| bam::record_error(ch, e))?
                    .and_then(|rg| rg.getLibrary())
                    .is_some()
                {
                    writer
                        .addAlignment(read)
                        .map_err(|e| hts::write_error(ch, e, &output))?;
                } else {
                    if let Some(header) = unknown_header.take() {
                        let path =
                            bytes::file_child(ch, Some(&parent), &JavaString::of("unknown.bam"))?
                                .to_string_exact()
                                .ok_or_else(|| Fault::Internal("invalid unknown path".into()))?;
                        unknown = Some((
                            bam::writer(ch, header.into(), &path, &opts, true, false)?,
                            path,
                        ));
                    }
                    let (w, path) = unknown
                        .as_mut()
                        .ok_or_else(|| Fault::Internal("missing unknown writer".into()))?;
                    w.addAlignment(read)
                        .map_err(|e| hts::write_error(ch, e, path))?;
                }
            }
            Ok(())
        })();
        let _ = reader.close();
        if let Err(f) = split {
            std::mem::forget(unknown);
            std::mem::forget(writer);
            return Err(f);
        }
        if let Some((mut w, path)) = unknown
            && let Err(e) = w.close()
        {
            std::mem::forget(writer);
            return Err(hts::write_error(ch, e, &path));
        }
        writer
            .close()
            .map_err(|e| hts::write_error(ch, e, &output))?;
        Ok(0)
    }
}
