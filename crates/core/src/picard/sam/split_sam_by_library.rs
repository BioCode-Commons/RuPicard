//! Split each library into its own file, retaining only its read groups.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::{SamReader, util::IOUtil};
use std::{collections::BTreeMap, path::Path};

#[derive(Default)]
pub struct SplitSamByLibrary;

#[allow(non_snake_case)]
impl SplitSamByLibrary {
    pub const NO_LIBRARIES_SPECIFIED_IN_HEADER: i32 = 2;
    pub fn doWork(input: &str, output: &str, io: &AlignmentIo) -> NativeResult<i32> {
        check_files(&[input], None)?;
        IOUtil::assertDirectoryIsWritable(output)?;
        let mut reader = io.reader(input)?;
        let ext = reader.r#type()?.fileExtension();
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut unknown_header = header.tryClone()?;
        unknown_header.setReadGroups([]);
        let mut groups = BTreeMap::new();
        for rg in header.getReadGroups() {
            if let Some(lib) = rg.getLibrary() {
                groups.entry(lib).or_insert_with(Vec::new).push(rg.clone());
            } else {
                unknown_header.addReadGroup(rg.clone())?;
            }
        }
        if groups.is_empty() {
            eprintln!("No individual libraries are specified in the header of {input}");
            let _ = reader.close();
            return Ok(Self::NO_LIBRARIES_SPECIFIED_IN_HEADER);
        }
        let open = |name: &str, h| {
            let path = Path::new(output).join(format!("{name}.{ext}"));
            let s = path.to_str().ok_or("Non-UTF8 shard path")?;
            io.check(input, s)?;
            io.writer(h, true, s)
        };
        // Named libraries have a file even when no records use them. Only
        // the fallback writer is opened lazily on its first record.
        let mut writers = BTreeMap::new();
        for (lib, records) in groups {
            let mut h = header.tryClone()?;
            h.setReadGroups(records);
            writers.insert(lib, open(&IOUtil::makeFileNameSafe(lib), h)?);
        }
        let mut unknown = None;
        let mut pending = Some(unknown_header);
        for item in reader.iterator()? {
            let read = item?;
            let writer = if let Some(lib) = read.getReadGroup()?.and_then(|r| r.getLibrary()) {
                writers.get_mut(lib)
            } else {
                if let Some(h) = pending.take() {
                    unknown = Some(open("unknown", h)?);
                }
                unknown.as_mut()
            }
            .ok_or("Missing library writer")?;
            writer.addAlignment(read)?;
        }
        let _ = reader.close();
        if let Some(mut writer) = unknown {
            writer.close()?;
        }
        for writer in writers.values_mut() {
            writer.close()?;
        }
        Ok(0)
    }
}
