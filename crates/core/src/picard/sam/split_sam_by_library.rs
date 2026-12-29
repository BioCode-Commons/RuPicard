//! Split each library into its own file, retaining only its read groups.
use crate::helpers::{exceptions, hts_records::AlignmentIo, lifecycle::log, uncaught::message};
use crate::picard::cmdline::command_line_program::{
    NativeResult, OutputFiles, check_files, writable_directory,
};
use ruhtsjdk::htsjdk::samtools::{SamReader, util::IOUtil};
use rupicard_jdk::java::{io::file::absolute, util::hash_map::StringValueMap};
use std::{collections::BTreeMap, path::Path};

#[derive(Default)]
pub struct SplitSamByLibrary;

#[allow(non_snake_case)]
impl SplitSamByLibrary {
    pub const NO_LIBRARIES_SPECIFIED_IN_HEADER: i32 = 2;
    pub fn doWork(input: &str, output: &str, io: &AlignmentIo) -> NativeResult<i32> {
        check_files(&[input], None)?;
        let output = writable_directory(output)?;
        let log = log("SplitSamByLibrary");
        let mut reader = io.reader(input)?;
        let ext = reader.r#type()?.fileExtension();
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let mut unknown_header = header.tryClone()?;
        unknown_header.setReadGroups([]);
        let (mut groups, mut names) = (BTreeMap::new(), StringValueMap::default());
        for rg in header.getReadGroups() {
            if let Some(lib) = rg.getLibrary() {
                groups.entry(lib).or_insert_with(Vec::new).push(rg.clone());
                // `computeIfAbsent` would put it in front of the others in its bucket.
                names.put(Some(lib.into()), lib);
            } else {
                unknown_header
                    .addReadGroup(rg.clone())
                    .map_err(exceptions::illegal_argument)?;
            }
        }
        if groups.is_empty() {
            log.error([
                "No individual libraries are specified in the header of ",
                &absolute(Path::new(input))?,
            ]);
            let _ = reader.close();
            return Ok(Self::NO_LIBRARIES_SPECIFIED_IN_HEADER);
        }
        let file = |name: &str| Path::new(output).join(format!("{name}.{ext}"));
        // Picard opens and closes the files in the order of its map.
        let names: Vec<_> = names.values().copied().collect();
        // Nothing is written if one of the files is the input.
        for lib in &names {
            let path = file(&IOUtil::makeFileNameSafe(lib));
            io.refuse_input([input], &path)?;
            io.refuse_index(&header, path.to_str().ok_or("Non-UTF8 shard path")?, true)?;
        }
        let mut outputs = OutputFiles::default();
        let open = |outputs: &mut OutputFiles, name: &str, h| {
            let path = file(name);
            outputs.add(&path);
            let s = path.to_str().ok_or("Non-UTF8 shard path")?;
            io.refuse_input([input], s)?;
            io.writer(h, true, s)
        };
        // Named libraries have a file even when no records use them. Only
        // the fallback writer is opened lazily on its first record.
        let mut writers = BTreeMap::new();
        for &lib in &names {
            let mut h = header.tryClone()?;
            h.setReadGroups(groups.remove(lib).unwrap_or_default());
            writers.insert(lib, open(&mut outputs, &IOUtil::makeFileNameSafe(lib), h)?);
        }
        let mut unknown = None;
        let mut pending = Some(unknown_header);
        for item in reader.iterator()? {
            let read = item?;
            let writer = if let Some(lib) = read.getReadGroup()?.and_then(|r| r.getLibrary()) {
                writers.get_mut(lib)
            } else {
                if let Some(h) = pending.take() {
                    unknown = Some(open(&mut outputs, "unknown", h)?);
                }
                unknown.as_mut()
            }
            .ok_or("Missing library writer")?;
            writer.addAlignment(read)?;
            if outputs.is_shared() {
                writer.settle()?;
            }
        }
        if let Err(e) = reader.close()
            && exceptions::is_instance(&e, "java.io.IOException")
        {
            // Picard passes a format to a method that has none.
            log.error(["Trouble while reading %s", &absolute(Path::new(input))?]);
            log.error([message(&e)]);
        }
        if let Some(mut writer) = unknown {
            writer.close()?;
        }
        for lib in names {
            writers.get_mut(lib).map_or(Ok(()), |w| w.close())?;
        }
        Ok(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    /// Libraries whose files exist after the failure to open the one of `failing`.
    fn opened(test: &str, libraries: &[&str], failing: &str) -> Vec<String> {
        let name = format!("rupicard-split-{test}-{}", std::process::id());
        let directory = std::env::temp_dir().join(name);
        let output = directory.join("out");
        fs::create_dir_all(output.join(format!("{failing}.sam"))).unwrap();
        let mut text = "@HD\tVN:1.6\tSO:unsorted\n".to_owned();
        for (i, library) in libraries.iter().enumerate() {
            text += &format!("@RG\tID:{i}\tSM:s\tLB:{library}\n");
        }
        let input = directory.join("in.sam");
        fs::write(&input, text).unwrap();
        let (input, path) = (input.to_str().unwrap(), output.to_str().unwrap());
        let result = SplitSamByLibrary::doWork(input, path, &AlignmentIo::default());
        assert!(result.is_err());
        let entries = fs::read_dir(&output).unwrap().map(|entry| entry.unwrap());
        let files = entries.filter(|entry| entry.file_type().unwrap().is_file());
        let mut files: Vec<_> = files
            .map(|entry| entry.file_name().into_string().unwrap())
            .collect();
        files.sort();
        fs::remove_dir_all(&directory).unwrap();
        files
    }

    /// The hash codes of `q`, `a`, `A`, `Q` and `1` are equal in the last four bits.
    #[test]
    fn libraries_of_one_bucket_keep_the_order_of_the_header() {
        assert_eq!(opened("qa", &["q", "a"], "a"), ["q.sam"]);
        assert!(opened("aq", &["a", "q", "a"], "a").is_empty());
        let five = ["a", "q", "A", "Q", "1"];
        let before = ["A.sam", "Q.sam", "a.sam", "q.sam"];
        assert_eq!(opened("five", &five, "1"), before);
        // Another bucket comes first.
        assert_eq!(opened("two", &["q", "p", "a"], "a"), ["p.sam", "q.sam"]);
    }

    /// Both files are long enough for the pool that compresses blocks.
    #[test]
    fn libraries_with_one_file_leave_the_same_bytes_in_every_run() {
        let name = format!("rupicard-split-shared-{}", std::process::id());
        let directory = std::env::temp_dir().join(name);
        fs::create_dir_all(&directory).unwrap();
        let mut text = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c\tLN:9\n".to_owned();
        text += "@RG\tID:0\tSM:s\tLB:a b\n@RG\tID:1\tSM:s\tLB:a_b\n";
        let mut state = 1u32;
        for i in 0..14_000 {
            let qualities: String = (0..150)
                .map(|_| {
                    state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                    // The two libraries compress differently.
                    char::from(b'5' + (state >> 24) as u8 % if i % 2 == 0 { 30 } else { 7 })
                })
                .collect();
            let bases = "ACGTC".repeat(30);
            text += &format!(
                "r{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{bases}\t{qualities}\tRG:Z:{}\n",
                i % 2
            );
        }
        let sam = directory.join("in.sam");
        fs::write(&sam, text).unwrap();
        // The outputs have the type of the input.
        let input = directory.join("in.bam");
        let io = AlignmentIo::default();
        let mut reader = io.reader(sam.to_str().unwrap()).unwrap();
        let header = reader.getSharedFileHeader().unwrap();
        let mut writer = io.writer(header, true, input.to_str().unwrap()).unwrap();
        for record in reader.iterator().unwrap() {
            writer.addAlignment(record.unwrap()).unwrap();
        }
        writer.close().unwrap();
        let mut results = (0..6).map(|i| {
            let output = directory.join(i.to_string());
            fs::create_dir(&output).unwrap();
            let paths = (input.to_str().unwrap(), output.to_str().unwrap());
            SplitSamByLibrary::doWork(paths.0, paths.1, &io).unwrap();
            fs::read(output.join("a_b.bam")).unwrap()
        });
        let first = results.next().unwrap();
        assert!(first.len() > 9 << 16);
        assert!(results.all(|result| result == first));
        fs::remove_dir_all(&directory).unwrap();
    }
}
