//! Fix mate fields after a query-name merge or a bounded external sort.
use crate::helpers::{
    hts_records::{AlignmentIo, OnInputError},
    hts_records3::{QuerySorter, RecordStream, fix_mates_for_output},
};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::{
    MergingSamRecordIterator, SAMFileHeader, SAMFileWriter, SAMRecord, SamFileHeaderMerger,
    SamReader, SortOrder, util::IOUtil,
};
use std::{fs, path::Path, sync::Arc};

pub struct FixMateInformation {
    pub assume_sorted: bool,
    pub add_mate_cigar: bool,
    pub ignore_missing_mates: bool,
}

// The anonymous close method in Picard owns cleanup of the query sorter.
struct SortedReads(QuerySorter);
impl SortedReads {
    fn close(&mut self) {
        self.0.cleanup();
    }
}

#[allow(non_snake_case)]
impl FixMateInformation {
    pub fn doWork(
        &self,
        inputs: &[String],
        output: Option<&str>,
        sort_order: Option<&str>,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        self.fix(inputs, output, sort_order, io)
            .map_err(|e| crate::helpers::hts_records::alignment_error(e, output.filter(|_| io.md5)))
    }
    fn fix(
        &self,
        inputs: &[String],
        output: Option<&str>,
        sort_order: Option<&str>,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        let mut readers = Vec::new();
        let mut all_query = true;
        for input in inputs {
            IOUtil::assertFileIsReadable(input)?;
            let reader = io.reader(input)?;
            all_query &= reader
                .getFileHeader()
                .ok_or("Missing SAM header")?
                .getSortOrder()
                == SortOrder::queryname;
            readers.push(reader);
        }
        let first = inputs.first().ok_or("Missing INPUT")?;
        let original = readers[0]
            .getSharedFileHeader()
            .ok_or("Missing SAM header")?;
        let path = if let Some(out) = output {
            let names = inputs.iter().map(String::as_str).collect::<Vec<_>>();
            check_files(&names, Some(out))?;
            // File.getAbsoluteFile retains explicit dot components.
            std::path::PathBuf::from(rupicard_jdk::java::io::file::absolute(Path::new(out))?)
        } else {
            if inputs.len() != 1 {
                return Err("Must specify either an explicit OUTPUT file or a single INPUT file to be overridden.".into());
            }
            let input = std::path::absolute(first)?;
            let parent = input.parent().ok_or("Missing parent directory")?;
            IOUtil::assertFileIsWritable(&input)?;
            IOUtil::assertDirectoryIsWritable(parent)?;
            let suffix = Self::parseExtension(&input)?;
            let name = input
                .file_name()
                .and_then(|x| x.to_str())
                .ok_or("Invalid input name")?;
            let nonce = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)?
                .as_nanos();
            let tmp = parent.join(format!("{name}.being_fixed.{nonce}{suffix}"));
            fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&tmp)?;
            tmp
        };
        let out = path.to_str().ok_or("Invalid output path")?;
        let order = sort_order
            .map(SortOrder::valueOf)
            .transpose()?
            .unwrap_or(original.getSortOrder());
        let merge_order = if all_query {
            SortOrder::queryname
        } else {
            SortOrder::unsorted
        };
        let merger = if readers.len() > 1 {
            Some(SamFileHeaderMerger::fromReaders(
                &readers,
                merge_order,
                false,
            )?)
        } else {
            None
        };
        let source = merger
            .as_ref()
            .map_or(original, SamFileHeaderMerger::sharedHeader);
        // Restrict read-ahead to a single regular BAM and an explicit fresh output.
        // In-place updates and merges retain the original synchronous path.
        let private_bam = inputs.len() == 1
            && output.is_some()
            && matches!(io.policy.as_str(), "STRICT" | "SILENT")
            && first.ends_with(".bam")
            && out.ends_with(".bam")
            && fs::metadata(first).is_ok_and(|m| m.is_file())
            && fs::symlink_metadata(out).is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound);
        // The sorted input is private to this command. Keep STRICT validation
        // and comparator failures synchronous while reusing the packed fields.
        let packed = private_bam && io.policy == "SILENT";
        let strict_sort = private_bam && !packed && !self.assume_sorted && !all_query;
        let cpus = if packed && fs::metadata(first).is_ok_and(|m| m.len() >= 128 * 1024) {
            std::thread::available_parallelism().map_or(1, usize::from)
        } else {
            1
        };
        if packed {
            readers[0].prepare_packed_bam_scan(cpus.saturating_sub(2).min(2));
        } else if strict_sort {
            readers[0].prepare_packed_bam_scan(0);
        }
        let input = first.as_str();
        let mut records: Box<RecordStream<'_>> = if let Some(m) = &merger {
            Box::new(MergingSamRecordIterator::fromReaders(m, &mut readers, false)?.map(|r| Ok(r?)))
        } else {
            Box::new(readers[0].iterator()?.map(|r| Ok(r?)))
        };
        let process = |iter: &mut RecordStream<'_>| -> NativeResult<()> {
            // PeekableIterator observes the first record before creating output.
            let first = iter.next().transpose()?;
            let mut primed = first.into_iter().map(Ok).chain(iter);
            let mut h = source.tryClone()?;
            h.setSortOrder(order);
            if io.index && order != SortOrder::coordinate {
                return Err(rupicard_jdk::java::lang::throwable::JavaException {
                    class: "picard.PicardException",
                    message: Some("Can't CREATE_INDEX unless sort order is coordinate".into()),
                }
                .into());
            }
            if packed && order == SortOrder::queryname && cpus >= 2 {
                return io.stream_output(input, out, Arc::new(h)).write(
                    OnInputError::PipelineAbandon,
                    |emit| {
                        fix_mates_for_output(
                            &mut primed,
                            self.add_mate_cigar,
                            self.ignore_missing_mates,
                            true,
                            emit,
                        )?;
                        Ok(())
                    },
                );
            }
            let mut writer = if packed && order == SortOrder::coordinate {
                io.mate_sort_writer(h, out, cpus - 1)?
            } else {
                Self::createSamFileWriter(Arc::new(h), out, io)?
            };
            fix_mates_for_output(
                &mut primed,
                self.add_mate_cigar,
                self.ignore_missing_mates,
                packed || strict_sort,
                |rec| Self::writeAlignment(&mut *writer, rec),
            )?;
            Self::closeWriter(&mut *writer)
        };
        if self.assume_sorted || all_query {
            process(&mut *records)?;
        } else {
            let mut sorted = SortedReads(QuerySorter::for_output(
                source.clone(),
                io,
                packed || strict_sort,
            )?);
            for item in records.by_ref() {
                sorted.0.add(item?)?;
            }
            sorted.0.consume_for_mate_fix(process)?;
            sorted.close();
        }
        drop(records);
        if output.is_none() {
            let old = format!("{first}.old");
            if fs::symlink_metadata(&old).is_ok() || fs::rename(first, &old).is_err() {
                let _ = fs::remove_file(&path);
                return Err(format!("Could not move input file out of the way: {first}").into());
            }
            fs::rename(&path,first).map_err(|e|format!("Could not move new file to {first}: {e}. Input preserved as {old}. New file preserved as {out}."))?;
            fs::remove_file(old)?;
            if io.index {
                let bai = |s: &str| {
                    format!(
                        "{}.bai",
                        s.chars()
                            .take(s.chars().count().saturating_sub(4))
                            .collect::<String>()
                    )
                };
                if let Err(e) = fs::rename(bai(out), bai(first)) {
                    eprintln!("Could not overwrite index file: {e}");
                }
            }
        }
        for reader in &mut readers {
            let _ = reader.close();
        }
        Ok(())
    }
    fn parseExtension(input: &Path) -> NativeResult<&str> {
        input
            .file_name()
            .and_then(|x| x.to_str())
            .and_then(|s| s.trim_end_matches('.').rsplit('.').next())
            .ok_or_else(|| "Invalid file name".into())
    }
    fn createSamFileWriter(
        header: Arc<SAMFileHeader>,
        output: &str,
        io: &AlignmentIo,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        let presorted = header.getSortOrder() == SortOrder::queryname;
        io.writer(header, presorted, output)
    }
    fn writeAlignment(writer: &mut dyn SAMFileWriter, read: SAMRecord) -> NativeResult<()> {
        Ok(writer.addAlignment(read)?)
    }
    fn closeWriter(writer: &mut dyn SAMFileWriter) -> NativeResult<()> {
        Ok(writer.close()?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn spill_lookahead_preserves_hi_error_before_output() {
        let dir = std::env::temp_dir().join(format!("picard-fix-hi-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let input = dir.join("in.sam");
        let output = dir.join("out.bam");
        for (names, limit, fails) in [
            ("CBA", 2, true),
            ("CBA", 3, false),
            ("DCBD", 3, true),
            ("DCBD", 4, true),
        ] {
            let mut text = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:r\tLN:500\n");
            for (i, name) in names.chars().enumerate() {
                let hi = if i == 0 { "Z:wrong" } else { "i:1" };
                text.push_str(&format!(
                    "{name}\t0\tr\t2\t60\t4M\t*\t0\t0\tACGT\tIIII\tHI:{hi}\n"
                ));
            }
            fs::write(&input, text).unwrap();
            let io = AlignmentIo {
                max_records: Some(limit),
                tmp: Some(dir.clone()),
                ..AlignmentIo::default()
            };
            let tool = FixMateInformation {
                assume_sorted: false,
                add_mate_cigar: true,
                ignore_missing_mates: true,
            };
            let result = tool.doWork(
                &[input.to_str().unwrap().to_owned()],
                output.to_str(),
                Some("coordinate"),
                &io,
            );
            if fails {
                let error = result.unwrap_err().to_string();
                assert!(error.contains("Value for tag HI is not Number"), "{error}");
                assert!(!output.exists());
            } else {
                result.unwrap();
                assert!(output.metadata().unwrap().len() > 0);
                fs::remove_file(&output).unwrap();
            }
        }
        fs::remove_file(input).unwrap();
        fs::remove_dir(dir).unwrap();
    }
}
