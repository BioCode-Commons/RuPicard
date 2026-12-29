//! Fix mate fields after a query-name merge or a bounded external sort.
use crate::helpers::{
    exceptions,
    hts_records::AlignmentIo,
    hts_records3::{QuerySorter, RecordStream, fix_mates_for_output},
    lifecycle::log,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::{
    NativeResult, check_files, check_files_read_before, replaces_input,
};
use ruhtsjdk::htsjdk::samtools::{
    MergingSamRecordIterator, SAMFileHeader, SAMFileWriter, SAMRecord, SamFileHeaderMerger,
    SamReader, SortOrder, util::IOUtil,
};
use rupicard_jdk::java::io::file::create_temp_file;
use std::{fs, path::Path, sync::Arc};

const NO_OUTPUT: &str =
    "Must specify either an explicit OUTPUT file or a single INPUT file to be overridden.";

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
    ) -> NativeResult<i32> {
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
        let first = inputs
            .first()
            .ok_or_else(|| exceptions::picard_error(NO_OUTPUT))?;
        let original = readers[0]
            .getSharedFileHeader()
            .ok_or("Missing SAM header")?;
        let path = if let Some(out) = output {
            let names = inputs.iter().map(String::as_str).collect::<Vec<_>>();
            if self.assume_sorted || all_query {
                check_files(&names, Some(out))?;
                io.refuse_input(&names, out)?;
            } else {
                // All input is sorted before the output is opened.
                check_files_read_before(&names, out)?;
            }
            IOUtil::absolutePath(out)?
        } else {
            if inputs.len() != 1 {
                return Err(exceptions::picard_error(NO_OUTPUT).into());
            }
            let input = IOUtil::absolutePath(first)?;
            let parent = input.parent().ok_or("Missing parent directory")?;
            IOUtil::assertFileIsWritable(&input)?;
            IOUtil::assertDirectoryIsWritable(parent)?;
            let suffix = Self::parseExtension(&input)?;
            let name = input
                .file_name()
                .and_then(|x| x.to_str())
                .ok_or("Invalid input name")?;
            create_temp_file(
                Some(&format!("{name}.being_fixed.")),
                Some(suffix),
                Some(parent),
            )
            .map_err(|_| {
                exceptions::error(
                    "htsjdk.samtools.util.RuntimeIOException",
                    format!("Could not create tmp file in {}", parent.display()),
                )
            })?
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
        // Spill in the private formats only for a single regular BAM and an explicit fresh output.
        let packed = inputs.len() == 1
            && output.is_some()
            && io.policy == "SILENT"
            && first.ends_with(".bam")
            && out.ends_with(".bam")
            && fs::metadata(first).is_ok_and(|m| m.is_file())
            && fs::symlink_metadata(out).is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound);
        let mut records: Box<RecordStream<'_>> = if let Some(m) = &merger {
            Box::new(MergingSamRecordIterator::fromReaders(m, &mut readers, false)?.map(|r| Ok(r?)))
        } else {
            Box::new(readers[0].iterator()?.map(|r| Ok(r?)))
        };
        let log = log("FixMateInformation");
        let process = |iter: &mut RecordStream<'_>| -> NativeResult<()> {
            // SetMateInfoIterator is a PeekableIterator around another one. So the next two records
            // are always fetched, also before the output is created and before a pair is written.
            let mut held = iter.next().transpose()?;
            let mut ahead = std::iter::from_fn(|| {
                let record = held.take()?;
                held = match iter.next().transpose() {
                    Ok(next) => next,
                    Err(e) => return Some(Err(e)),
                };
                Some(Ok(record))
            });
            let first = ahead.next().transpose()?;
            let mut primed = first.into_iter().map(Ok).chain(ahead);
            if !self.assume_sorted && !all_query {
                log.info(["Sorting by queryname complete."]);
            }
            log.infoLazy(|| format!("Output will be sorted by {order}"));
            let mut h = source.duplicate();
            h.setSortOrder(order);
            if io.index && order != SortOrder::coordinate {
                return Err(exceptions::error(
                    "picard.PicardException",
                    "Can't CREATE_INDEX unless sort order is coordinate",
                )
                .into());
            }
            let mut writer = if packed && order == SortOrder::coordinate {
                io.mate_sort_writer(h, out)?
            } else {
                Self::createSamFileWriter(Arc::new(h), out, io)?
            };
            log.info(["Traversing query name sorted records and fixing up mate pair information."]);
            let mut progress =
                progress_logger("FixMateInformation", 1_000_000, "Processed", "records");
            fix_mates_for_output(
                &mut primed,
                self.add_mate_cigar,
                self.ignore_missing_mates,
                packed,
                |rec| {
                    progress.addAndRecord(rec, |rec| Self::writeAlignment(&mut *writer, rec))?;
                    Ok(())
                },
            )?;
            if order == SortOrder::queryname {
                log.info(["Closing output file."]);
            } else {
                log.info(["Finished processing reads; re-sorting output file."]);
            }
            Self::closeWriter(&mut *writer)
        };
        if self.assume_sorted || all_query {
            process(&mut *records)?;
        } else {
            log.info(["Sorting input into queryname order."]);
            let mut sorted = SortedReads(QuerySorter::for_output(source.clone(), io, packed)?);
            for item in records.by_ref() {
                sorted.0.add(item?)?;
            }
            sorted.0.consume(process)?;
            sorted.close();
        }
        drop(records);
        if output.is_none() {
            replaces_input();
            log.info(["Replacing input file with fixed file."]);
            let absolute = |s: &str| {
                rupicard_jdk::java::io::file::absolute(std::path::Path::new(s))
                    .unwrap_or_else(|_| s.to_owned())
            };
            let old = format!("{first}.old");
            if fs::symlink_metadata(&old).is_ok() || fs::rename(first, &old).is_err() {
                log.errorLazy(|| {
                    format!(
                        "Could not move input file out of the way: {}",
                        absolute(first)
                    )
                });
                if fs::remove_file(&path).is_err() {
                    log.errorLazy(|| format!("Could not delete temporary file: {out}"));
                }
                return Ok(1);
            }
            if fs::rename(&path, first).is_err() {
                log.errorLazy(|| format!("Could not move new file to {}", absolute(first)));
                log.errorLazy(|| format!("Input file preserved as: {}", absolute(&old)));
                log.errorLazy(|| format!("New file preserved as: {out}"));
                return Ok(1);
            }
            if fs::remove_file(&old).is_err() {
                log.warnLazy(|| format!("Could not delete old file: {}", absolute(&old)));
                return Ok(1);
            }
            if io.index {
                let bai = |s: &str| {
                    format!(
                        "{}.bai",
                        s.chars()
                            .take(s.chars().count().saturating_sub(4))
                            .collect::<String>()
                    )
                };
                if fs::rename(bai(out), bai(first)).is_err() {
                    log.warnLazy(|| {
                        format!("Could not overwrite index file: {}", absolute(&bai(first)))
                    });
                }
            }
        }
        for reader in &mut readers {
            let _ = reader.close();
        }
        Ok(0)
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
