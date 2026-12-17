//! Port of `picard/sam/SplitSamByNumberOfReads.java` (owner: T02).

use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMFileWriterFactory, SamReader, SortOrder};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};

use crate::helpers::hts_records as hts;
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.sam.SplitSamByNumberOfReads";

#[derive(Clone, Copy, Debug, Default)]
pub struct SplitSamByNumberOfReads;

enum Shard {
    Bgzf(hts::Writer),
    Path(Box<ruhtsjdk::htsjdk::samtools::FactorySAMFileWriter<'static>>),
}

impl Shard {
    fn close<T: Transport>(&mut self, ch: &mut Channel<T>, output: &str) -> Result<(), Fault> {
        match self {
            Self::Bgzf(writer) => {
                writer.finish_pipeline(ch, output, Ok(()))?;
                writer.close(ch, output)
            }
            Self::Path(writer) => writer.close().map_err(|e| hts::write_error(ch, e, output)),
        }
    }
}

struct Counts {
    reads: i32,
    files: i32,
    total: i64,
}

fn counts<T: Transport>(clp: &mut Clp<'_, T>) -> Result<Counts, Fault> {
    match (
        hts::field(clp, CLASS, "SPLIT_TO_N_READS")?,
        hts::field(clp, CLASS, "SPLIT_TO_N_FILES")?,
        hts::field(clp, CLASS, "TOTAL_READS_IN_INPUT")?,
    ) {
        (Value::Int(reads), Value::Int(files), Value::Long(total)) => Ok(Counts {
            reads,
            files,
            total,
        }),
        _ => Err(Fault::Internal("invalid split arguments".into())),
    }
}

fn log<T: Transport>(
    ch: &mut Channel<T>,
    level: Level,
    format: &str,
    args: &[Value],
) -> Result<(), Fault> {
    let message = runtime::format(ch, format, args)?;
    runtime::log(ch, CLASS, level, None, &[Value::Str(message)])?;
    ch.flush()
}

impl<T: Transport> Program<T> for SplitSamByNumberOfReads {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let n = counts(clp)?;
        let text = if n.total < 0 {
            runtime::format(
                clp.ch,
                "Cannot set TOTAL_READS_IN_INPUT to a number less than 1, found %d.",
                &[Value::Long(n.total)],
            )?
        } else if n.files <= 1 && n.reads <= 1 {
            runtime::format(
                clp.ch,
                concat!(
                    "One of SPLIT_TO_N_FILES or SPLIT_TO_N_READS must be greater than 0. ",
                    "Found SPLIT_TO_N_FILES is %d and SPLIT_TO_N_READS is %d."
                ),
                &[Value::Int(n.files), Value::Int(n.reads)],
            )?
        } else {
            return Ok(None);
        };
        Ok(Some(vec![Some(text)]))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let n = counts(clp)?;
        let opts = hts::common(clp)?;
        let input = hts::file(clp, CLASS, "INPUT")?;
        let directory = hts::file(clp, CLASS, "OUTPUT")?;
        let Value::Str(prefix) = hts::field(clp, CLASS, "OUT_PREFIX")? else {
            return Err(Fault::Internal("missing OUT_PREFIX".into()));
        };
        let ch = &mut *clp.ch;
        // Preflight excludes streams and missing/non-directory OUTPUT.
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
        let mut reader = hts::pipeline_reader(ch, &input, &opts.validation_stringency)?;
        let extension = reader
            .r#type()
            .map_err(|e| hts::read_error(ch, e))?
            .fileExtension();
        let header = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing input header".into()))?;
        if header.getSortOrder() == SortOrder::coordinate {
            log(
                ch,
                Level::Warning,
                concat!(
                    "Splitting a coordinate sorted bam may result in invalid bams ",
                    "that do not always contain each read's mate in the same bam."
                ),
                &[],
            )?;
        }
        if let Some(version) = header.getVersion()
            && version != SAMFileHeader::CURRENT_VERSION
        {
            log(
                ch,
                Level::Warning,
                concat!(
                    "Input file's version is %s, but the current SAM format version is %s. Outputs will be written ",
                    "with current version."
                ),
                &[
                    Value::Str(JavaString::of(version)),
                    Value::Str(JavaString::of(SAMFileHeader::CURRENT_VERSION)),
                ],
            )?;
        }

        let mut first = hts::Progress::new(ch)?;
        let total = if n.total == 0 {
            // The outer reader remains open during this pass. Reserve only one worker.
            let mut count_reader = hts::open(ch, &input, &opts.validation_stringency)?;
            log(
                ch,
                Level::Info,
                concat!(
                    "First pass traversal to count number of reads is beginning. If number of reads ",
                    "is known, use TOTAL_READS_IN_INPUT to skip first traversal."
                ),
                &[],
            )?;
            for record in count_reader
                .iterator()
                .map_err(|e| hts::read_error(ch, e))?
            {
                let record = record.map_err(|e| hts::read_error(ch, e))?;
                first.record(ch, CLASS, "Counted", &record)?;
            }
            let _ = count_reader.close();
            log(
                ch,
                Level::Info,
                "First pass traversal to count number of reads ended, found %d total reads.",
                &[Value::Long(first.count)],
            )?;
            first.count
        } else {
            n.total
        };

        let mut factory = SAMFileWriterFactory::new();
        factory
            .setCreateIndex(opts.create_index)
            .setCreateMd5File(opts.create_md5_file)
            .setCompressionLevel(opts.compression_level);
        // Preserve Picard's two double divisions, including the empty input.
        let files = if n.files != 0 {
            n.files
        } else {
            (total as f64 / f64::from(n.reads)).ceil() as i32
        };
        let per_file = (total as f64 / f64::from(files)).ceil() as i32;
        let create = |ch: &mut Channel<T>, index| {
            let name = runtime::format(
                ch,
                "%s_%04d.%s",
                &[
                    Value::Str(prefix.clone()),
                    Value::Int(index),
                    Value::Str(JavaString::of(extension)),
                ],
            )?;
            let output = bytes::file_child(ch, Some(&parent), &name)?
                .to_string_exact()
                .ok_or_else(|| Fault::Internal("invalid shard path".into()))?;
            // Both compressors need the shared BAM sink so an abandoned
            // shard can end inside a member, e.g. just after its header.
            if extension == "bam" {
                let mut writer = hts::configured_writer(
                    ch,
                    header.clone(),
                    &output,
                    &opts,
                    true,
                    index == 1,
                    None,
                )?;
                writer.begin_pipeline(&opts);
                return Ok((Shard::Bgzf(writer), output));
            }
            let writer = factory
                .makeSAMOrBAMWriter(header.clone(), true, &output)
                .map_err(|e| {
                    // The path factory distinguishes its initial file create
                    // from header, index and later failures.
                    if e.getMessage()
                        .is_some_and(|m| m.starts_with("Error opening file: "))
                    {
                        hts::open_error(ch, &output)
                    } else {
                        hts::write_error(ch, e, &output)
                    }
                })?;
            Ok::<_, Fault>((Shard::Path(Box::new(writer)), output))
        };

        let mut written = 0i32;
        let mut index = 1i32;
        let (mut writer, mut output) = create(ch, index)?;
        let mut last = String::new();
        let mut progress = hts::Progress::new(ch)?;
        let split = (|| {
            for record in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let mut record = record.map_err(|e| hts::read_error(ch, e))?;
                let name = record.getReadName().unwrap_or_default();
                if written >= per_file && last != name {
                    writer.close(ch, &output)?;
                    index = index.wrapping_add(1);
                    (writer, output) = create(ch, index)?;
                    written = 0;
                }
                last.clear();
                last.push_str(name);
                match &mut writer {
                    Shard::Bgzf(bam) => {
                        bam.add(ch, &mut record, &output)?;
                        progress.sync_before_record(ch, bam, &output)?;
                    }
                    Shard::Path(path) => path
                        .addAlignment(record.clone())
                        .map_err(|e| hts::write_error(ch, e, &output))?,
                }
                written = written.wrapping_add(1);
                progress.record(ch, CLASS, "Processed", &record)?;
            }
            writer.close(ch, &output)
        })();
        if let Err(e) = split {
            return match writer {
                Shard::Bgzf(mut bam) => {
                    let error = bam.finish_pipeline(ch, &output, Err(e));
                    bam.abandon(ch)?;
                    error
                }
                Shard::Path(path) => {
                    std::mem::forget(path);
                    Err(e)
                }
            };
        }
        let _ = reader.close();
        if progress.count != total {
            log(
                ch,
                Level::Warning,
                concat!(
                    "The totalReads (%d) provided does not match the reads found in the ",
                    "input file (%d). Files may not be split evenly or number of files may not ",
                    "match what was requested. There were %d files generated each with around %d ",
                    "reads except the last file which contained %d reads."
                ),
                &[
                    Value::Long(total),
                    Value::Long(progress.count),
                    Value::Int(index),
                    Value::Int(per_file),
                    Value::Int(written),
                ],
            )?;
        }
        Ok(0)
    }
}
