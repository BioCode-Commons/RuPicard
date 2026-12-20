//! Keep adjacent reads with the same name together at shard boundaries.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::{SamReader, util::IOUtil};
use std::path::Path;

#[derive(Clone, Copy, Debug, Default)]
pub struct SplitSamByNumberOfReads;

#[derive(Clone, Copy, Debug, Default)]
pub struct SplitOptions<'a> {
    pub reads: i32,
    pub files: i32,
    pub total: i64,
    pub prefix: &'a str,
}

#[allow(non_snake_case)]
impl SplitSamByNumberOfReads {
    pub fn doWork(
        input: &str,
        output: &str,
        options: SplitOptions<'_>,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        Self::customCommandLineValidation(options)?;
        check_files(&[input], None)?;
        if options.total == 0 && !Path::new(input).is_file() {
            return Err(
                "If TOTAL_READS_IN_INPUT is not supplied, INPUT cannot be a stream.".into(),
            );
        }
        IOUtil::assertDirectoryIsWritable(output)?;
        let mut reader = io.reader(input)?;
        let ext = reader.r#type()?.fileExtension();
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        let total = if options.total == 0 {
            let mut first = io.reader(input)?;
            let mut count = 0i64;
            for item in first.iterator()? {
                item?;
                count = count.wrapping_add(1);
            }
            let _ = first.close();
            count
        } else {
            options.total
        };
        // Preserve both ceil divisions and Java's double-to-int saturation,
        // including NaN -> 0 for an empty input with a read-count target.
        let files = if options.files != 0 {
            options.files
        } else {
            (total as f64 / f64::from(options.reads)).ceil() as i32
        };
        let per_file = (total as f64 / f64::from(files)).ceil() as i32;
        let open = |index: i32| {
            let prefix = options.prefix.trim_start_matches('/');
            let path = Path::new(output).join(format!("{prefix}_{index:04}.{ext}"));
            let s = path.to_str().ok_or("Non-UTF8 shard path")?;
            io.check(input, s)?;
            // Picard calls makeSAMOrBAMWriter even for a .cram file name.
            io.sam_or_bam_writer(header.clone(), true, s)
        };
        let mut index = 1i32;
        let mut writer = open(index)?;
        let mut written = 0i32;
        let mut last = String::new();
        let mut actual = 0i64;
        for item in reader.iterator()? {
            let record = item?;
            let name = record.getReadName().unwrap_or_default();
            if written >= per_file && last != name {
                writer.close()?;
                index = index.wrapping_add(1);
                writer = open(index)?;
                written = 0;
            }
            last.clear();
            last.push_str(name);
            writer.addAlignment(record)?;
            written = written.wrapping_add(1);
            actual = actual.wrapping_add(1);
        }
        writer.close()?;
        let _ = reader.close();
        if actual != total {
            eprintln!(
                "The totalReads ({total}) provided does not match the reads found in the input file ({actual}). Generated {index} files."
            );
        }
        Ok(())
    }
    pub fn customCommandLineValidation(options: SplitOptions<'_>) -> NativeResult<()> {
        if options.total < 0 {
            return Err(format!(
                "Cannot set TOTAL_READS_IN_INPUT to a number less than 1, found {}.",
                options.total
            )
            .into());
        }
        if options.files <= 1 && options.reads <= 1 {
            return Err(format!("One of SPLIT_TO_N_FILES or SPLIT_TO_N_READS must be greater than 0. Found SPLIT_TO_N_FILES is {} and SPLIT_TO_N_READS is {}.",options.files,options.reads).into());
        }
        Ok(())
    }
}

#[test]
fn split_threshold_follows_picard_validation() {
    for (files, reads, total, ok) in [
        (1, 0, 0, false),
        (0, 1, 0, false),
        (0, 2, 0, true),
        (3, 0, -1, false),
        (2, 0, i64::MAX, true),
    ] {
        assert_eq!(
            SplitSamByNumberOfReads::customCommandLineValidation(SplitOptions {
                files,
                reads,
                total,
                prefix: "shard"
            })
            .is_ok(),
            ok
        );
    }
}
