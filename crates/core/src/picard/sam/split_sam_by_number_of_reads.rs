//! Keep adjacent reads with the same name together at shard boundaries.
use crate::helpers::{
    hts_records::AlignmentIo,
    lifecycle::log,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, writable_directory};
use ruhtsjdk::htsjdk::samtools::{FactorySamReader, SAMFileHeader, SamReader, SortOrder};
use std::{ffi::OsStr, path::Path};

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
    ) -> NativeResult<i32> {
        let log = log("SplitSamByNumberOfReads");
        check_files(&[input], None)?;
        if options.total == 0 && !Path::new(input).is_file() {
            log.errorLazy(|| format!(
                "INPUT is not a regular file: {input}. If TOTAL_READS_IN_INPUT is not supplied, INPUT cannot be a stream."
            ));
            return Ok(1);
        }
        let output = writable_directory(output)?;
        let mut reader = io.reader(input)?;
        let ext = reader.r#type()?.fileExtension();
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        if header.getSortOrder() == SortOrder::coordinate {
            log.warn(["Splitting a coordinate sorted bam may result in invalid bams that do not always contain each read's mate in the same bam."]);
        }
        if let Some(version) = header.getVersion()
            && version != SAMFileHeader::CURRENT_VERSION
        {
            log.warnLazy(|| {
                format!(
                    "Input file's version is {version}, but the current SAM format version is {}. Outputs will be written with current version.",
                    SAMFileHeader::CURRENT_VERSION
                )
            });
        }
        let total = if options.total == 0 {
            let mut first = io.reader(input)?;
            let mut progress =
                progress_logger("SplitSamByNumberOfReads", 1_000_000, "Counted", "records");
            log.info(["First pass traversal to count number of reads is beginning. If number of reads is known, use TOTAL_READS_IN_INPUT to skip first traversal."]);
            for item in first.iterator()? {
                progress.record(&item?)?;
            }
            let _ = first.close();
            log.infoLazy(|| {
                format!(
                    "First pass traversal to count number of reads ended, found {} total reads.",
                    progress.getCount()
                )
            });
            progress.getCount()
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
        let prefix = options.prefix.trim_start_matches('/');
        let name_of = |index: i32| Path::new(output).join(format!("{prefix}_{index:04}.{ext}"));
        // A digest is written when its part is complete. That is too early for the input if
        // another part follows.
        let refuse_digest = |part: &Path| match io.md5 {
            true => io.refuse_input([input], format!("{}.md5", part.display())),
            false => Ok(()),
        };
        // Nothing is written if one of the files will be the input.
        let zero = name_of(0);
        let refused = Self::existing_parts(&zero).filter_map(|index| {
            let path = name_of(index);
            let index_name = path.to_str()?;
            let checked = io.refuse_input([input], &path);
            let checked = checked.and_then(|()| io.refuse_index(&header, index_name, false));
            if let Err(error) = checked {
                return Some((index, error));
            }
            Some((index.wrapping_add(1), refuse_digest(&path).err()?))
        });
        if let Some((index, error)) = refused.min_by_key(|(index, _)| *index)
            && Self::has_part(io.reader(input)?, index, per_file)
        {
            return Err(error);
        }
        let open = |index: i32| {
            let path = name_of(index);
            let s = path.to_str().ok_or("Non-UTF8 shard path")?;
            io.refuse_input([input], s)?;
            // Picard calls makeSAMOrBAMWriter even for a .cram file name.
            io.sam_or_bam_writer(header.clone(), true, s)
        };
        let mut index = 1i32;
        let mut writer = open(index)?;
        let mut written = 0i32;
        let mut last = String::new();
        let mut progress =
            progress_logger("SplitSamByNumberOfReads", 1_000_000, "Processed", "records");
        for item in reader.iterator()? {
            let record = item?;
            let name = record.tryGetReadName()?.unwrap_or_default();
            if written >= per_file && last != name {
                refuse_digest(&name_of(index))?;
                writer.close()?;
                index = index.wrapping_add(1);
                writer = open(index)?;
                written = 0;
            }
            last.clear();
            last.push_str(name);
            progress.addAndRecord(record, |record| writer.addAlignment(record))?;
            written = written.wrapping_add(1);
        }
        writer.close()?;
        let _ = reader.close();
        let actual = progress.getCount();
        if actual != total {
            log.warnLazy(|| format!(
                "The totalReads ({total}) provided does not match the reads found in the input file ({actual}). Files may not be split evenly or number of files may not match what was requested. There were {index} files generated each with around {per_file} reads except the last file which contained {written} reads."
            ));
        }
        Ok(0)
    }
    /// The numbers of the parts, or of files beside them, that are already in the directory. `zero`
    /// is the name of part 0. A directory that cannot be read has none: then only the comparisons
    /// before a part is opened and before its digest is written protect the input.
    fn existing_parts(zero: &Path) -> impl Iterator<Item = i32> {
        let name = zero.file_name().and_then(OsStr::to_str).unwrap_or_default();
        let start = name.rsplit_once("0000").map_or(name, |(start, _)| start);
        let start = start.to_owned();
        let files = zero.parent().and_then(|dir| dir.read_dir().ok());
        files
            .into_iter()
            .flatten()
            .flatten()
            .filter_map(move |file| {
                let name = file.file_name();
                let rest = name.to_str()?.strip_prefix(&start)?;
                let digits = rest.bytes().take_while(u8::is_ascii_digit).count();
                rest[..digits].parse().ok().filter(|index| *index > 0)
            })
    }
    /// Whether the command reaches this part. It stops at a record that cannot be read.
    fn has_part(mut reader: FactorySamReader<'_>, part: i32, per_file: i32) -> bool {
        let Ok(records) = reader.iterator() else {
            return part == 1;
        };
        let (mut current, mut written, mut last) = (1, 0, String::new());
        for record in records {
            if current >= part {
                break;
            }
            let Ok(record) = record else { break };
            let Ok(name) = record.tryGetReadName() else {
                break;
            };
            let name = name.unwrap_or_default();
            if written >= per_file && last != name {
                current += 1;
                written = 0;
            }
            last.clear();
            last.push_str(name);
            written = written.wrapping_add(1);
        }
        current >= part
    }
    pub fn customCommandLineValidation(options: SplitOptions<'_>) -> Option<Vec<String>> {
        if options.total < 0 {
            return Some(vec![format!(
                "Cannot set TOTAL_READS_IN_INPUT to a number less than 1, found {}.",
                options.total
            )]);
        }
        if options.files <= 1 && options.reads <= 1 {
            return Some(vec![format!(
                "One of SPLIT_TO_N_FILES or SPLIT_TO_N_READS must be greater than 0. Found SPLIT_TO_N_FILES is {} and SPLIT_TO_N_READS is {}.",
                options.files, options.reads
            )]);
        }
        None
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
            .is_none(),
            ok
        );
    }
}

#[test]
fn a_digest_replaces_the_input_only_after_the_last_part() {
    use std::{fs::Permissions, os::unix::fs::PermissionsExt};
    let dir = std::env::temp_dir().join(format!("rupicard-split-digest-{}", std::process::id()));
    let sam: String = ["a", "b", "c", "d"]
        .map(|name| format!("{name}\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\n"))
        .concat();
    let options = SplitOptions {
        files: 2,
        reads: 0,
        total: 4,
        prefix: "p",
    };
    // The last directory cannot be listed. The first part is left there.
    for (part, md5, mode, works) in [
        (1, true, 0o700, false),
        (2, true, 0o700, true),
        (1, false, 0o700, true),
        (1, true, 0o300, false),
    ] {
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join(format!("p_000{part}.sam.md5"));
        std::fs::write(&input, &sam).unwrap();
        let set_mode = |mode| std::fs::set_permissions(&dir, Permissions::from_mode(mode)).unwrap();
        set_mode(mode);
        let io = AlignmentIo {
            md5,
            ..Default::default()
        };
        let (input, output) = (input.to_str().unwrap(), dir.to_str().unwrap());
        let result = SplitSamByNumberOfReads::doWork(input, output, options, &io);
        set_mode(0o700);
        assert_eq!(result.is_ok(), works, "part {part}, MD5 {md5}");
        if works {
            let last = std::fs::read_to_string(dir.join("p_0002.sam")).unwrap();
            assert!(last.contains("\nd\t"));
        } else {
            assert_eq!(std::fs::read_to_string(input).unwrap(), sam);
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
