//! Gather complete inputs in order, keeping the first header.
use crate::helpers::{hts_records::AlignmentIo, lifecycle::log};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, refuse_input};
use ruhtsjdk::htsjdk::samtools::{BamFileIoUtils, SamReader, SamReaderFactory, util::IOUtil};
use std::path::{Path, PathBuf};

#[derive(Default)]
pub struct GatherBamFiles;

#[allow(non_snake_case)]
impl GatherBamFiles {
    pub fn doWork(inputs: &[String], output: &str, io: &AlignmentIo) -> NativeResult<()> {
        let files = IOUtil::unrollFiles(inputs, &[".bam", ".sam", ".cram"])?;
        let names = files
            .iter()
            .map(|p| p.to_str().ok_or("Non-UTF8 input path"))
            .collect::<Result<Vec<_>, _>>()?;
        check_files(&names, Some(output))?;
        if Self::determineBlockCopyingStatus(&files) {
            if io.index {
                refuse_input(&names, Path::new(output).with_extension("bai"))?;
            }
            // If the index cannot be written, only the indexing thread fails, and the command goes on.
            BamFileIoUtils::gatherWithBlockCopying(&files, output, io.index, io.md5)?;
        } else {
            io.refuse_input(&names, output)?;
            Self::gatherNormally(&names, output, io)?;
        }
        Ok(())
    }
    fn determineBlockCopyingStatus(inputs: &[PathBuf]) -> bool {
        inputs.iter().all(|p| BamFileIoUtils::isBamFile(Some(p)))
    }
    fn gatherNormally(inputs: &[&str], output: &str, io: &AlignmentIo) -> NativeResult<()> {
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(io.stringency()?);
        factory.referenceSequenceNullable(io.reference.as_deref())?;
        let header = factory.getFileHeader(inputs.first().ok_or("No input files")?)?;
        let mut writer = io.writer(header, true, output)?;
        for input in inputs {
            log("GatherBamFiles").infoLazy(|| {
                let path = rupicard_jdk::java::io::file::absolute(std::path::Path::new(input))
                    .unwrap_or_else(|_| (*input).to_owned());
                format!("Gathering {path}")
            });
            let mut reader = io.reader(input)?;
            for item in reader.iterator()? {
                writer.addAlignment(item?)?;
            }
            let _ = reader.close();
        }
        writer.close()?;
        Ok(())
    }
}

#[test]
fn block_copy_requires_all_bam_names() {
    let mut files = vec![PathBuf::from("a.bam"), PathBuf::from("b.bam")];
    assert!(GatherBamFiles::determineBlockCopyingStatus(&files));
    files.push(PathBuf::from("c.sam"));
    assert!(!GatherBamFiles::determineBlockCopyingStatus(&files));
}

#[test]
fn a_null_stringency_fails_at_the_first_header() {
    let folder = std::env::temp_dir().join(format!("gather-{}", std::process::id()));
    std::fs::create_dir_all(&folder).unwrap();
    let (input, output) = (folder.join("a.sam"), folder.join("o.bam"));
    std::fs::write(&input, "@HD\tVN:1.6\n").unwrap();
    let run = |policy: &str| {
        let policy = policy.to_owned();
        let io = AlignmentIo {
            policy,
            ..Default::default()
        };
        let inputs = [input.to_str().unwrap().to_owned()];
        let result = GatherBamFiles::doWork(&inputs, output.to_str().unwrap(), &io);
        (result.map_err(|e| e.to_string()), output.exists())
    };
    let results = [run("null"), run("LENIENT")];
    std::fs::remove_dir_all(&folder).unwrap();
    let message = "null validationStringency not allowed".to_owned();
    assert_eq!(results, [(Err(message), false), (Ok(()), true)]);
}
