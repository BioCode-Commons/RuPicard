use super::abstract_alignment_merger::AbstractAlignmentMerger;
use crate::helpers::hts_records::{self as hts, AlignmentIo, OnInputError};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::SamReader;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_jdk::java::lang::throwable::JavaException;
const CLASS: &str = "picard.sam.CleanSam";
#[derive(Clone, Copy, Debug, Default)]
pub struct CleanSam;

#[allow(non_snake_case)]
impl CleanSam {
    pub fn doWork(input: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        Self::clean::<false>(input, output, io)
            .map_err(|e| hts::alignment_error(e, io.md5.then_some(output)))
    }

    #[doc(hidden)]
    pub fn doWorkWithNullLog(input: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        Self::clean::<true>(input, output, io)
            .map_err(|e| hts::alignment_error(e, io.md5.then_some(output)))
    }

    fn clean<const NULL_LOG: bool>(
        input: &str,
        output: &str,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        io.check_conversion(input, output)?;
        let mut config = io.clone();
        if config.policy == "STRICT" {
            config.policy = "LENIENT".to_owned();
        }
        let mut reader = config.reader(input)?;
        let header = reader.getSharedFileHeader().ok_or("Missing SAM header")?;
        if NULL_LOG {
            check_null_log_output(output)?;
        }
        if config.policy == "SILENT"
            && input.ends_with(".bam")
            && output.ends_with(".bam")
            && std::fs::metadata(input).is_ok_and(|m| m.is_file())
        {
            reader.prepare_packed_bam_scan(usize::from(hts::threads().saturating_sub(1).min(2)));
        }
        let writer = io.stream_output(input, output, header);
        let mut iter = None;
        writer.write(OnInputError::PipelineAbandon, |emit| {
            let scan = iter.insert(reader.iterator()?);
            for (i, record) in scan.by_ref().enumerate() {
                let mut rec = record?;
                AbstractAlignmentMerger::createNewCigarsIfMapsOffEndOfReference(&mut rec)?;
                if rec.getReadUnmappedFlag() && rec.getMappingQuality() != 0 {
                    rec.setMappingQuality(0);
                }
                emit(rec)?;
                // Java invokes ProgressLogger.record after addAlignment.
                if NULL_LOG && i == 999_999 {
                    return Err(null_log_error().into());
                }
            }
            Ok(())
        })?;
        drop(iter);
        let _ = reader.close();
        Ok(())
    }
}
impl<T: Transport> Program<T> for CleanSam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = hts::paths(clp, CLASS)?;
        let io = AlignmentIo::from_clp(clp)?;

        Self::doWork(&input, &output, &io)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}

fn null_log_error() -> JavaException {
    const MESSAGE: &str = concat!(
        r#"Cannot invoke "htsjdk.samtools.util.Log$LogLevel.ordinal()" because "#,
        r#""htsjdk.samtools.util.Log.globalLogLevel" is null"#,
    );
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(MESSAGE.into()),
    }
}

fn check_null_log_output(output: &str) -> NativeResult<()> {
    // The BAM writer opens/truncates the destination before the block stream
    // logs. check_conversion has already protected input/reference aliases.
    if output.ends_with(".bam") {
        std::fs::File::create(output)?;
        return Err(null_log_error().into());
    }
    // A SAM writer does not log merely because a destination or MD5 already
    // exists. Its ordinary writer owns overwrites, sidecars and close errors.
    // Unknown extensions warn before opening their fallback BAM writer.
    if !output.ends_with(".sam") {
        return Err(null_log_error().into());
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{
        fs,
        path::PathBuf,
        sync::atomic::{AtomicUsize, Ordering},
    };

    const SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\nr1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
    struct Fixture(PathBuf);
    impl Fixture {
        fn new() -> Self {
            static NEXT: AtomicUsize = AtomicUsize::new(0);
            let dir = std::env::temp_dir().join(format!(
                "clean-null-log-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            fs::create_dir(&dir).unwrap();
            fs::write(dir.join("input.sam"), SAM).unwrap();
            Self(dir)
        }
    }
    impl Drop for Fixture {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn null_log_overwrites_sam_and_md5_but_opens_bam_before_failure() {
        let f = Fixture::new();
        let input = f.0.join("input.sam");
        for existing in [false, true] {
            let output = f.0.join(format!("output-{existing}.sam"));
            let md5 = PathBuf::from(format!("{}.md5", output.display()));
            if existing {
                fs::write(&output, "SENTINEL").unwrap();
                fs::write(&md5, "OLD_MD5").unwrap();
            }
            let io = AlignmentIo {
                md5: true,
                ..AlignmentIo::default()
            };
            CleanSam::doWorkWithNullLog(input.to_str().unwrap(), output.to_str().unwrap(), &io)
                .unwrap();
            assert_eq!(fs::read_to_string(&output).unwrap(), SAM);
            let digest = fs::read_to_string(md5).unwrap();
            assert_eq!(digest.len(), 32);
            assert!(digest.bytes().all(|b| b.is_ascii_hexdigit()));
            let bam = f.0.join(format!("output-{existing}.bam"));
            if existing {
                fs::write(&bam, "SENTINEL").unwrap();
            }
            let error =
                CleanSam::doWorkWithNullLog(input.to_str().unwrap(), bam.to_str().unwrap(), &io)
                    .unwrap_err();
            assert_eq!(error.to_string(), null_log_error().to_string());
            assert_eq!(fs::metadata(&bam).unwrap().len(), 0);
            assert!(!PathBuf::from(format!("{}.md5", bam.display())).exists());
        }
        assert_eq!(fs::read_to_string(input).unwrap(), SAM);
    }

    #[test]
    fn null_log_keeps_input_and_sidecar_alias_protection() {
        let f = Fixture::new();
        let input = f.0.join("input.sam");
        let output = f.0.join("alias.sam");
        fs::hard_link(&input, &output).unwrap();
        assert!(
            CleanSam::doWorkWithNullLog(
                input.to_str().unwrap(),
                output.to_str().unwrap(),
                &AlignmentIo::default()
            )
            .is_err()
        );
        let output = f.0.join("new.sam");
        fs::hard_link(&input, format!("{}.md5", output.display())).unwrap();
        let io = AlignmentIo {
            md5: true,
            ..AlignmentIo::default()
        };
        assert!(
            CleanSam::doWorkWithNullLog(input.to_str().unwrap(), output.to_str().unwrap(), &io)
                .is_err()
        );
        assert!(!output.exists());
        assert_eq!(fs::read_to_string(input).unwrap(), SAM);
    }
}
