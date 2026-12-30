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
            check_null_log_output(output, io)?;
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

fn check_null_log_output(output: &str, io: &AlignmentIo) -> NativeResult<()> {
    // BlockCompressedOutputStream logs before writing any BAM data.
    // Never replace a pre-existing destination on this failure path.
    if output.ends_with(".bam") {
        match std::fs::File::create_new(output) {
            Ok(_) => (),
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => (),
            Err(e) => return Err(e.into()),
        }
        return Err(null_log_error().into());
    }
    let fresh = |name: &str| {
        std::fs::symlink_metadata(name).is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
    };
    if !output.ends_with(".sam") || !fresh(output) || (io.md5 && !fresh(&format!("{output}.md5"))) {
        return Err(null_log_error().into());
    }

    Ok(())
}
