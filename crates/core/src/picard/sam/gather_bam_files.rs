//! Port of `picard/sam/GatherBamFiles.java` (owner: T01).

use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SamReader, SamReaderFactory, StreamInflatingIndexingOutputStream,
    ValidationStringency,
    util::{
        BlockCompressedInputStream, BlockCompressedStreamConstants, FileTermination,
        Md5CalculatingOutputStream,
    },
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::{
    fs::File,
    io::{self, Read, Seek, SeekFrom, Write},
    path::Path,
};

use crate::helpers::{hts_records as hts, hts_records2 as bam, hts_svc};
use crate::picard::cmdline::command_line_program::{Clp, CommonArguments, Program};
use crate::picard::picard_exception::throwable_from;

const CLASS: &str = "picard.sam.GatherBamFiles";

#[derive(Default)]
pub struct GatherBamFiles;

fn log<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    input: &str,
    fmt: &str,
) -> Result<(), Fault> {
    let path = runtime::file_absolute_path(ch, &JavaString::of(input))?;
    let message = runtime::format(ch, fmt, &[Value::Str(path)])?;
    runtime::log(
        ch,
        class,
        runtime::Level::Info,
        None,
        &[Value::Str(message)],
    )?;
    ch.flush()
}

fn wrapped_io<T: Transport>(ch: &mut Channel<T>, cause: Fault) -> Fault {
    let Fault::Thrown(token) = cause else {
        return cause;
    };
    let fault = throwable_from(ch, "htsjdk.samtools.util.RuntimeIOException", &token);
    match runtime::token_release(ch, token.id) {
        Ok(()) => fault,
        Err(f) => f,
    }
}

fn transfer_error<T: Transport>(ch: &mut Channel<T>, e: io::Error) -> Fault {
    if e.kind() == io::ErrorKind::FileTooLarge {
        let cause = hts::exception(ch, "java.io.IOException", Some("File too large".into()));
        return wrapped_io(ch, cause);
    }
    hts::exception(
        ch,
        "htsjdk.samtools.util.RuntimeIOException",
        Some(e.to_string()),
    )
}

// Keep the first BAM intact. Each later BAM contributes one recompressed
// partial block and then all complete members except a terminal empty block.
fn append<T: Transport>(
    ch: &mut Channel<T>,
    input: &str,
    level: i32,
    stream: &mut dyn Write,
) -> Result<(), Fault> {
    let mut file = File::open(input).map_err(|e| hts::read_error(ch, e.into()))?;
    let term = BlockCompressedInputStream::checkTerminationChannel(&mut file)
        .map_err(|e| hts::read_error(ch, e.into()))?;
    let skip = match term {
        FileTermination::DEFECTIVE => {
            let uri = runtime::hts_path_uri_string(ch, &JavaString::of(input))?
                .ok_or_else(|| Fault::Internal("missing input URI".into()))?;
            return Err(hts::exception(
                ch,
                "htsjdk.samtools.SAMException",
                Some(format!(
                    "{uri} does not have a valid GZIP block at the end of the file."
                )),
            ));
        }
        FileTermination::HAS_TERMINATOR_BLOCK => {
            BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK.len() as u64
        }
        FileTermination::HAS_HEALTHY_LAST_BLOCK => 0,
    };
    let (tail, pos) = hts_svc::header_tail(ch, input)?;
    hts_svc::compress(ch, level, stream, &tail, transfer_error)?;
    file.seek(SeekFrom::Start(pos))
        .map_err(|e| hts::read_error(ch, e.into()))?;
    let len = file
        .metadata()
        .map_err(|e| hts::read_error(ch, e.into()))?
        .len();
    let count = len.saturating_sub(skip).saturating_sub(pos);
    io::copy(&mut file.take(count), stream).map_err(|e| transfer_error(ch, e))?;
    Ok(())
}

fn block_stream<T: Transport>(
    ch: &mut Channel<T>,
    inputs: &[String],
    opts: &CommonArguments,
    mut stream: impl Write,
) -> Result<(), Fault> {
    for (i, input) in inputs.iter().enumerate() {
        log(
            ch,
            "htsjdk.samtools.BamFileIoUtils",
            input,
            "Block copying %s ...",
        )?;
        // Copy all members of the first input. Subsequent inputs recompress
        // only the tail of the member containing the end of their header.
        if i != 0 && !opts.use_jdk_deflater {
            append(ch, input, opts.compression_level, &mut stream)?;
            continue;
        }
        let mut too_large = false;
        let copy = bam::block_copy(ch, opts.compression_level, || {
            let result = BamFileIoUtils::blockCopyBamFile(input, &mut stream, i != 0, true);
            if result
                .as_ref()
                .is_err_and(|e| e.kind() == io::ErrorKind::FileTooLarge)
            {
                too_large = true;
                Ok(())
            } else {
                result
            }
        });
        copy?;
        if i == 1 {
            hts::log_deflater(ch)?;
        }
        if too_large {
            let cause = hts::exception(ch, "java.io.IOException", Some("File too large".into()));
            return Err(wrapped_io(ch, cause));
        }
    }
    stream
        .write_all(&BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK)
        .map_err(|e| {
            hts::exception(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(e.to_string()),
            )
        })
}

fn blocks<T: Transport>(
    ch: &mut Channel<T>,
    inputs: &[String],
    output: &str,
    opts: &CommonArguments,
) -> Result<(), Fault> {
    // The block path uses FileOutputStream. FileWriter requests that open
    // through the existing service only if the native create itself failed.
    let mut file = File::create(output).map_err(|_| {
        match bytes::write_text(ch, bytes::Write::FileWriter, &JavaString::of(output), &[]) {
            Err(f) => wrapped_io(ch, f),
            Ok(()) => Fault::Internal("failed output open succeeded on retry".into()),
        }
    })?;
    // Keep the per-input JVM log and compressor choice in block_stream.
    // Index the exact bytes delivered to the output, including header tails.
    let copy = |ch: &mut Channel<T>, dest: &mut dyn Write| {
        if opts.create_index {
            let path = Path::new(output).with_extension("bai");
            let mut index = StreamInflatingIndexingOutputStream::new(dest, path)
                .map_err(|e| transfer_error(ch, e))?;
            block_stream(ch, inputs, opts, &mut index)?;
            index.close().map_err(|e| transfer_error(ch, e))
        } else {
            block_stream(ch, inputs, opts, dest)
        }
    };
    if opts.create_md5_file {
        let mut md5 =
            Md5CalculatingOutputStream::new(file, Some(Path::new(&format!("{output}.md5"))));
        copy(ch, &mut md5)?;
        md5.close().map_err(|e| {
            hts::exception(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(e.to_string()),
            )
        })
    } else {
        copy(ch, &mut file)
    }
}

fn records<T: Transport>(
    ch: &mut Channel<T>,
    inputs: &[String],
    output: &str,
    opts: &CommonArguments,
) -> Result<(), Fault> {
    let policy =
        ValidationStringency::valueOf(&opts.validation_stringency).map_err(Fault::Internal)?;
    let header = SamReaderFactory::makeDefault()
        .setValidationStringency(policy)
        .getFileHeader(&inputs[0])
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
    let mut writer = hts::writer_with_header(ch, header.into(), output, opts)?;
    let copy = writer.pipeline(ch, output, opts, |ch, writer| {
        for input in inputs {
            writer.sync(ch, output)?;
            log(ch, CLASS, input, "Gathering %s")?;
            let mut reader = hts::pipeline_reader(ch, input, &opts.validation_stringency)?;
            for record in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let mut record = record.map_err(|e| hts::read_error(ch, e))?;
                writer.add(ch, &mut record, output)?;
            }
            let _ = reader.close();
        }
        Ok(())
    });
    if let Err(f) = copy {
        writer.abandon(ch)?;
        return Err(f);
    }
    writer.close(ch, output)
}

impl<T: Transport> Program<T> for GatherBamFiles {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        // Direct paths only. List expansion stays on stock under REMOTE.
        let opts = hts::common(clp)?;
        let Value::List(files) = hts::field(clp, CLASS, "INPUT")? else {
            return Err(Fault::Internal("missing INPUT list".into()));
        };
        let inputs = files
            .into_iter()
            .map(|v| match v {
                Value::File(path) => path
                    .to_string_exact()
                    .ok_or_else(|| Fault::Internal("invalid input path".into())),
                _ => Err(Fault::Internal("non-file INPUT".into())),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let output = hts::file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &JavaString::of(&output))?;
        if inputs
            .iter()
            .all(|i| BamFileIoUtils::isBamFile(Some(Path::new(i))))
        {
            blocks(clp.ch, &inputs, &output, &opts)?;
        } else {
            records(clp.ch, &inputs, &output, &opts)?;
        }
        Ok(0)
    }
}
