//! Port of `picard/sam/GatherBamFiles.java` (owner: T01).

use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SamReader, SamReaderFactory, ValidationStringency,
    util::{BlockCompressedStreamConstants, Md5CalculatingOutputStream},
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::{
    fs::File,
    io::{self, Write},
    path::Path,
};

use crate::helpers::{hts_records as hts, hts_records2 as bam};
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

fn block_stream<T: Transport>(
    ch: &mut Channel<T>,
    inputs: &[String],
    level: i32,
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
        let mut too_large = false;
        let copy = bam::block_copy(ch, level, || {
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
    let file = File::create(output).map_err(|_| {
        match bytes::write_text(ch, bytes::Write::FileWriter, &JavaString::of(output), &[]) {
            Err(f) => wrapped_io(ch, f),
            Ok(()) => Fault::Internal("failed output open succeeded on retry".into()),
        }
    })?;
    if opts.create_md5_file {
        let mut md5 =
            Md5CalculatingOutputStream::new(file, Some(Path::new(&format!("{output}.md5"))));
        block_stream(ch, inputs, opts.compression_level, &mut md5)?;
        md5.close().map_err(|e| {
            hts::exception(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(e.to_string()),
            )
        })
    } else {
        block_stream(ch, inputs, opts.compression_level, file)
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
    let mut writer = bam::writer(ch, header.into(), output, opts, true, true)?;
    let copy = (|| {
        for input in inputs {
            log(ch, CLASS, input, "Gathering %s")?;
            let mut reader = hts::open(ch, input, &opts.validation_stringency)?;
            for record in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let record = record.map_err(|e| hts::read_error(ch, e))?;
                writer
                    .addAlignment(record)
                    .map_err(|e| hts::write_error(ch, e, output))?;
            }
            let _ = reader.close();
        }
        Ok(())
    })();
    if let Err(f) = copy {
        std::mem::forget(writer);
        return Err(f);
    }
    writer.close().map_err(|e| hts::write_error(ch, e, output))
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
