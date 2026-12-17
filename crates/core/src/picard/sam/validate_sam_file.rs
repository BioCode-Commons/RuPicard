//! Port of `picard/sam/ValidateSamFile.java` (owner: T22).

use crate::helpers::{
    hts_fastq::{flag, number},
    hts_records::field,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use ruhtsjdk::htsjdk::samtools::{
    SAMValidationErrorType, SamFileValidator, SamReader, SamReaderFactory, SamReaderFactoryOption,
    SamReaderType, ValidationStringency,
    reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory},
    util::IOUtil,
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};
use std::{
    fs::File,
    io::{self, Write},
    path::Path,
};

const CLASS: &str = "picard.sam.ValidateSamFile";

#[derive(Default)]
pub struct ValidateSamFile;

fn enum_name(value: Value) -> Result<String, Fault> {
    match value {
        Value::Enum { name, .. } => Ok(name.to_string_lossy()),
        _ => Err(Fault::Internal("expected validation enum".into())),
    }
}

fn path<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<Option<JavaString>, Fault> {
    match field(clp, CLASS, key)? {
        Value::HtsPath { raw, .. } => PicardHtsPath::new(raw).to_file(clp.ch).map(Some),
        Value::Null => Ok(None),
        _ => Err(Fault::Internal(format!("expected HtsPath {key}"))),
    }
}

// Picard catches Exception around the entire body and logs only getMessage().
// Keep a library failure separate from a failure of the transport.
enum Failed {
    Message(Option<String>),
    Boundary(Fault),
}
impl From<Fault> for Failed {
    fn from(f: Fault) -> Self {
        Self::Boundary(f)
    }
}

impl<T: Transport> Program<T> for ValidateSamFile {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let check = flag(clp, CLASS, "VALIDATE_INDEX")?;
        let policy = enum_name(field(clp, CLASS, "INDEX_VALIDATION_STRINGENCY")?)?;
        if check == (policy == "NONE") {
            return Ok(Some(vec![Some(JavaString::of(&format!(
                "VALIDATE_INDEX and INDEX_VALIDATION_STRINGENCY must be consistent: VALIDATE_INDEX is {check} and INDEX_VALIDATION_STRINGENCY is {policy}"
            )))]));
        }
        Ok(None)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let message = match validate(clp) {
            Ok(code) => return Ok(code),
            Err(Failed::Message(s)) => s.as_deref().map(JavaString::of),
            Err(Failed::Boundary(Fault::Thrown(t)))
                if runtime::token_instanceof(clp.ch, t.id, "java.lang.Exception")? =>
            {
                runtime::token_release(clp.ch, t.id)?;
                t.message().cloned()
            }
            Err(Failed::Boundary(f)) => return Err(f),
        };
        runtime::log(
            clp.ch,
            CLASS,
            Level::Error,
            None,
            &[message.map_or(Value::Null, Value::Str)],
        )?;
        Ok(-1)
    }
}

// PrintWriter suppresses I/O errors after the initial open. Verbose diagnostics
// are flushed one at a time, including those preceding an exception.
struct Report(Box<dyn Write>);
impl Write for Report {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let _ = self.0.write_all(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        let _ = self.0.flush();
        Ok(())
    }
}

fn validate<T: Transport>(clp: &mut Clp<'_, T>) -> Result<i32, Failed> {
    let input = path(clp, "INPUT")?
        .ok_or_else(|| Fault::Internal("missing INPUT".into()))?
        .to_string_lossy();
    IOUtil::assertFileIsReadable(&input)
        .map_err(|e| Failed::Message(Some(e.getMessage().into())))?;
    let reference = clp
        .reference_sequence
        .as_ref()
        .map(JavaString::to_string_lossy);
    let mut fasta = if let Some(r) = &reference {
        bytes::assert_file_is_readable(clp.ch, &JavaString::of(r))?;
        Some(
            ReferenceSequenceFileFactory::getReferenceSequenceFile(r)
                .map_err(|e| Failed::Message(e.getMessage().map(str::to_owned)))?,
        )
    } else {
        runtime::log(
            clp.ch,
            CLASS,
            Level::Warning,
            None,
            &[Value::str(
                "NM validation cannot be performed without the reference. All other validations will still occur.",
            )],
        )?;
        clp.ch.flush()?;
        None
    };
    let mut out = Report(match path(clp, "OUTPUT")? {
        Some(name) => Box::new(
            File::create(name.to_string_lossy())
                .map_err(|_| bytes::nio_output_open_error(clp.ch, &name))?,
        ),
        None => Box::new(io::stdout()),
    });

    let mut factory = SamReaderFactory::makeDefault();
    let mut reader = factory
        .referenceSequenceNullable(reference.as_deref().map(Path::new))
        .and_then(|f| {
            f.setValidationStringency(ValidationStringency::SILENT)
                .enable([SamReaderFactoryOption::VALIDATE_CRC_CHECKSUMS])
                .openPath(&input)
        })
        .map_err(|e| Failed::Message(e.getMessage()))?;
    let kind = reader
        .r#type()
        .map_err(|e| Failed::Message(e.getMessage()))?;
    let index = matches!(kind, SamReaderType::BAM_TYPE | SamReaderType::BAM_CSI_TYPE)
        && flag(clp, CLASS, "VALIDATE_INDEX")?;
    factory
        .setOption(SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES, index)
        .reapplyOptions(&mut reader)
        .map_err(|e| Failed::Message(e.getMessage()))?;

    let Value::List(items) = field(clp, CLASS, "IGNORE")? else {
        return Err(Fault::Internal("expected IGNORE list".into()).into());
    };
    let ignored = items
        .into_iter()
        .map(|v| SAMValidationErrorType::valueOf(&enum_name(v)?).map_err(Fault::Internal))
        .collect::<Result<Vec<_>, _>>()?;
    let skip = flag(clp, CLASS, "SKIP_MATE_VALIDATION")?;
    let bisulfite = flag(clp, CLASS, "IS_BISULFITE_SEQUENCED")?;
    let warnings = flag(clp, CLASS, "IGNORE_WARNINGS")?;
    let summary = enum_name(field(clp, CLASS, "MODE")?)? == "SUMMARY";
    let max_files = number(clp, CLASS, "MAX_OPEN_TEMP_FILES")?
        .ok_or_else(|| Fault::Internal("missing MAX_OPEN_TEMP_FILES".into()))?;
    let limit = if summary {
        0
    } else {
        number(clp, CLASS, "MAX_OUTPUT")?
            .ok_or_else(|| Fault::Internal("missing MAX_OUTPUT".into()))?
    };

    let mut buffer = Vec::new();
    let sink: &mut dyn Write = if summary { &mut buffer } else { &mut out };
    // Replace this constructor with the progress attachment when the pin moves.
    let mut validator = SamFileValidator::new(sink, max_files);
    validator.setErrorsToIgnore(ignored);
    validator.setSkipMateValidation(skip);
    validator.setBisulfiteSequenced(bisulfite);
    validator.setIgnoreWarnings(warnings);
    validator.setVerbose(!summary, limit);
    // Picard always selects exhaustive when enabled, even for LESS_EXHAUSTIVE.
    validator.setValidateIndex(index);
    validator
        .validateBamFileTermination(&input)
        .map_err(|e| Failed::Message(e.getMessage()))?;
    let source = fasta
        .as_mut()
        .map(|r| r.as_mut() as &mut dyn ReferenceSequenceFile);
    let result = if summary {
        validator.validateSamFileSummary(&mut reader, source)
    } else {
        validator.validateSamFileVerbose(&mut reader, source)
    };
    let errors = validator.getNumErrors();
    let warnings = validator.getNumWarnings();
    drop(validator);
    if summary {
        // Only the bounded histogram goes through the JVM. On failure HTSJDK
        // can instead have flushed a SAMFormatException line.
        if matches!(result, Ok(false)) {
            let text = String::from_utf8_lossy(&buffer);
            let rows = text
                .lines()
                .filter(|s| s.starts_with("ERROR:") || s.starts_with("WARNING:"))
                .map(|s| {
                    s.split_once('\t')
                        .and_then(|(k, v)| Some((k, v.parse::<f64>().ok()?)))
                        .ok_or_else(|| Fault::Internal("invalid validator histogram".into()))
                })
                .collect::<Result<Vec<_>, _>>()?;
            buffer = runtime::string_histogram(clp.ch, "Error Type", "Count", &rows)?.into_bytes();
        }
        let _ = out.write_all(&buffer);
    }
    let _ = out.flush();
    let success = result.map_err(|e| Failed::Message(e.getMessage()))?;
    match (success, errors == 0, warnings > 0) {
        (true, _, _) => Ok(0),
        (false, true, true) => Ok(1),
        (false, false, true) => Ok(2),
        (false, false, false) => Ok(3),
        (false, true, false) => Err(Failed::Message(Some(
            "SAM file validation fails without warnings or errors.".into(),
        ))),
    }
}
