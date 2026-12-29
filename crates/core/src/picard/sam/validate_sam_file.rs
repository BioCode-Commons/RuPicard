//! Port of picard/sam/ValidateSamFile.java (owner: T22).
use crate::helpers::{arguments::Late, exceptions, lifecycle::log};
use crate::picard::{
    cmdline::command_line_program::{NativeResult, refuse_input},
    util::graph_utils::map_order,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMTagValue, SAMValidationErrorType, SamFileValidator, SamReader,
    SamReaderFactory, SamReaderFactoryOption, SamReaderType, SamValidationHooks,
    ValidationStringency,
    reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory},
    util::{IOUtil, Log},
};
use rupicard_jdk::java::lang::double::floatToString;
use std::{
    fs::File,
    io::{self, Write},
    path::PathBuf,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReturnTypes(i32);
impl ReturnTypes {
    pub const FAILED: Self = Self::new(-1);
    pub const SUCCESSFUL: Self = Self::new(0);
    pub const WARNINGS: Self = Self::new(1);
    pub const ERRORS_WARNINGS: Self = Self::new(2);
    pub const ERRORS: Self = Self::new(3);
    pub const fn new(value: i32) -> Self {
        Self(value)
    }
    pub const fn value(&self) -> i32 {
        self.0
    }
}

pub struct ValidateSamFile {
    /// A path of another file system fails where Picard opens it, and `doWork` catches that.
    pub input: Option<Late<PathBuf>>,
    pub output: Option<Late<PathBuf>>,
    pub reference: Option<PathBuf>,
    /// `MODE == SUMMARY`. A null is neither mode.
    pub summary: Option<bool>,
    pub ignore: Vec<SAMValidationErrorType>,
    pub max_output: Option<i32>,
    pub ignore_warnings: bool,
    pub validate_index: bool,
    pub index_validation_stringency: String,
    pub bisulfite: bool,
    pub max_temp_files: i32,
    pub skip_mate: bool,
}

#[allow(non_snake_case)]
impl ValidateSamFile {
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let check = self.validate_index;
        let policy = &self.index_validation_stringency;
        (check==(policy=="NONE")).then(||vec![format!("VALIDATE_INDEX and INDEX_VALIDATION_STRINGENCY must be consistent: VALIDATE_INDEX is {check} and INDEX_VALIDATION_STRINGENCY is {policy}")])
    }
    pub fn ignored(names: &[String]) -> NativeResult<Vec<SAMValidationErrorType>> {
        names
            .iter()
            .map(|name| {
                SAMValidationErrorType::valueOf(name)
                    .map_err(|_| format!("ERROR: '{name}' is not a valid value for Type.").into())
            })
            .collect()
    }
    /// Picard catches every Exception here, but no Error.
    pub fn doWork(&mut self) -> NativeResult<i32> {
        // Picard opens OUTPUT before it reads them.
        if let Some(Ok(output)) = &self.output {
            let input = self.input.iter().flatten();
            refuse_input(input.chain(&self.reference), output)?;
        }
        match self.validate() {
            Ok(result) => Ok(result.value()),
            Err(e) if exceptions::is_instance(&*e, "java.lang.Error") => Err(e),
            Err(e) => {
                let message = exceptions::of(&*e).getMessage();
                let message = message.map_or_else(|| "null".into(), |text| text.to_string());
                log("ValidateSamFile").error([message]);
                Ok(ReturnTypes::FAILED.value())
            }
        }
    }
    fn validate(&mut self) -> NativeResult<ReturnTypes> {
        let null =
            r#"Cannot invoke "picard.nio.PicardHtsPath.toPath()" because "this.INPUT" is null"#;
        let input = &self.input.clone().ok_or(null)??;
        IOUtil::assertFileIsReadable(input)?;
        let mut fasta = if let Some(path) = &self.reference {
            IOUtil::assertFileIsReadable(path)?;
            Some(ReferenceSequenceFileFactory::getReferenceSequenceFile(
                IOUtil::absolutePath(path)?,
            )?)
        } else {
            Log::getInstance("ValidateSamFile").warn([
                "NM validation cannot be performed without the reference. All other validations will still occur.",
            ]);
            None
        };
        let mut out = Report(match self.output.clone().transpose()? {
            Some(p) => {
                // PicardHtsPath makes the path absolute, and the message shows it.
                let p = IOUtil::absolutePath(p)?;
                Box::new(
                    File::create(&p).map_err(|e| exceptions::nio_file(&p.to_string_lossy(), &e))?,
                )
            }
            None => Box::new(crate::helpers::lifecycle::system_out()),
        });
        let mut factory = SamReaderFactory::makeDefault();
        let mut reader = factory
            .referenceSequenceNullable(self.reference.as_deref())?
            .setValidationStringency(ValidationStringency::SILENT)
            .enable([SamReaderFactoryOption::VALIDATE_CRC_CHECKSUMS])
            .openPath(input)?;
        if !matches!(
            reader.r#type()?,
            SamReaderType::BAM_TYPE | SamReaderType::BAM_CSI_TYPE
        ) {
            self.validate_index = false;
        }
        factory
            .setOption(
                SamReaderFactoryOption::CACHE_FILE_BASED_INDEXES,
                self.validate_index,
            )
            .reapplyOptions(&mut reader)?;
        let mut validator = SamFileValidator::newWithHooks(&mut out, self.max_temp_files, Hooks);
        validator.setErrorsToIgnore(self.ignore.iter().copied());
        validator.setSkipMateValidation(self.skip_mate);
        validator.setBisulfiteSequenced(self.bisulfite);
        validator.setIgnoreWarnings(self.ignore_warnings);
        let summary = self.summary == Some(true);
        let limit = if summary {
            0
        } else {
            self.max_output.ok_or(
                r#"Cannot invoke "java.lang.Integer.intValue()" because "this.MAX_OUTPUT" is null"#,
            )?
        };
        validator.setVerbose(!summary, limit);
        // ValidateSamFile requests EXHAUSTIVE even when LESS_EXHAUSTIVE was specified.
        if self.validate_index {
            validator.setValidateIndex(true);
        }
        if IOUtil::isRegularPath(input) {
            validator.validateBamFileTermination(input)?;
        }
        let source = fasta
            .as_mut()
            .map(|r| r.as_mut() as &mut dyn ReferenceSequenceFile);
        let null = r#"Cannot invoke "picard.sam.ValidateSamFile$Mode.ordinal()" because "this.MODE" is null"#;
        let result = if self.summary.ok_or(null)? {
            validator.validateSamFileSummary(&mut reader, source)?
        } else {
            validator.validateSamFileVerbose(&mut reader, source)?
        };
        let errors = validator.getNumErrors();
        let warnings = validator.getNumWarnings();
        drop(validator);
        out.flush()?;
        Ok(match (result, errors == 0, warnings > 0) {
            (true, _, _) => ReturnTypes::SUCCESSFUL,
            (false, true, true) => ReturnTypes::WARNINGS,
            (false, false, true) => ReturnTypes::ERRORS_WARNINGS,
            (false, false, false) => ReturnTypes::ERRORS,
            (false, true, false) => {
                log("ValidateSamFile")
                    .error(["SAM file validation fails without warnings or errors."]);
                ReturnTypes::FAILED
            }
        })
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

struct Hooks;
impl SamValidationHooks for Hooks {
    type Order = ();
    fn pairOrder(&mut self) {}
    fn allow_batches(&self) -> bool {
        true
    }
    fn versionList(&mut self) -> io::Result<String> {
        let v = SAMFileHeader::ACCEPTABLE_VERSIONS;
        let strings: Vec<_> = v.iter().map(|s| s.to_string()).collect();
        Ok(map_order(&strings)
            .into_iter()
            .map(|i| v[i])
            .collect::<Vec<_>>()
            .join(", "))
    }
    fn attributeText(&mut self, value: &SAMTagValue) -> io::Result<Option<String>> {
        Ok(match value {
            SAMTagValue::Float(v) => Some(floatToString(*v)),
            _ => None,
        })
    }
}
