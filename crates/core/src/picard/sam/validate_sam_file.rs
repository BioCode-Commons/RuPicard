//! Port of picard/sam/ValidateSamFile.java (owner: T22).
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    util::graph_utils::{map_order, map_order_with_capacity},
};
use ruhtsjdk::htsjdk::samtools::{
    PairInfoOrder, SAMFileHeader, SAMTagValue, SAMValidationErrorType, SamFileValidator, SamReader,
    SamReaderFactory, SamReaderFactoryOption, SamReaderType, SamValidationHooks,
    ValidationStringency,
    reference::{ReferenceSequenceFile, ReferenceSequenceFileFactory},
    util::IOUtil,
};
use rupicard_jdk::java::{
    lang::{double::floatToString, j_str::JStr},
    util::hash_map::StringValueMap,
};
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
    pub input: PathBuf,
    pub output: Option<PathBuf>,
    pub reference: Option<PathBuf>,
    pub summary: bool,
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
    pub fn doWork(&mut self) -> i32 {
        match self.validate() {
            Ok(result) => result.value(),
            Err(e) => {
                eprintln!("{e}");
                ReturnTypes::FAILED.value()
            }
        }
    }
    fn validate(&mut self) -> NativeResult<ReturnTypes> {
        IOUtil::assertFileIsReadable(&self.input)?;
        let mut fasta = if let Some(path) = &self.reference {
            IOUtil::assertFileIsReadable(path)?;
            Some(ReferenceSequenceFileFactory::getReferenceSequenceFile(
                path,
            )?)
        } else {
            None
        };
        let mut out = Report(match &self.output {
            Some(p) => Box::new(File::create(p)?),
            None => Box::new(io::stdout()),
        });
        let mut factory = SamReaderFactory::makeDefault();
        let mut reader = factory
            .referenceSequenceNullable(self.reference.as_deref())?
            .setValidationStringency(ValidationStringency::SILENT)
            .enable([SamReaderFactoryOption::VALIDATE_CRC_CHECKSUMS])
            .openPath(&self.input)?;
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
        let limit = if self.summary {
            0
        } else {
            self.max_output.ok_or("MAX_OUTPUT is null")?
        };
        validator.setVerbose(!self.summary, limit);
        // ValidateSamFile requests EXHAUSTIVE even when LESS_EXHAUSTIVE was specified.
        if self.validate_index {
            validator.setValidateIndex(true);
        }
        if IOUtil::isRegularPath(&self.input) {
            validator.validateBamFileTermination(&self.input)?;
        }
        let source = fasta
            .as_mut()
            .map(|r| r.as_mut() as &mut dyn ReferenceSequenceFile);
        let result = if self.summary {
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
            (false, true, false) => ReturnTypes::FAILED,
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

// The validator requests the same iteration order for in-memory pending
// records and the map used while switching references on disk.
#[derive(Default)]
struct MateOrder {
    names: StringValueMap<String>,
    // A single pending name has no relative ordering. Materialize its Java
    // map entry only if a second distinct name arrives before the mate.
    single: String,
    occupied: bool,
    // Removal only borrows the UTF-16 lookup key. Keep one buffer for
    // successive probes without sharing any key stored in the Java map.
    probe: Vec<u16>,
    references: Vec<i32>,
    capacity: usize,
}
impl MateOrder {
    fn lookup_key(&mut self, key: &str, put: bool) -> Option<JStr> {
        let mut units = if put {
            Vec::with_capacity(key.len())
        } else {
            std::mem::take(&mut self.probe)
        };
        units.clear();
        if key.is_ascii() {
            units.extend(key.bytes().map(u16::from));
        } else {
            units.extend(key.encode_utf16());
        }
        Some(JStr::from_units(units))
    }
}
impl PairInfoOrder<String> for MateOrder {
    fn update(&mut self, key: &String, put: bool) -> io::Result<()> {
        if self.names.is_empty() {
            if !self.occupied {
                if put {
                    self.single.clone_from(key);
                    self.occupied = true;
                }
                return Ok(());
            }
            if self.single == *key {
                self.occupied = put;
                return Ok(());
            }
            if !put {
                return Ok(());
            }
            // Insert in the original order, including after clear(), which
            // retains the previous table size and resize threshold.
            self.occupied = false;
            let first = std::mem::take(&mut self.single);
            self.names.put(Some(JStr::from(&first)), first);
        }
        let name = self.lookup_key(key, put);
        if put {
            self.names.put(name, key.clone());
        } else {
            self.names.remove(&name);
            if let Some(name) = name {
                self.probe = name.into_units();
            }
        }
        Ok(())
    }
    fn keys(&mut self, clear: bool) -> io::Result<Option<Vec<String>>> {
        if self.occupied {
            self.occupied = !clear;
            return Ok(Some(vec![self.single.clone()]));
        }
        let names = self.names.values().cloned().collect();
        if clear {
            self.names.clear();
        }
        Ok(Some(names))
    }
    fn updateReference(&mut self, index: i32, put: bool) -> io::Result<()> {
        if put {
            if !self.references.contains(&index) {
                self.references.push(index);
                self.capacity = self.capacity.max(16);
                if self.references.len() > self.capacity / 4 * 3 {
                    self.capacity *= 2;
                }
            }
        } else if let Some(i) = self.references.iter().position(|&k| k == index) {
            self.references.remove(i);
        }
        Ok(())
    }
    fn references(&mut self, active: Option<i32>) -> io::Result<Option<Vec<i32>>> {
        // new HashSet<>(references.keySet()), followed by an optional add.
        let mut refs: Vec<i32> = map_order_with_capacity(&self.references, self.capacity.max(16))
            .into_iter()
            .map(|i| self.references[i])
            .collect();
        let initial = ((refs.len() as f32 / 0.75) as usize + 1).max(16);
        if let Some(k) = active
            && !refs.contains(&k)
        {
            refs.push(k);
        }
        Ok(Some(
            map_order_with_capacity(&refs, initial)
                .into_iter()
                .map(|i| refs[i])
                .collect(),
        ))
    }
}
struct Hooks;
impl SamValidationHooks for Hooks {
    type Order = MateOrder;
    fn pairOrder(&mut self) -> MateOrder {
        MateOrder::default()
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
