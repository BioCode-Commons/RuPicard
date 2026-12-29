/*
 * The MIT License
 *
 * Copyright (c) 2009 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

//! Port of picard/util/RExecutor.java (owner: S0C).
//!
//! The ten stock scripts are packaged below. Additional classpath bytes
//! and system properties belong to the embedding application. Environment
//! variables and Rscript are resolved from the calling process.

use crate::helpers::{
    exceptions::{self, caused, error, raised, reason},
    strings::encoded,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMException,
    util::{IOUtil, ProcessExecutor, ProcessFailure, StringUtil},
};
use rupicard_jdk::java::{
    io::file::{absolute, create_temp_file},
    lang::{j_str::JStr, throwable::ThrowableRef},
};
use std::{
    collections::HashMap,
    error::Error,
    fs, io,
    path::{Path, PathBuf},
};

pub const CLASS: &str = "picard.util.RExecutor";
pub const GATK_LITE_DOCKER_ENV_VAR: &str = "IN_GATKLITE_DOCKER";
const R_EXE: &str = "Rscript";
const IO_EXCEPTION: &str = "java.io.IOException";
const NULL_POINTER: &str = "java.lang.NullPointerException";
type Outcome<T> = Result<T, ThrowableRef>;

pub struct RExecutor {
    pub temp_dir: PathBuf,
    /// Explicit classpath overlay. Keys are passed through verbatim.
    pub resources: HashMap<JStr, Vec<u8>>,
    /// System properties are distinct from environment variables in Picard.
    pub system_properties: HashMap<JStr, JStr>,
    /// Picard exposes the environment/property key as a mutable static.
    pub env_var: Option<JStr>,
}
// CommandLineProgram selects the last TMP_DIR before the R installation
// check. Direct API calls keep the caller's temporary directory. Scope the
// override to the current launch without changing process-wide environment.
thread_local! {
    static COMMAND_TEMP: std::cell::RefCell<Option<PathBuf>> = const { std::cell::RefCell::new(None) };
}

#[must_use]
pub struct ScriptDirectory {
    previous: Option<PathBuf>,
    thread_bound: std::marker::PhantomData<std::rc::Rc<()>>,
}

impl ScriptDirectory {
    pub fn for_command(directories: &[String]) -> Self {
        let prepare = |path: PathBuf| {
            // Picard defers failed directory creation to the actual file write.
            let _ = std::fs::create_dir_all(&path);
            IOUtil::absolutePath(&path).unwrap_or(path)
        };
        let path = if directories.is_empty() {
            prepare(IOUtil::getDefaultTmpDir())
        } else {
            let mut last = PathBuf::new();
            for value in directories {
                last = prepare(PathBuf::from(value));
            }
            last
        };
        Self::set(Some(path))
    }
    /// The directory of the current thread, to be `set` on a thread that works for the same
    /// command.
    pub(crate) fn current() -> Option<PathBuf> {
        COMMAND_TEMP.with_borrow(Clone::clone)
    }
    pub(crate) fn set(directory: Option<PathBuf>) -> Self {
        Self {
            previous: COMMAND_TEMP.replace(directory),
            thread_bound: std::marker::PhantomData,
        }
    }
}

impl Drop for ScriptDirectory {
    fn drop(&mut self) {
        COMMAND_TEMP.set(self.previous.take());
    }
}

impl Default for RExecutor {
    fn default() -> Self {
        Self {
            temp_dir: COMMAND_TEMP
                .with_borrow(Clone::clone)
                .unwrap_or_else(std::env::temp_dir),
            resources: HashMap::new(),
            system_properties: HashMap::new(),
            env_var: Some(JStr::from(GATK_LITE_DOCKER_ENV_VAR)),
        }
    }
}

fn command_failure(command: &[JStr]) -> JStr {
    // ProcessBuilder encodes argv to native bytes. The wrapper message still
    // contains the original Java UTF-16, including any unpaired surrogates.
    let mut units = "Unexpected exception executing ["
        .encode_utf16()
        .collect::<Vec<_>>();
    for (n, part) in command.iter().enumerate() {
        if n != 0 {
            units.push(u16::from(b' '))
        }
        units.extend_from_slice(part.as_units());
    }
    units.push(u16::from(b']'));
    JStr::from_units(units)
}
fn process_error(e: SAMException, command: &[JStr]) -> ThrowableRef {
    let class = e.getClassName();
    let msg = e.getMessage().unwrap_or_default();
    let Some(failure) = e
        .getCause()
        .and_then(|cause| cause.downcast_ref::<ProcessFailure>())
    else {
        return raised(class, msg);
    };
    let reason = failure.getMessage();
    let failure = if let Some(os) = failure
        .source()
        .and_then(|cause| cause.downcast_ref::<io::Error>())
        .and_then(io::Error::raw_os_error)
    {
        // ProcessBuilder retains the native launch failure as a second IOException.
        let detail = format!(
            "error={os}, {}",
            exceptions::reason(&io::Error::from_raw_os_error(os))
        );
        caused(
            error(
                failure.className(),
                format!("Cannot run program \"{R_EXE}\": {detail}"),
            ),
            raised(IO_EXCEPTION, detail),
        )
    } else {
        raised(failure.className(), reason)
    };
    caused(error(class, command_failure(command)), failure)
}
fn run(command: &[JStr]) -> Outcome<i32> {
    let argv = command.iter().map(encoded).collect::<Vec<_>>();
    crate::helpers::lifecycle::log(CLASS).info([format!(
        "Executing R script via command: {}",
        argv.join(" ")
    )]);
    ProcessExecutor::executeParts(&argv).map_err(|e| process_error(e, command))
}
fn parse_boolean(value: &str) -> bool {
    value.eq_ignore_ascii_case("true")
}
#[allow(non_snake_case)]
impl RExecutor {
    pub fn executeFromClasspath(
        &self,
        name: Option<&JStr>,
        arguments: Option<&[Option<JStr>]>,
    ) -> Outcome<i32> {
        let script = self.writeScriptFile(name)?;
        let code = self.executeFromFile(Some(&script), arguments)?;
        // An exception above leaves the temporary file. A nonzero exit does not.
        IOUtil::deleteFiles([&script]);
        Ok(code)
    }
    pub fn executeFromFile(
        &self,
        script: Option<&Path>,
        arguments: Option<&[Option<JStr>]>,
    ) -> Outcome<i32> {
        let args = arguments.ok_or_else(|| {
            raised(
                NULL_POINTER,
                "Cannot read the array length because \"arguments\" is null",
            )
        })?;
        let script = script.ok_or_else(|| {
            raised(
                NULL_POINTER,
                "Cannot invoke \"java.io.File.getAbsolutePath()\" because \"scriptFile\" is null",
            )
        })?;
        let mut command = Vec::with_capacity(args.len() + 2);
        command.push(JStr::from(R_EXE));
        command.push(JStr::from(
            absolute(script).map_err(|e| raised(IO_EXCEPTION, reason(&e)))?,
        ));
        for arg in args {
            let text = arg.as_ref().ok_or_else(|| {
                raised(
                    NULL_POINTER,
                    "Cannot invoke \"Object.toString()\" because \"obj\" is null",
                )
            })?;
            command.push(text.clone())
        }
        run(&command)
    }
    pub fn writeScriptFile(&self, name: Option<&JStr>) -> Outcome<PathBuf> {
        let name =
            name.ok_or_else(|| ThrowableRef::from(exceptions::without_message(NULL_POINTER)))?;
        let resource = self
            .resources
            .get(name)
            .map(Vec::as_slice)
            .or_else(|| stock_script(&name.to_string_lossy()))
            .ok_or_else(|| {
                raised(
                    "java.lang.IllegalArgumentException",
                    JStr::from("Script [")
                        .plus(name)
                        .plus("] not found in classpath"),
                )
            })?;
        let failed = |cause: ThrowableRef| {
            caused(
                error(
                    "picard.PicardException",
                    JStr::from("Unexpected exception creating R script file [")
                        .plus(name)
                        .plus("]"),
                ),
                cause,
            )
        };
        let file = create_temp_file(Some("script"), Some(".R"), Some(&self.temp_dir))
            .map_err(|e| failed(e.into()))?;
        fs::write(&file, resource).map_err(|e| {
            caused(
                error("htsjdk.samtools.SAMException", "Exception copying stream"),
                raised(IO_EXCEPTION, reason(&e)),
            )
        })?;
        Ok(file)
    }
    pub fn runningInGatkLiteDocker(&self) -> Outcome<bool> {
        let key = self.env_var.as_ref().ok_or_else(|| {
            raised(
                NULL_POINTER,
                "Cannot invoke \"String.getBytes()\" because \"<parameter1>\" is null",
            )
        })?;
        if key.isEmpty() {
            return Err(raised(
                "java.lang.IllegalArgumentException",
                "key can't be empty",
            ));
        }
        let variable = std::env::var_os(encoded(key)).map(|s| s.to_string_lossy().into_owned());
        if !StringUtil::isBlank(variable.as_deref()) {
            return Ok(variable.as_deref().is_some_and(parse_boolean));
        }
        Ok(self
            .system_properties
            .get(key)
            .is_some_and(|v| parse_boolean(&v.to_string_lossy())))
    }
}

/// The scripts of Picard 3.5.0, unchanged. See licenses/picard-LICENSE.txt.
fn stock_script(name: &str) -> Option<&'static [u8]> {
    Some(match name {
        "picard/analysis/baseDistributionByCycle.R" => crate::BASE_DISTRIBUTION_BY_CYCLE_R,
        "picard/analysis/checkRInstallation.R" => crate::CHECK_R_INSTALLATION_R,
        "picard/analysis/gcBias.R" => crate::GC_BIAS_R,
        "picard/analysis/insertSizeHistogram.R" => crate::INSERT_SIZE_HISTOGRAM_R,
        "picard/analysis/meanQualityByCycle.R" => crate::MEAN_QUALITY_BY_CYCLE_R,
        "picard/analysis/qualityScoreDistribution.R" => crate::QUALITY_SCORE_DISTRIBUTION_R,
        "picard/analysis/readLengthDistribution.R" => crate::READ_LENGTH_DISTRIBUTION_R,
        "picard/analysis/rnaSeqCoverage.R" => crate::RNA_SEQ_COVERAGE_R,
        "picard/analysis/rrbsQc.R" => crate::RRBS_QC_R,
        "picard/analysis/wgsHistogram.R" => crate::WGS_HISTOGRAM_R,
        _ => return None,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_scripts_are_those_of_picard() {
        use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
        for (name, md5) in [
            (
                "baseDistributionByCycle",
                "769b2774cb31d40195adf36bb7663c5d",
            ),
            ("checkRInstallation", "0cd77c4aa2813c672fa3f3e169249fb1"),
            ("gcBias", "5a948995b1ca72ee2b65eff1ad40d97e"),
            ("insertSizeHistogram", "2c62ff9bd79516d35548b60516dc77fc"),
            ("meanQualityByCycle", "b848cd9266f23463a74b32a4c61284bf"),
            (
                "qualityScoreDistribution",
                "17990b1c32f5d6d93453b4b5b92602ef",
            ),
            ("readLengthDistribution", "c0c1cad9e3f3f1b81fdace78007a1c30"),
            ("rnaSeqCoverage", "6ea2081890ba7ea1449e619f92399697"),
            ("rrbsQc", "3f39fb5be4ed0564054ddbe0454d9fff"),
            ("wgsHistogram", "83b02fa61fd63f1031d12bb38ee14c5b"),
        ] {
            let script = stock_script(&format!("picard/analysis/{name}.R")).unwrap();
            assert_eq!(SequenceUtil::calculateMD5String(script), md5, "{name}");
        }
    }

    #[test]
    fn blank_environment_defers_to_the_property() {
        let mut r = RExecutor::default();
        let key = JStr::from("RUPICARD_EMPTY_KEY_FOR_EXECUTOR_TEST");
        r.env_var = Some(key.clone());
        r.system_properties.insert(key.clone(), JStr::from("TrUe"));
        assert!(r.runningInGatkLiteDocker().unwrap());
        r.system_properties.insert(key, JStr::from(" true "));
        assert!(!r.runningInGatkLiteDocker().unwrap());
        assert!(!StringUtil::isBlank(Some("\u{00a0}")));
        assert!(StringUtil::isBlank(Some("\u{001d}\u{3000}")));
    }
    #[test]
    fn failed_command_keeps_the_original_units() {
        let key = JStr::from_slice(&[0xd800]);
        assert_eq!(encoded(&key), "?");
        let message = command_failure(&[JStr::from(R_EXE), key]);
        assert_eq!(message.as_units()[message.as_units().len() - 2], 0xd800);
    }
    #[test]
    fn argument_array_is_checked_before_the_file() {
        let e = RExecutor::default()
            .executeFromFile(None, None)
            .unwrap_err();
        assert_eq!(e.class(), NULL_POINTER);
        assert!(
            e.getMessage()
                .unwrap()
                .to_string_lossy()
                .contains("arguments")
        );
    }
    #[test]
    fn a_script_file_has_the_mode_of_any_new_file() {
        use std::os::unix::fs::PermissionsExt;
        let script = JStr::from("picard/analysis/checkRInstallation.R");
        let script = RExecutor::default().writeScriptFile(Some(&script)).unwrap();
        let other = script.with_extension("other");
        fs::write(&other, "").unwrap();
        let mode = |path| fs::metadata(path).unwrap().permissions().mode();
        assert_eq!(mode(&script), mode(&other));
        fs::remove_file(script).unwrap();
        fs::remove_file(other).unwrap();
    }
    #[test]
    fn unknown_script_rejected_before_temp_creation() {
        let r = RExecutor::default();
        assert_eq!(
            r.writeScriptFile(Some(&JStr::from("missing")))
                .unwrap_err()
                .class(),
            "java.lang.IllegalArgumentException"
        );
        assert!(r.writeScriptFile(None).unwrap_err().getMessage().is_none());
    }
    #[test]
    fn builtin_names_are_exact() {
        assert_eq!(
            stock_script("picard/analysis/checkRInstallation.R")
                .unwrap()
                .len(),
            168
        );
        assert!(stock_script("/picard/analysis/checkRInstallation.R").is_none());
    }
    #[test]
    fn last_directory_is_scoped_and_isolated() {
        let root = std::env::temp_dir().join(format!("rupicard-rdir-{}", std::process::id()));
        std::fs::create_dir(&root).unwrap();
        let first = root.join("one");
        let second = root.join("two");
        let old = RExecutor::default().temp_dir;
        {
            let _outer = ScriptDirectory::for_command(&[
                first.display().to_string(),
                second.display().to_string(),
            ]);
            assert!(first.is_dir() && second.is_dir());
            assert_eq!(RExecutor::default().temp_dir, second);
            assert_eq!(
                std::thread::spawn(|| RExecutor::default().temp_dir)
                    .join()
                    .unwrap(),
                old
            );
            {
                let _inner = ScriptDirectory::for_command(&[first.display().to_string()]);
                assert_eq!(RExecutor::default().temp_dir, first);
            }
            assert_eq!(RExecutor::default().temp_dir, second);
        }
        assert_eq!(RExecutor::default().temp_dir, old);
        std::fs::remove_dir(first).unwrap();
        std::fs::remove_dir(second).unwrap();
        std::fs::remove_dir(root).unwrap();
    }
}
