//! Port of `picard/util/RExecutor.java` (owner: S0C): running R scripts.
//!
//! Java offers three operations (PLAN-v2 M14, family 9 of package B9): copy a
//! classpath resource to a temporary file, run a command, delete a file.
//! [`RService`] is their interface. The command, the log line, the order of
//! the deletion and the wrapping of an IOException are Picard's, here.

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime::{self, Level};

use crate::picard::picard_exception::{picard_exception_from, throwable};

/// The class (its `Log` name).
pub const CLASS: &str = "picard.util.RExecutor";

const R_EXE: &str = "Rscript";

/// `GATK_LITE_DOCKER_ENV_VAR`.
pub const GATK_LITE_DOCKER_ENV_VAR: &str = "IN_GATKLITE_DOCKER";

/// The three Java operations.
pub trait RService<T: Transport> {
    /// `getResourceAsStream(resource)` copied to
    /// `File.createTempFile("script", ".R")`: the file's path, or None when
    /// the class path has no such resource.
    fn resource_to_temp_file(
        &mut self,
        ch: &mut Channel<T>,
        resource: &str,
    ) -> Result<Option<JavaString>, Fault>;

    /// `ProcessExecutor.execute(command)`: the status, or its Throwable.
    fn execute(&mut self, ch: &mut Channel<T>, command: &[JavaString]) -> Result<i32, Fault>;

    /// `IOUtil.deleteFiles(file)`.
    fn delete_file(&mut self, ch: &mut Channel<T>, path: &JavaString) -> Result<(), Fault>;
}

/// `executeFromClasspath(rScriptName, arguments...)`. The script file is
/// deleted once R has returned, whatever its status; an exception leaves it.
pub fn execute_from_classpath<T: Transport, S: RService<T>>(
    ch: &mut Channel<T>,
    service: &mut S,
    script_name: &str,
    arguments: &[JavaString],
) -> Result<i32, Fault> {
    let script = write_script_file(ch, service, script_name)?;
    let status = execute_from_file(ch, service, &script, arguments)?;
    service.delete_file(ch, &script)?;
    Ok(status)
}

/// `executeFromFile(scriptFile, arguments...)`.
pub fn execute_from_file<T: Transport, S: RService<T>>(
    ch: &mut Channel<T>,
    service: &mut S,
    script: &JavaString,
    arguments: &[JavaString],
) -> Result<i32, Fault> {
    let mut command = vec![
        JavaString::of(R_EXE),
        runtime::file_absolute_path(ch, script)?,
    ];
    command.extend_from_slice(arguments);
    let mut joined = Vec::new();
    for (i, c) in command.iter().enumerate() {
        if i > 0 {
            joined.push(u16::from(b' '));
        }
        joined.extend_from_slice(c.units());
    }
    let message = runtime::format(
        ch,
        "Executing R script via command: %s",
        &[Value::Str(JavaString(joined))],
    )?;
    runtime::log(ch, CLASS, Level::Info, None, &[Value::Str(message)])?;
    service.execute(ch, &command)
}

fn write_script_file<T: Transport, S: RService<T>>(
    ch: &mut Channel<T>,
    service: &mut S,
    script_name: &str,
) -> Result<JavaString, Fault> {
    match service.resource_to_temp_file(ch, script_name) {
        Ok(Some(path)) => Ok(path),
        Ok(None) => {
            let m = format!("Script [{script_name}] not found in classpath");
            Err(throwable(
                ch,
                "java.lang.IllegalArgumentException",
                Some(&JavaString::of(&m)),
                None,
            ))
        }
        Err(Fault::Thrown(t)) if runtime::token_instanceof(ch, t.id, "java.io.IOException")? => {
            let m = format!("Unexpected exception creating R script file [{script_name}]");
            Err(picard_exception_from(ch, &JavaString::of(&m), &t))
        }
        Err(f) => Err(f),
    }
}

/// `Boolean.parseBoolean(s)`.
fn parse_boolean(s: &JavaString) -> bool {
    s.to_string_lossy().eq_ignore_ascii_case("true")
}

/// `Character.isWhitespace(char)`, as its Javadoc defines it: the space,
/// line and paragraph separators except the non-breaking ones, and the
/// control characters U+0009 to U+000D and U+001C to U+001F.
pub fn is_whitespace(c: u16) -> bool {
    matches!(
        c,
        0x09..=0x0D | 0x1C..=0x20 | 0x1680 | 0x2000..=0x2006 | 0x2008..=0x200A | 0x2028 | 0x2029
            | 0x205F | 0x3000
    )
}

/// `runningInGatkLiteDocker()`: the environment variable when it is not
/// blank, else the system property of the same name.
pub fn running_in_gatk_lite_docker<T: Transport>(ch: &mut Channel<T>) -> Result<bool, Fault> {
    if let Some(v) = runtime::env(ch, GATK_LITE_DOCKER_ENV_VAR)?
        && !v.units().iter().all(|&c| is_whitespace(c))
    {
        return Ok(parse_boolean(&v));
    }
    Ok(runtime::property(ch, GATK_LITE_DOCKER_ENV_VAR)?.is_some_and(|v| parse_boolean(&v)))
}
