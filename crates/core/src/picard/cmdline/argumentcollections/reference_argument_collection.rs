//! Port of `picard/cmdline/argumentcollections/ReferenceArgumentCollection.java`
//! (owner: S0C).

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::arguments::{self, Handle, Target};
use rupicard_spi::runtime::{self, Level};

use super::{
    optional_reference_argument_collection as optional,
    required_reference_argument_collection as required,
};
use crate::picard::nio::picard_bucket_utils::FILE_SCHEME;
use crate::picard::nio::picard_hts_path::PicardHtsPath;

/// The interface's default `getHtsPath()`, for a collection that defines only
/// `getReferenceFile()`: the path of the file's URI, or null.
pub fn default_hts_path<T: Transport>(
    ch: &mut Channel<T>,
    reference_file: Option<&JavaString>,
) -> Result<Option<PicardHtsPath>, Fault> {
    match reference_file {
        None => Ok(None),
        Some(f) => Ok(Some(PicardHtsPath::from_file(ch, f)?)),
    }
}

/// `getHtsPath()` of one of the two stock collections, read from the parsed
/// object: its `REFERENCE_SEQUENCE`. A tool with a collection class of its
/// own ports that class's method instead.
pub fn hts_path<T: Transport>(
    ch: &mut Channel<T>,
    collection: Handle,
    class: &JavaString,
) -> Result<Option<PicardHtsPath>, Fault> {
    let declaring = [optional::CLASS, required::CLASS]
        .into_iter()
        .find(|c| class.eq_str(c))
        .ok_or_else(|| {
            Fault::Internal(format!(
                "the reference argument collection {class} needs the port of its tool"
            ))
        })?;
    let v = arguments::field_get(
        ch,
        Target::Object(collection),
        declaring,
        "REFERENCE_SEQUENCE",
    )?;
    match v {
        Value::Null => Ok(None),
        Value::HtsPath { raw, .. } => Ok(Some(PicardHtsPath::new(raw))),
        v => Err(Fault::Internal(format!("REFERENCE_SEQUENCE is {v:?}"))),
    }
}

/// `getFileSafe(picardPath, log)`: the path of a File for any reference. A
/// reference that is not on a local file system gets a warning (from the
/// `Log` of `log_class`) and a placeholder File over its raw string.
pub fn get_file_safe<T: Transport>(
    ch: &mut Channel<T>,
    path: Option<&PicardHtsPath>,
    log_class: &str,
) -> Result<Option<JavaString>, Fault> {
    let Some(path) = path else {
        return Ok(None);
    };
    let scheme = path
        .scheme(ch)?
        .ok_or_else(|| Fault::Internal("HtsPath.getScheme() is null".to_string()))?;
    if scheme.eq_str(FILE_SCHEME) {
        return Ok(Some(path.to_file(ch)?));
    }
    let message = runtime::format(
        ch,
        "The reference specified by %s cannot be used as a local file object",
        &[Value::Str(path.raw_input_string().clone())],
    )?;
    runtime::log(ch, log_class, Level::Warning, None, &[Value::Str(message)])?;
    // new File(raw), by its (normalized) path
    Ok(Some(runtime::file_path(ch, path.raw_input_string())?))
}
