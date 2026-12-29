//! A command with its arguments bound: what `CommandLineProgram` calls of it.

use rupicard_core::helpers::arguments::Arguments;
use rupicard_core::helpers::exceptions;
use rupicard_core::helpers::hts_records::AlignmentIo;
use rupicard_core::picard::cmdline::argumentcollections::{
    reference_argument_collection::ReferenceArgumentCollection,
    required_reference_argument_collection::{self, RequiredReferenceArgumentCollection},
};
use rupicard_core::picard::cmdline::command_line_program::{
    CommandLineProgram, NativeResult, ReferenceArguments,
};
use std::path::PathBuf;

/// The arguments live as long as the process, which runs one command.
pub(in crate::cli) type Values = &'static Arguments;
pub(in crate::cli) type Messages = NativeResult<Option<Vec<String>>>;

#[allow(non_snake_case)]
pub(in crate::cli) trait Command {
    fn customCommandLineValidation(&mut self) -> Messages;
    fn doWork(self: Box<Self>, state: &CommandLineProgram) -> NativeResult<i32>;
}

struct Bound<T, V, W> {
    tool: T,
    validate: V,
    work: W,
}
#[allow(non_snake_case)]
impl<T, V, W> Command for Bound<T, V, W>
where
    V: FnMut(&mut T) -> Messages,
    W: FnOnce(T, &CommandLineProgram) -> NativeResult<i32>,
{
    fn customCommandLineValidation(&mut self) -> Messages {
        (self.validate)(&mut self.tool)
    }
    fn doWork(self: Box<Self>, state: &CommandLineProgram) -> NativeResult<i32> {
        (self.work)(self.tool, state)
    }
}

/// A command that overrides `customCommandLineValidation`.
pub(in crate::cli) fn validated<T: 'static>(
    tool: T,
    validate: impl FnMut(&mut T) -> Messages + 'static,
    work: impl FnOnce(T, &CommandLineProgram) -> NativeResult<i32> + 'static,
) -> Box<dyn Command> {
    Box::new(Bound {
        tool,
        validate,
        work,
    })
}
/// A command without its own validation.
pub(in crate::cli) fn command(
    work: impl FnOnce(&CommandLineProgram) -> NativeResult<i32> + 'static,
) -> Box<dyn Command> {
    validated((), |()| Ok(None), |(), state| work(state))
}

/// The settings of the command line for reading and writing alignments.
pub(in crate::cli) fn alignment_io(state: &CommandLineProgram) -> NativeResult<AlignmentIo> {
    policy(state)?;
    Ok(writer_io(state))
}
/// The same for a command that prints or does something before HTSJDK rejects a null stringency.
pub(in crate::cli) fn late_alignment_io(state: &CommandLineProgram) -> AlignmentIo {
    let policy = state.VALIDATION_STRINGENCY.map_or("null", |p| p.name());
    AlignmentIo {
        policy: policy.to_owned(),
        ..writer_io(state)
    }
}
/// `referenceSequence.getReferenceFile()` of a command that requires a reference. The command has
/// asked for it before, so one that is no local file is reported a second time.
pub(in crate::cli) fn reference_file(state: &CommandLineProgram) -> NativeResult<Option<PathBuf>> {
    let path = match &state.referenceSequence {
        ReferenceArguments::Required(arguments) => &arguments.REFERENCE_SEQUENCE,
        ReferenceArguments::Optional(arguments) => &arguments.REFERENCE_SEQUENCE,
    };
    let class = required_reference_argument_collection::CLASS;
    Ok(RequiredReferenceArgumentCollection::getFileSafe(
        path.as_deref(),
        Some(class),
    )?)
}
/// The stringency for a command that reads a SAM header. HTSJDK rejects null there.
pub(in crate::cli) fn policy(state: &CommandLineProgram) -> NativeResult<&'static str> {
    let policy = state.VALIDATION_STRINGENCY.map(|policy| policy.name());
    Ok(policy.ok_or_else(|| {
        exceptions::error(
            "java.lang.IllegalArgumentException",
            "null validationStringency not allowed",
        )
    })?)
}
/// The same for a command that reads no SAM header. A null stringency has no effect there.
pub(in crate::cli) fn writer_io(state: &CommandLineProgram) -> AlignmentIo {
    AlignmentIo {
        reference: state.REFERENCE_SEQUENCE.clone(),
        policy: policy(state).unwrap_or("STRICT").to_owned(),
        index: state.CREATE_INDEX.unwrap_or_default(),
        md5: state.CREATE_MD5_FILE,
        compression: state.COMPRESSION_LEVEL,
        max_records: state.MAX_RECORDS_IN_RAM,
        tmp: state.TMP_DIR.last().cloned(),
        inputs: Default::default(),
    }
}
