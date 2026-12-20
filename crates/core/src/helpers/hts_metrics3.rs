//! Shared checks, JVM ordering and exceptions for the metrics collectors.
use crate::helpers::hts_records::exception;
use crate::picard::cmdline::command_line_program::Clp;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;

/// A missing object, with the helpful message observed on stock.
pub(crate) fn null<T: Transport>(ch: &mut Channel<T>, message: &str) -> Fault {
    exception(ch, "java.lang.NullPointerException", Some(message.into()))
}

/// Preserve the first offending array index, even on a short optional tag.
pub(crate) fn bounds<T: Transport>(ch: &mut Channel<T>, index: usize, length: usize) -> Fault {
    match runtime::format(
        ch,
        "Index %d out of bounds for length %d",
        &[Value::Long(index as i64), Value::Long(length as i64)],
    ) {
        Ok(text) => exception(
            ch,
            "java.lang.ArrayIndexOutOfBoundsException",
            Some(text.to_string_lossy()),
        ),
        Err(err) => err,
    }
}

/// Ask ORDERS for the iteration order of a new HashSet after add calls.
/// Repeated keys still go through the real Java collection.
pub(crate) fn set_order<T: Transport>(
    ch: &mut Channel<T>,
    caps: &rupicard_boundary::batch::Caps,
    keys: Vec<String>,
) -> Result<Vec<String>, Fault> {
    use rupicard_spi::functions::{self, History, Key};
    let mut history = History::new();
    let set = history.set(None);
    for s in &keys {
        let place = history.key(Key::Value(Value::str(s)));
        history.put(set, place);
    }
    history.ask(set);
    Ok(functions::orders(ch, caps, &[history])?[0][0]
        .iter()
        .map(|&i| keys[i as usize].clone())
        .collect())
}

/// Local FASTA validation shared by commands that do not use the standard
/// SinglePassSamProgram output collection.
pub(crate) fn check_dictionary<T: Transport>(
    ch: &mut Channel<T>,
    header: &ruhtsjdk::htsjdk::samtools::SAMFileHeader,
    walker: &ruhtsjdk::htsjdk::samtools::reference::ReferenceSequenceFileWalker<'_>,
    input: &JavaString,
    path: &JavaString,
) -> Result<(), Fault> {
    use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
    let dictionary = header.getSequenceDictionary();
    if !dictionary.isEmpty()
        && let Err(e) = SequenceUtil::assertSequenceDictionariesEqual(
            dictionary,
            walker.getSequenceDictionary(),
        )
    {
        let cause = exception(ch, e.className(), Some(e.getMessage()));
        let Fault::Thrown(token) = cause else {
            return Err(cause);
        };
        let msg = format!(
            "Sequence dictionary for ({}) does not match sequence dictionary for ({})",
            runtime::file_absolute_path(ch, input)?,
            runtime::file_absolute_path(ch, path)?
        );
        return Err(crate::picard::picard_exception::picard_exception_from(
            ch,
            &JavaString::of(&msg),
            &token,
        ));
    }
    Ok(())
}

pub(crate) fn integer<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    key: &str,
) -> Result<i32, Fault> {
    match super::hts_records::field(clp, class, key)? {
        Value::Int(n) => Ok(n),
        _ => Err(Fault::Internal(format!("invalid {key}"))),
    }
}
