//! Port of `picard/arrays/ZCallPedFile.java` (owner: T32B).

use crate::helpers::hts_records::exception;
use crate::picard::picard_exception::picard_exception;
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::{collections::BTreeMap, fs::File, io::Read};

pub(super) fn text<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<String, Fault> {
    let mut file = File::open(path.to_string_lossy())
        .map_err(|_| bytes::stream_open_error(ch, path, false))?;
    let mut s = String::new();
    file.read_to_string(&mut s)
        .map_err(|e| Fault::Internal(format!("reading zCall text: {e}")))?;
    Ok(s)
}

pub(super) fn at<'a, T: Transport>(
    ch: &mut Channel<T>,
    a: &'a [JavaString],
    i: usize,
) -> Result<&'a JavaString, Fault> {
    if let Some(v) = a.get(i) {
        return Ok(v);
    }
    let msg = runtime::format(
        ch,
        "Index %d out of bounds for length %d",
        &[Value::Int(i as i32), Value::Int(a.len() as i32)],
    )?;
    Err(exception(
        ch,
        "java.lang.ArrayIndexOutOfBoundsException",
        Some(msg.to_string_lossy()),
    ))
}

pub(super) fn read<T: Transport>(
    ch: &mut Channel<T>,
    ped: &JavaString,
    map: &JavaString,
) -> Result<BTreeMap<String, [String; 2]>, Fault> {
    let data = text(ch, ped)?;
    if data.lines().count() > 1 {
        return Err(picard_exception(
            ch,
            &JavaString::of("Only single-sample .ped files are supported."),
        ));
    }
    let fields = runtime::split(ch, r"\s", 0, &[JavaString::of(&data)])?.remove(0);
    let mut calls = BTreeMap::new();
    let mut i = 6;
    let lines: Vec<_> = text(ch, map)?.lines().map(JavaString::of).collect();
    for chunk in lines.chunks(512) {
        for row in runtime::split(ch, r"\s", 0, chunk)? {
            let mut pair = [String::new(), String::new()];
            for (j, s) in pair.iter_mut().enumerate() {
                let allele = at(ch, &fields, i + j)?;
                if allele.0.len() != 1 {
                    return Err(picard_exception(
                        ch,
                        &JavaString::of(
                            "Malformed file: each allele should be a single character.",
                        ),
                    ));
                }
                *s = allele.to_string_lossy();
            }
            calls.insert(at(ch, &row, 1)?.to_string_lossy(), pair);
            i += 2;
        }
    }
    Ok(calls)
}
