//! Port of `picard/fingerprint/FingerprintIdDetails.java` (owner: U-FP).

use crate::helpers::hts_wgs::caps;
use ruhtsjdk::htsjdk::samtools::SAMReadGroupRecord;
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::functions::{self, History, Key};

/// FingerprintIdDetails.getPlatformUnitDetails. Family 4 constructs
/// the actual HashMap keys from these fields in read group header order.
pub(super) fn order<T: Transport>(
    ch: &mut Channel<T>,
    groups: &[SAMReadGroupRecord],
    uri: &JavaString,
) -> Result<Vec<usize>, Fault> {
    let caps = caps(ch)?;
    let pus = groups
        .iter()
        .map(|g| JavaString::of(g.getPlatformUnit().unwrap_or("")))
        .collect::<Vec<_>>();
    let parts = functions::split(ch, &caps, r"\.", None, &pus)?.all()?;
    let mut history = History::new();
    let map = history.map(None);
    for (rg, fields) in groups.iter().zip(parts) {
        let (barcode, lane, molecular) = if matches!(fields.len(), 2 | 3) {
            (
                Value::Str(fields[0].clone()),
                fields[1].to_string_lossy().parse::<i32>().unwrap_or(-1),
                fields.get(2).cloned().map_or(Value::str(""), Value::Str),
            )
        } else {
            (Value::str("?"), -1, Value::str("?"))
        };
        let key = history.key(Key::FingerprintId(Box::new([
            rg.getPlatformUnit().map_or(Value::Null, Value::str),
            barcode,
            Value::Int(lane),
            molecular,
            rg.getLibrary().map_or(Value::Null, Value::str),
            Value::Str(uri.clone()),
            rg.getSample().map_or(Value::Null, Value::str),
        ])));
        history.put(map, key);
    }
    history.ask(map);
    Ok(functions::orders(ch, &caps, &[history])?[0][0]
        .iter()
        .map(|&i| i as usize)
        .collect())
}
