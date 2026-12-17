//! Port of `picard/pedigree/PedFile.java` (owner: T28).

use super::sex::Sex;
use ruhtsjdk::htsjdk::samtools::util::{BufferedLineReader, IOUtil};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    functions,
    runtime::{self, Level, Number},
};
use std::collections::BTreeMap;

pub(crate) struct Trio {
    pub family: String,
    pub child: String,
    pub father: String,
    pub mother: String,
    pub sex: Sex,
}

fn integer<T: Transport>(ch: &mut Channel<T>, text: &JavaString) -> Result<i32, Fault> {
    if let Ok(n) = text.to_string_lossy().parse::<i32>() {
        return Ok(n);
    }
    // Non-ASCII numbers and the exact failure for an invalid field.
    match runtime::parse_number(ch, Number::Integer, text)? {
        Value::Int(v) => Ok(v),
        _ => Err(Fault::Internal("not an Integer".into())),
    }
}

pub(crate) fn read<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    path: &JavaString,
    tab: bool,
) -> Result<Vec<Trio>, Fault> {
    let input = IOUtil::openFileForReading(path.to_string_lossy())
        .map_err(|_| rupicard_spi::bytes::stream_open_error(ch, path, false))?;
    let mut reader = BufferedLineReader::new(input);
    let mut lines = Vec::new();
    while let Some(line) = reader
        .readLine()
        .map_err(|e| Fault::Internal(format!("reading pedigree after preflight: {e}")))?
    {
        lines.push(JavaString::of(&line));
    }
    reader.close();
    let fields =
        functions::split(ch, caps, if tab { r"\t" } else { r"\s+" }, None, &lines)?.all()?;
    // PedFile extends TreeMap keyed by individual ID. The last line for
    // an individual wins, with traversal in UTF-16 order.
    let mut people = BTreeMap::new();
    for (line, fields) in lines.iter().zip(fields) {
        let [family, child, father, mother, code, pheno] = fields.as_slice() else {
            runtime::log(
                ch,
                "picard.pedigree.PedFile",
                Level::Error,
                None,
                &[Value::Str(JavaString::of(&format!(
                    "Ped file line contained invalid number of fields, skipping: {line}"
                )))],
            )?;
            continue;
        };
        let sex = Sex::from_code(integer(ch, code)?);
        // Even though the detector never uses phenotype, PedFile validates it.
        if pheno.units().contains(&u16::from(b'.')) {
            if pheno.to_string_lossy().parse::<f64>().is_err() {
                runtime::parse_number(ch, Number::Double, pheno)?;
            }
        } else {
            integer(ch, pheno)?;
        }
        people.insert(
            child.clone(),
            Trio {
                family: family.to_string_lossy(),
                child: child.to_string_lossy(),
                father: father.to_string_lossy(),
                mother: mother.to_string_lossy(),
                sex,
            },
        );
    }
    Ok(people.into_values().collect())
}
