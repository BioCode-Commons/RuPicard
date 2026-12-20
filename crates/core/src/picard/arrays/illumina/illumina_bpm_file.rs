//! Port of `picard/arrays/illumina/IlluminaBPMFile.java` (owner: T32A).

use super::infinium_data_file::{self as data, Error, Input, PICARD, Parsed};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};

pub(super) struct Locus {
    pub index: i32,
    pub name: String,
    pub chrom: String,
    pub position: i32,
    pub snp: String,
    pub strand: String,
    pub customer: String,
    pub norm: i32,
}

fn strand(f: &mut Input<'_>) -> Parsed<String> {
    let s = f.string()?;
    match s.as_str() {
        "" => Ok("NONE".into()),
        "TOP" | "BOT" | "NONE" | "PLUS" | "MINUS" => Ok(s),
        _ => Err(Error::Message(
            "java.lang.IllegalArgumentException",
            format!(
                "No enum constant picard.arrays.illumina.IlluminaManifestRecord.IlluminaStrand.{s}"
            ),
        )),
    }
}

fn locus(f: &mut Input<'_>) -> Parsed<Locus> {
    let version = f.int()?;
    if !(6..=8).contains(&version) {
        return Err(Error::number(
            PICARD,
            "Unsupported Locus version: %d",
            version,
        ));
    }
    f.string()?;
    let name = f.string()?;
    f.strings(3)?;
    let index = f.int()?.wrapping_sub(1);
    f.string()?;
    let ilmn = strand(f)?;
    let snp = f.string()?;
    let chrom = f.string()?;
    f.strings(2)?;
    let map = f.string()?;
    let position = map.parse().map_err(|_| Error::BadInt(map))?;
    f.string()?;
    let customer = f.string()?;
    f.int()?;
    let b = f.int()?;
    f.strings(5)?;
    strand(f)?;
    f.string()?;
    f.take(2)?;
    let only = f.byte()?;
    if !matches!(only, 0 | 1) {
        return Err(Error::number(
            PICARD,
            "Unexpected value ('%d') for intensity_only field",
            only,
        ));
    }
    let assay = f.byte()?;
    if version >= 7 {
        f.take(16)?;
    }
    if version == 8 {
        f.string()?;
    }
    if !(0..=2).contains(&assay) {
        return Err(Error::number(
            PICARD,
            "Invalid assay_type '%d' in BPM file",
            assay,
        ));
    }
    if (assay == 0) != (b == 0) {
        return Err(Error::Format(
            PICARD,
            "Invalid assay_type '%d' for address B '%d' in BPM file",
            vec![Value::Int(assay), Value::Int(b)],
        ));
    }
    Ok(Locus {
        index,
        name,
        chrom,
        position,
        snp,
        strand: ilmn,
        customer,
        norm: 100 * assay,
    })
}

fn parse(mut f: Input<'_>) -> Parsed<Vec<Locus>> {
    let id = f.take(3)?;
    if id != b"BPM" {
        return Err(Error::Message(
            PICARD,
            format!(
                "Invalid identifier '{}' for BPM file",
                String::from_utf8_lossy(id)
            ),
        ));
    }
    let version = f.byte()?;
    if version != 1 {
        return Err(Error::number(PICARD, "Unknown BPM version (%d)", version));
    }
    let version = f.int()? & !0x1000;
    if !(3..=5).contains(&version) {
        return Err(Error::number(
            PICARD,
            "Unsupported BPM version (%d)",
            version,
        ));
    }
    f.strings(2)?;
    let n = f.count()?;
    f.skip((n as i32).wrapping_mul(4));
    let names = (0..n).map(|_| f.string()).collect::<Parsed<Vec<_>>>()?;
    let mut norm: Vec<_> = f.take(n)?.iter().map(|&b| b as i8 as i32).collect();
    let mut entries: Vec<Option<Locus>> = (0..n).map(|_| None).collect();
    for _ in 0..n {
        let mut entry = locus(&mut f)?;
        let i = entry.index as usize;
        let id = norm.get_mut(i).ok_or(Error::Bounds(entry.index, n))?;
        if *id > 100 {
            return Err(Error::Format(
                PICARD,
                "Invalid normalization ID: %d for name: %s",
                vec![Value::Int(*id), Value::str(&entry.name)],
            ));
        }
        entry.norm += *id;
        *id = entry.norm;
        if entries[i].is_some() {
            return Err(Error::Format(
                PICARD,
                "Duplicate locus entry for index: %d '%s",
                vec![Value::Int(entry.index), Value::str(&entry.name)],
            ));
        }
        if names[i] != entry.name {
            return Err(Error::number(
                PICARD,
                "Mismatch in names at index: %d",
                entry.index,
            ));
        }
        entries[i] = Some(entry);
    }
    Ok(entries.into_iter().flatten().collect())
}

pub(super) fn load<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
) -> Result<Vec<Locus>, Fault> {
    let result = data::read(ch, path).and_then(|b| parse(Input(&b)).map_err(|e| e.fault(ch)));
    data::wrap_io(ch, path, "reading bpm", result)
}
