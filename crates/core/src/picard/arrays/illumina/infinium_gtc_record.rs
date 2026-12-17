//! Port of `picard/arrays/illumina/InfiniumGTCRecord.java` (owner: T32A).

use super::{
    illumina_manifest::npe,
    infinium_data_file::Error,
    infinium_gtc_file::{Field, Gtc},
};
use crate::helpers::hts_vcf::unmapped;
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
};

pub(in crate::picard::arrays) struct Record {
    pub x: i32,
    pub y: i32,
    pub call: i8,
    pub values: [f32; 7],
}

impl Gtc {
    pub fn text(&self, name: &str) -> Option<String> {
        match self.fields.get(name) {
            Some(Field::Scalar(Value::Str(s))) => Some(s.to_string_lossy()),
            _ => None,
        }
    }
    pub fn integer(&self, name: &str) -> Result<i32, Fault> {
        match self.fields.get(name) {
            Some(Field::Scalar(Value::Int(n))) => Ok(*n),
            _ => Err(unmapped(name)),
        }
    }
    pub fn ints<T: Transport>(&self, ch: &mut Channel<T>, name: &str) -> Result<&[i32], Fault> {
        match self.fields.get(name) {
            Some(Field::Integers(values)) => Ok(values),
            _ => Err(npe(
                ch,
                &format!(
                    "Cannot load from int array because \"this.{}{rest}\" is null",
                    name[..1].to_ascii_lowercase(),
                    rest = &name[1..]
                ),
            )),
        }
    }
    pub fn record<T: Transport>(&self, ch: &mut Channel<T>, index: usize) -> Result<Record, Fault> {
        let int = |ch: &mut Channel<T>, key| {
            let vals = self.ints(ch, key)?;
            vals.get(index)
                .copied()
                .ok_or_else(|| Error::Bounds(index as i32, vals.len()).fault(ch))
        };
        let x = int(ch, "RawXIntensities")?;
        let y = int(ch, "RawYIntensities")?;
        let call = int(ch, "GenotypeBytes")? as i8;
        let mut values = [0.; 7];
        for (out, key) in values.iter_mut().zip([
            "GenotypeScores",
            "NormalizedXIntensities",
            "NormalizedYIntensities",
            "RIlmn",
            "ThetaIlmn",
            "bAlleleFreqs",
            "LogRRatios",
        ]) {
            let Some(Field::Floats(v)) = self.fields.get(key) else {
                let field = if key == "RIlmn" {
                    key.to_owned()
                } else {
                    format!("{}{}", key[..1].to_ascii_lowercase(), &key[1..])
                };
                return Err(npe(
                    ch,
                    &format!("Cannot load from float array because \"this.{field}\" is null"),
                ));
            };
            *out = *v
                .get(index)
                .ok_or_else(|| Error::Bounds(index as i32, v.len()).fault(ch))?;
        }
        Ok(Record { x, y, call, values })
    }
}
