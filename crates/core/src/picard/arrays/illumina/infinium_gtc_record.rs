//! Port of picard.arrays.illumina.InfiniumGTCRecord.
#![allow(non_snake_case)]

use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::FormatUtil;
use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};

#[derive(Clone, Copy, Debug)]
pub struct InfiniumGTCRecord {
    pub rawXIntensity: i32,
    pub rawYIntensity: i32,
    pub genotype: i8,
    pub genotypeScore: f32,
    pub normalizedXIntensity: f32,
    pub normalizedYIntensity: f32,
    pub RIlmn: f32,
    pub thetaIlmn: f32,
    pub bAlleleFreq: f32,
    pub logRRatio: f32,
}

impl InfiniumGTCRecord {
    // The positional arguments are the original ten-field constructor.
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        rawXIntensity: i32,
        rawYIntensity: i32,
        genotype: i8,
        genotypeScore: f32,
        normalizedXIntensity: f32,
        normalizedYIntensity: f32,
        RIlmn: f32,
        thetaIlmn: f32,
        bAlleleFreq: f32,
        logRRatio: f32,
    ) -> Self {
        Self {
            rawXIntensity,
            rawYIntensity,
            genotype,
            genotypeScore,
            normalizedXIntensity,
            normalizedYIntensity,
            RIlmn,
            thetaIlmn,
            bAlleleFreq,
            logRRatio,
        }
    }

    pub fn fromCsv<'a>(csvString: impl Into<Option<&'a str>>) -> NativeResult<Self> {
        let text = csvString.into().ok_or(
            "java.lang.NullPointerException: Cannot invoke \"String.split(String)\" because \"csvString\" is null"
        )?;
        // String.split(",") drops trailing empties only when the separator
        // matches. An empty input therefore has one empty component.
        let mut components: Vec<_> = text.split(',').collect();
        if !text.is_empty() {
            while components.last() == Some(&"") {
                components.pop();
            }
        }
        let field = |i: usize| {
            components.get(i).copied().ok_or_else(|| {
            format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}", components.len())
        })
        };
        let int = |i| -> NativeResult<i32> { Ok(parseInt(&JStr::from(field(i)?))?) };
        let float = |i| -> NativeResult<f32> {
            let s = field(i)?.trim_matches(|c| c <= ' ');
            // FormatUtil rounds hex and decimal literals directly to binary32.
            // Its metric-specific missing markers are invalid in Float.parseFloat.
            let result = if matches!(s, "?" | "-?") {
                Err(format!("For input string: \"{s}\""))
            } else {
                FormatUtil::new().parseFloat(s)
            };
            result.map_err(|error| format!("java.lang.NumberFormatException: {error}").into())
        };
        // Access and parse in declaration order so earlier malformed tokens
        // win over a missing later field. Components after logRRatio are ignored.
        Ok(Self::new(
            int(0)?,
            int(1)?,
            int(2)? as i8,
            float(3)?,
            float(4)?,
            float(5)?,
            float(6)?,
            float(7)?,
            float(8)?,
            float(9)?,
        ))
    }
}

// Retained for the existing GtcToVcf caller until that command is migrated.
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
