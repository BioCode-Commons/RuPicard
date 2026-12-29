//! Port of picard.arrays.illumina.InfiniumGTCRecord.
#![allow(non_snake_case)]

use crate::helpers::exceptions;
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
        let text = csvString.into().ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"String.split(String)\" because \"csvString\" is null",
            )
        })?;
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
                exceptions::error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {i} out of bounds for length {}", components.len()),
                )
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
            result.map_err(|error| {
                exceptions::error("java.lang.NumberFormatException", error.to_string()).into()
            })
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
