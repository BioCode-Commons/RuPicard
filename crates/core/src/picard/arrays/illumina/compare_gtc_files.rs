//! Port of picard.arrays.illumina.CompareGtcFiles.
#![allow(non_snake_case)]

use super::infinium_gtc_file::InfiniumGTCFile;
use crate::helpers::{exceptions, lifecycle};
use crate::helpers::{exceptions::caused, exceptions::picard_error};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::lang::double;
use std::fmt;

#[derive(Default)]
pub struct CompareGtcFiles {
    errors: Vec<String>,
    info: bool,
    warnings: bool,
}

// Method.invoke boxes primitive return values. Java distinguishes the two
// signed zeroes, but regards all NaN encodings of the same type as equal.
#[derive(Clone, Copy, PartialEq)]
enum Scalar<'a> {
    Text(&'a str),
    Integer(i32),
    Long(i64),
    Float(u32),
    Double(u64),
}

impl Scalar<'_> {
    fn float(value: f32) -> Self {
        Self::Float(if value.is_nan() { f32::NAN } else { value }.to_bits())
    }
    fn double(value: f64) -> Self {
        Self::Double(if value.is_nan() { f64::NAN } else { value }.to_bits())
    }
    fn zero(self) -> bool {
        // Object.equals(0) and Object.equals(0.0f) never match a Long or Double.
        matches!(self, Self::Integer(0) | Self::Float(0))
    }
}

impl fmt::Display for Scalar<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Text(v) => f.write_str(v),
            Self::Integer(v) => write!(f, "{v}"),
            Self::Long(v) => write!(f, "{v}"),
            Self::Double(bits) => f.write_str(&double::toString(f64::from_bits(bits))),
            Self::Float(bits) => f.write_str(&double::floatToString(f32::from_bits(bits))),
        }
    }
}

trait ArrayElement: Copy {
    fn equal(self, other: Self) -> NativeResult<bool>;
}

impl ArrayElement for i8 {
    fn equal(self, other: Self) -> NativeResult<bool> {
        Ok(self == other)
    }
}
impl ArrayElement for i32 {
    fn equal(self, other: Self) -> NativeResult<bool> {
        Ok(self == other)
    }
}
impl ArrayElement for f32 {
    fn equal(self, other: Self) -> NativeResult<bool> {
        if self.is_nan() || other.is_nan() {
            return Ok(self.is_nan() && other.is_nan());
        }
        // Even equal infinities reach BigDecimal.valueOf and fail there.
        if self.is_infinite() || other.is_infinite() {
            return Err(exceptions::error("java.lang.NumberFormatException", r#"Character I is neither a decimal digit number, decimal point, nor "e" notation exponential mark."#).into());
        }
        // BigDecimal.valueOf widens Float to double before ROUND_DOWN at
        // scale three. Multiplying an f32 significand by 1000 = 125 * 8
        // needs at most 31 bits, so this f64 product is exact. Where adjacent
        // f32s can share a thousandth, the double spelling preserves its side
        // of the boundary. Beyond that range unequal f32s remain distinct.
        // Checked against java_behavior::decimal for all pairs of adjacent finite floats.
        Ok((f64::from(self) * 1000.0).trunc() == (f64::from(other) * 1000.0).trunc())
    }
}

impl CompareGtcFiles {
    pub fn doWork(&mut self, inputs: &[String], bpm: &str, verbosity: &str) -> NativeResult<i32> {
        self.info = matches!(verbosity, "INFO" | "DEBUG");
        self.warnings = verbosity != "ERROR";
        IOUtil::assertFilesAreReadable(inputs)?;
        IOUtil::assertFileIsReadable(bpm)?;

        let open = |index: usize| {
            let file = inputs.get(index).ok_or_else(|| {
                exceptions::error(
                    "java.lang.IndexOutOfBoundsException",
                    format!("Index {index} out of bounds for length {}", inputs.len()),
                )
            })?;
            InfiniumGTCFile::new(file, bpm)
        };
        let result = (|| -> NativeResult<i32> {
            let mut first = open(0)?;
            let compared = open(1).and_then(|mut second| {
                let comparison = self.compareGTCFiles(&first, &second);
                comparison.and(second.close())
            });
            compared.and(first.close())?;
            for error in &self.errors {
                lifecycle::log("CompareGtcFiles").error([error]);
            }
            Ok(i32::from(!self.errors.is_empty()))
        })();
        result.map_err(|error| {
            if exceptions::class_of(&*error) == Some("java.lang.OutOfMemoryError") {
                error
            } else {
                caused(picard_error("File error: "), error).into()
            }
        })
    }

    fn compareGTCFiles(&mut self, a: &InfiniumGTCFile, b: &InfiniumGTCFile) -> NativeResult<()> {
        // Public zero-argument getters in the reference CLI's getMethods()
        // order, excluding getClass, dates, sample name/plate/well and entry
        // count. Order determines which missing percentile getter fails first.
        let invocation = |cause: Box<dyn std::error::Error>| {
            caused(
                exceptions::without_message("java.lang.reflect.InvocationTargetException"),
                cause,
            )
        };
        macro_rules! scalar {
            ($getter:ident,$kind:ident) => {
                self.compare(
                    Some(Scalar::$kind(a.$getter())),
                    Some(Scalar::$kind(b.$getter())),
                    stringify!($getter),
                )
            };
        }
        macro_rules! text {
            ($getter:ident) => {
                self.compare(
                    a.$getter().map(Scalar::Text),
                    b.$getter().map(Scalar::Text),
                    stringify!($getter),
                )
            };
        }
        macro_rules! percentile {
            ($getter:ident) => {
                self.compare(
                    Some(Scalar::Integer(a.$getter().map_err(invocation)?)),
                    Some(Scalar::Integer(b.$getter().map_err(invocation)?)),
                    stringify!($getter),
                )
            };
        }
        macro_rules! array {
            ($getter:ident) => {
                self.compareArrays(a.$getter(), b.$getter(), stringify!($getter))?
            };
        }
        percentile!(getP95Red);
        scalar!(getNumCalls, Integer);
        scalar!(getNumberOfSnps, Integer);
        scalar!(getNumNoCalls, Integer);
        scalar!(getNumIntensityOnly, Integer);
        scalar!(getCallRate, double);
        text!(getSnpManifest);
        text!(getGender);
        array!(getRawControlXIntensities);
        text!(getAutoCallVersion);
        percentile!(getP95Green);
        text!(getScannerName);
        scalar!(getPloidy, Integer);
        scalar!(getHetPercent, double);
        text!(getClusterFile);
        array!(getRawControlYIntensities);
        scalar!(getPmtGreen, Integer);
        scalar!(getPmtRed, Integer);
        text!(getScannerVersion);
        text!(getImagingUser);
        scalar!(getPloidyType, Integer);
        percentile!(getP05Red);
        percentile!(getP50Red);
        percentile!(getP05Green);
        percentile!(getP50Green);
        scalar!(getLogRDev, float);
        scalar!(getP10GC, float);
        scalar!(getP50GC, float);
        scalar!(getAaCalls, Long);
        scalar!(getBbCalls, Long);
        text!(getSentrixBarcode);
        scalar!(getDx, Integer);
        self.compareArrayOfArrays(a.getBaseCalls(), b.getBaseCalls(), "getBaseCalls")?;
        scalar!(getAbCalls, Integer);
        array!(getRawXIntensities);
        array!(getRawYIntensities);
        array!(getNormalizedXIntensities);
        array!(getNormalizedYIntensities);
        array!(getbAlleleFreqs);
        array!(getLogRRatios);
        array!(getRIlmn);
        array!(getThetaIlmn);
        array!(getGenotypeBytes);
        array!(getGenotypeScores);
        text!(getIdentifier);
        Ok(())
    }

    // In 3.5.0 InfiniumDataFile.getFileVersion is package-private and is
    // therefore absent from Class.getMethods(). Retain the original branch.
    #[allow(dead_code)]
    fn compareVersions(&self, a: i32, b: i32) {
        if a != b && self.warnings {
            lifecycle::log("CompareGtcFiles")
                .warnLazy(|| format!("File versions do not match ( {a} vs {b} )"));
        }
    }

    fn compare(&mut self, a: Option<Scalar<'_>>, b: Option<Scalar<'_>>, name: &str) {
        if self.checkNulls(a.map(Scalar::zero), b.map(Scalar::zero), name) {
            return;
        }
        let mut errors = Vec::new();
        if let (Some(a), Some(b)) = (a, b)
            && a != b
        {
            errors.push(format!("{name} does not match ( {a} vs {b} )"));
        }
        self.checkErrors(name, errors);
    }

    fn compareArrays<T: ArrayElement>(
        &mut self,
        a: Option<&[T]>,
        b: Option<&[T]>,
        name: &str,
    ) -> NativeResult<()> {
        if self.checkNulls(a.map(|_| false), b.map(|_| false), name) {
            return Ok(());
        }
        let mut errors = Vec::new();
        let differences = Self::arrayDifferences(a.unwrap(), b.unwrap(), name, &mut errors)?;
        if differences > 0 {
            errors.push(format!(
                "{name} do not match. {differences} elements of the array differ."
            ));
        }
        self.checkErrors(name, errors);
        Ok(())
    }

    fn arrayDifferences<T: ArrayElement>(
        a: &[T],
        b: &[T],
        name: &str,
        errors: &mut Vec<String>,
    ) -> NativeResult<i32> {
        let mut count = 0;
        if a.len() != b.len() {
            errors.push(format!(
                "{name} do not match. Arrays of different lengths. ( {} vs {} )",
                a.len(),
                b.len()
            ));
        } else {
            for (&x, &y) in a.iter().zip(b) {
                if !x.equal(y)? {
                    count += 1;
                }
            }
        }
        Ok(count)
    }

    fn compareArrayOfArrays(
        &mut self,
        a: Option<&[[i8; 2]]>,
        b: Option<&[[i8; 2]]>,
        name: &str,
    ) -> NativeResult<()> {
        if self.checkNulls(a.map(|_| false), b.map(|_| false), name) {
            return Ok(());
        }
        let (a, b) = (a.unwrap(), b.unwrap());
        let mut errors = Vec::new();
        if a.len() != b.len() {
            errors.push(format!(
                "{name} do not match. Arrays of different lengths. ( {} vs {} )",
                a.len(),
                b.len()
            ));
        } else {
            let mut count = 0i32;
            for (x, y) in a.iter().zip(b) {
                count = count.wrapping_add(Self::arrayDifferences(x, y, name, &mut errors)?);
            }
            if count > 0 {
                errors.push(format!(
                    "{name} do not match. {count} elements of the array differ."
                ));
            }
        }
        self.checkErrors(name, errors);
        Ok(())
    }

    fn checkErrors(&mut self, name: &str, errors: Vec<String>) {
        if !errors.is_empty() {
            self.errors.extend(errors);
        } else if self.info {
            lifecycle::log("CompareGtcFiles").info([name, " IDENTICAL"]);
        }
    }

    // None represents null. Some(true) represents a boxed Integer 0 or
    // Float +0.0, and all other present values (including arrays) are false.
    fn checkNulls(&self, a: Option<bool>, b: Option<bool>, name: &str) -> bool {
        let message = match (a, b) {
            (None, None) => "is missing from both files.  Strange.",
            (None, _) | (_, None) => "is missing from one of the files. Version mismatch likely",
            (Some(x), Some(y)) if x != y => "is not in both files. Version mismatch likely",
            _ => return false,
        };
        if self.warnings {
            lifecycle::log("CompareGtcFiles").warn(["Field ", name, " ", message]);
        }
        true
    }
}
