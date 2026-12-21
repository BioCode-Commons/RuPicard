//! Native implementation of picard.illumina.parser.readers.PosFileReader.
use super::abstract_illumina_position_file_reader::{
    AbstractIlluminaPositionFileReader, JResult, JavaException, PositionInfo, PositionReader,
};
use crate::picard::util::{
    abstract_input_parser::{InputParser, ParseError},
    basic_input_parser::BasicInputParser,
};
use std::path::Path;

pub struct PosFileReader {
    base: AbstractIlluminaPositionFileReader,
    parser: BasicInputParser,
}

const PICARD: &str = "picard.PicardException";

fn fail(class: &'static str, message: String) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}
fn parser_error(error: ParseError) -> JavaException {
    let class = match error {
        ParseError::EmptyInputs => "java.lang.IllegalArgumentException",
        ParseError::AlreadyIterating => "java.lang.IllegalStateException",
        ParseError::Exhausted => "java.util.NoSuchElementException",
        ParseError::Remove => "java.lang.UnsupportedOperationException",
        ParseError::Open(..) => "htsjdk.samtools.util.RuntimeIOException",
        ParseError::NegativeWidth(_) => "java.lang.NegativeArraySizeException",
        ParseError::Wide { .. } | ParseError::Read(..) => PICARD,
    };
    fail(class, error.to_string())
}

// A hexadecimal literal can lie immediately above a binary32 midpoint. Keep
// at least 29 significant bits and fold any omitted non-zero digits into the
// low bit so the final binary32 conversion still rounds once, ties to even.
fn hexadecimal(text: &str) -> Option<f32> {
    let (mantissa, exponent) = text.split_once(['p', 'P'])?;
    let digits = exponent.strip_prefix(['+', '-']).unwrap_or(exponent);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let magnitude = digits.bytes().fold(0i64, |n, b| {
        n.saturating_mul(10).saturating_add(i64::from(b - b'0'))
    });
    let mut scale = if exponent.starts_with('-') {
        -magnitude
    } else {
        magnitude
    };
    let (mut n, mut dot, mut any) = (0u32, false, false);
    for c in mantissa.chars() {
        if c == '.' && !dot {
            dot = true;
            continue;
        }
        let d = c.to_digit(16)?;
        any = true;
        if dot {
            scale = scale.saturating_sub(4);
        }
        if n < 1 << 28 {
            n = (n << 4) | d;
        } else {
            scale = scale.saturating_add(4);
            n |= u32::from(d != 0);
        }
    }
    if !any {
        return None;
    }
    // The clamped powers are exact in binary64 and already outside binary32 range.
    let power = f64::from_bits(((scale.clamp(-200, 200) + 1023) as u64) << 52);
    Some((f64::from(n) * power) as f32)
}

fn parse_float(value: &str) -> Option<f32> {
    let signed = value.trim_matches(|c: char| c <= ' ');
    let body = signed.strip_prefix(['+', '-']).unwrap_or(signed);
    let value = match body {
        "NaN" => return Some(f32::NAN),
        "Infinity" => f32::INFINITY,
        _ => {
            let number = body.strip_suffix(['d', 'D', 'f', 'F']).unwrap_or(body);
            if let Some(hex) = number
                .strip_prefix("0x")
                .or_else(|| number.strip_prefix("0X"))
            {
                hexadecimal(hex)?
            } else {
                // Rust also accepts case-insensitive inf / nan and an initial sign.
                if !number.starts_with(|c: char| c.is_ascii_digit() || c == '.') {
                    return None;
                }
                number.parse::<f32>().ok()?
            }
        }
    };
    Some(if signed.starts_with('-') {
        -value
    } else {
        value
    })
}

impl PosFileReader {
    pub fn new(file: impl AsRef<Path>) -> JResult<Self> {
        let base = AbstractIlluminaPositionFileReader::new(&file)?;
        let parser = BasicInputParser::files(true, &[file.as_ref().to_string_lossy().into_owned()])
            .map_err(parser_error)?;
        Ok(Self { base, parser })
    }

    pub fn close(&mut self) {
        self.parser.close();
    }
}

impl PositionReader for PosFileReader {
    fn base(&self) -> &AbstractIlluminaPositionFileReader {
        &self.base
    }

    fn unsafe_next_info(&mut self) -> JResult<PositionInfo> {
        let row = self.parser.next_fields().map_err(parser_error)?;
        if row.len() != 2 {
            return Err(fail(
                PICARD,
                format!(
                    "Pos file number of values != 2, found ({}){}",
                    row.len(),
                    self.make_exception_msg()
                ),
            ));
        }
        let bad_number = || {
            fail(
                PICARD,
                format!("Bad x or y value in {}", self.make_exception_msg()),
            )
        };
        let coord = |field: &Option<String>| {
            let value = field.as_deref().ok_or(JavaException {
                class: "java.lang.NullPointerException",
                message: None,
            })?;
            parse_float(value).ok_or_else(bad_number)
        };
        let x = coord(&row[0])?;
        let y = coord(&row[1])?;
        if x < 0.0 || y < 0.0 {
            return Err(bad_number());
        }
        PositionInfo::new(x, y, self.base.get_lane(), self.base.get_tile())
    }

    fn make_exception_msg(&self) -> String {
        format!(
            "pos file( {} ) on line number( {} ) with current line = {}",
            self.parser.getFileName(),
            self.parser.getCurrentLineNumber(),
            self.parser.getCurrentLine().unwrap_or("null")
        )
    }

    fn has_next(&mut self) -> JResult<bool> {
        self.parser.has_next().map_err(parser_error)
    }
}

#[cfg(test)]
mod tests {
    use super::parse_float;
    #[test]
    fn java_float_literal_boundaries() {
        for (token, bits) in [
            ("-0.0F", 0x8000_0000),
            ("+0X.8P1d", 0x3f80_0000),
            ("0x1.000001p0", 0x3f80_0000),
            ("0x1.00000100000000000000000000001p0", 0x3f80_0001),
            ("0x1.000003p0", 0x3f80_0002),
            ("0x1p-150", 0),
            ("0x1.000000000001p-150", 1),
            ("0x01p+999999999999999999999999999", 0x7f80_0000),
            ("-NaN", 0x7fc0_0000),
            ("0x0p9999", 0),
            ("1.000000059604644775390626D", 0x3f80_0001),
        ] {
            assert_eq!(parse_float(token).map(f32::to_bits), Some(bits), "{token}");
        }
        for token in [
            "inf",
            "NaNF",
            "-nan",
            "0xf",
            "1_0",
            "0x.p1",
            "0x1p",
            "--5",
            "0x1p-+4",
            "InfinityD",
        ] {
            assert!(parse_float(token).is_none(), "{token}");
        }
    }
}
