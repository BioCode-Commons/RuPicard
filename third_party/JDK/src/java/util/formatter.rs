//! Java 17 US-locale Formatter for one boxed Double.
//! Validate the format before substituting any arguments. Conversion failures
//! occur in argument order, after syntax and flag validation.
use crate::java::lang::double;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FormatError {
    pub class: &'static str,
    pub message: String,
}

macro_rules! fail {
    ($name:literal, $($arg:tt)*) => {{
        return Err(FormatError { class: concat!("java.util.", $name), message: format!($($arg)*) })
    }};
}
type Result<T> = std::result::Result<T, FormatError>;

#[derive(Debug)]
pub struct DoubleFormat<'a> {
    parts: Vec<Part<'a>>,
}

#[derive(Debug)]
enum Part<'a> {
    Text(&'a str),
    Field(Field<'a>),
}

#[derive(Debug)]
struct Field<'a> {
    index: Option<usize>,
    flags: &'a str,
    width: Option<usize>,
    precision: Option<usize>,
    date: Option<char>,
    conversion: char,
}

const FLAGS: &str = "-#+ 0,(<";

fn take_digits<'a>(rest: &mut &'a str) -> &'a str {
    let len = rest.bytes().take_while(u8::is_ascii_digit).count();
    let (number, after) = rest.split_at(len);
    *rest = after;
    number
}

fn unknown(s: &str) -> FormatError {
    FormatError {
        class: "java.util.UnknownFormatConversionException",
        message: format!("Conversion = '{s}'"),
    }
}

impl<'a> Field<'a> {
    fn parse(rest: &mut &'a str) -> Result<Self> {
        let raw = *rest;
        let malformed = || unknown(raw.chars().next().map_or("%", |c| &raw[..c.len_utf8()]));
        let maybe_index = take_digits(rest);
        let indexed = !maybe_index.is_empty() && rest.starts_with('$');
        if indexed {
            *rest = &rest[1..];
        } else {
            *rest = raw;
        }
        let n = rest
            .bytes()
            .take_while(|b| FLAGS.as_bytes().contains(b))
            .count();
        let flags = &rest[..n];
        *rest = &rest[n..];
        let width = take_digits(rest);
        let mut precision = "";
        if rest.starts_with('.') {
            *rest = &rest[1..];
            precision = take_digits(rest);
            if precision.is_empty() {
                return Err(malformed());
            }
        }
        let date = rest.chars().next().filter(|c| matches!(c, 't' | 'T'));
        if date.is_some() {
            *rest = &rest[1..];
        }
        let conversion = rest
            .chars()
            .next()
            .filter(|c| c.is_ascii_alphabetic() || *c == '%')
            .ok_or_else(malformed)?;
        *rest = &rest[1..];
        let index = if indexed {
            match maybe_index.parse::<i32>() {
                Ok(0) => fail!(
                    "IllegalFormatArgumentIndexException",
                    "Illegal format argument index = 0"
                ),
                Ok(i) => Some(i as usize),
                Err(_) => fail!(
                    "IllegalFormatArgumentIndexException",
                    "Format argument index: (not representable as int)"
                ),
            }
        } else {
            None
        };
        for (i, flag) in flags.char_indices() {
            if flags[..i].contains(flag) {
                fail!("DuplicateFormatFlagsException", "Flags = '{flag}'");
            }
        }
        let width = if width.is_empty() {
            None
        } else {
            match width.parse::<i32>() {
                Ok(n) => Some(n as usize),
                Err(_) => fail!("IllegalFormatWidthException", "{}", i32::MIN),
            }
        };
        let precision = if precision.is_empty() {
            None
        } else {
            match precision.parse::<i32>() {
                Ok(n) => Some(n as usize),
                Err(_) => fail!("IllegalFormatPrecisionException", "{}", i32::MIN),
            }
        };
        let field = Self {
            index,
            flags,
            width,
            precision,
            date,
            conversion,
        };
        field.check()?;
        Ok(field)
    }

    fn has(&self, c: char) -> bool {
        self.flags.contains(c)
    }
    fn ordered_flags(&self) -> String {
        FLAGS.chars().filter(|&c| self.has(c)).collect()
    }
    fn specifier(&self) -> String {
        let mut s = String::from("%");
        s.push_str(&self.ordered_flags());
        if let Some(index) = self.index.filter(|_| !self.has('<')) {
            s.push_str(&format!("{index}$"));
        }
        if let Some(width) = self.width {
            s.push_str(&width.to_string());
        }
        if let Some(precision) = self.precision {
            s.push_str(&format!(".{precision}"));
        }
        if let Some(t) = self.date {
            s.push(t);
        }
        s.push(self.conversion);
        s
    }
    fn reject(&self, flags: &str) -> Result<()> {
        if let Some(c) = flags.chars().find(|&c| self.has(c)) {
            let conv = if self.date.is_some() {
                self.conversion
            } else {
                self.conversion.to_ascii_lowercase()
            };
            fail!(
                "FormatFlagsConversionMismatchException",
                "Conversion = {conv}, Flags = {c}"
            );
        }
        Ok(())
    }
    fn no_precision(&self) -> Result<()> {
        if let Some(p) = self.precision {
            fail!("IllegalFormatPrecisionException", "{p}");
        }
        Ok(())
    }
    fn needs_width(&self, numeric: bool) -> Result<()> {
        if self.width.is_none() && (self.has('-') || numeric && self.has('0')) {
            fail!("MissingFormatWidthException", "{}", self.specifier());
        }
        Ok(())
    }
    fn illegal_flags(&self) -> Result<()> {
        fail!(
            "IllegalFormatFlagsException",
            "Flags = '{}'",
            self.ordered_flags()
        )
    }
    fn check(&self) -> Result<()> {
        let c = self.conversion;
        if self.date.is_some() {
            self.no_precision()?;
            if !"HIklMSLNpzZsQBbhAaCYyjmdeRTrDFc".contains(c) {
                return Err(unknown(&format!("t{c}")));
            }
            self.reject("#+ 0,(")?;
            return self.needs_width(false);
        }
        match c {
            '%' => {
                self.no_precision()?;
                if !matches!(self.flags, "" | "-") {
                    return self.illegal_flags();
                }
                self.needs_width(false)
            }
            'n' => {
                self.no_precision()?;
                if let Some(w) = self.width {
                    fail!("IllegalFormatWidthException", "{w}");
                }
                if !self.flags.is_empty() {
                    return self.illegal_flags();
                }
                Ok(())
            }
            's' | 'S' | 'b' | 'B' | 'h' | 'H' => {
                if !matches!(c, 's' | 'S') {
                    self.reject("#")?;
                }
                self.needs_width(false)?;
                self.reject("+ 0,(")
            }
            'c' | 'C' => {
                self.no_precision()?;
                self.reject("#+ 0,(")?;
                self.needs_width(false)
            }
            'f' | 'e' | 'E' | 'g' | 'G' | 'a' | 'A' | 'd' | 'o' | 'x' | 'X' => {
                self.needs_width(true)?;
                if (self.has('+') && self.has(' ')) || (self.has('-') && self.has('0')) {
                    return self.illegal_flags();
                }
                if matches!(c, 'd' | 'o' | 'x' | 'X') {
                    self.no_precision()?;
                }
                self.reject(match c.to_ascii_lowercase() {
                    'g' | 'd' => "#",
                    'a' => "(,",
                    'e' | 'o' | 'x' => ",",
                    _ => "",
                })
            }
            _ => Err(unknown(&c.to_string())),
        }
    }
}

impl<'a> DoubleFormat<'a> {
    pub fn parse(mut pattern: &'a str) -> Result<Self> {
        let mut parts = Vec::new();
        while let Some((text, after)) = pattern.split_once('%') {
            if !text.is_empty() {
                parts.push(Part::Text(text));
            }
            pattern = after;
            parts.push(Part::Field(Field::parse(&mut pattern)?));
        }
        if !pattern.is_empty() {
            parts.push(Part::Text(pattern));
        }
        Ok(Self { parts })
    }

    pub fn format(&self, value: f64) -> Result<String> {
        let mut previous = false;
        let mut implicit = false;
        let mut out = String::new();
        for part in &self.parts {
            match part {
                Part::Text(s) => out.push_str(s),
                Part::Field(field) => {
                    if field.date.is_none() && matches!(field.conversion, '%' | 'n') {
                        field
                            .write_text(&mut out, if field.conversion == '%' { "%" } else { "\n" });
                        continue;
                    }
                    let available = if field.has('<') {
                        previous
                    } else if let Some(index) = field.index {
                        index == 1
                    } else {
                        !std::mem::replace(&mut implicit, true)
                    };
                    if !available {
                        fail!(
                            "MissingFormatArgumentException",
                            "Format specifier '{}'",
                            field.specifier()
                        );
                    }
                    previous = true;
                    field.write_double(&mut out, value)?;
                }
            }
        }
        Ok(out)
    }
}

fn pad(out: &mut String, c: char, n: usize) {
    out.extend(std::iter::repeat_n(c, n));
}

impl Field<'_> {
    fn write_text(&self, out: &mut String, s: &str) {
        let text = &s[..self.precision.unwrap_or(s.len()).min(s.len())];
        let width = self.width.unwrap_or(0).saturating_sub(text.len());
        if !self.has('-') {
            pad(out, ' ', width);
        }
        if self.conversion.is_ascii_uppercase() {
            out.push_str(&text.to_ascii_uppercase());
        } else {
            out.push_str(text);
        }
        if self.has('-') {
            pad(out, ' ', width);
        }
    }
    fn write_double(&self, out: &mut String, value: f64) -> Result<()> {
        let c = self.conversion.to_ascii_lowercase();
        if self.date.is_some() || matches!(c, 'd' | 'x' | 'o' | 'c') {
            let conversion = if self.date.is_some() {
                self.conversion
            } else {
                c
            };
            fail!(
                "IllegalFormatConversionException",
                "{conversion} != java.lang.Double"
            );
        }
        match c {
            's' => {
                self.reject("#")?;
                self.write_text(out, &double::toString(value));
            }
            'b' => self.write_text(out, "true"),
            'h' => {
                let bits = if value.is_nan() {
                    0x7ff8000000000000
                } else {
                    value.to_bits()
                };
                let hash = ((bits >> 32) ^ bits) as u32;
                self.write_text(out, &format!("{hash:x}"));
            }
            _ => self.write_number(out, value, c),
        }
        Ok(())
    }
    fn write_number(&self, out: &mut String, value: f64, c: char) {
        let upper = self.conversion.is_ascii_uppercase();
        let (sign, tail) = if value.is_nan() {
            ("", "")
        } else if value.is_sign_negative() {
            if self.has('(') { ("(", ")") } else { ("-", "") }
        } else if self.has('+') {
            ("+", "")
        } else if self.has(' ') {
            (" ", "")
        } else {
            ("", "")
        };
        let prefix = if c == 'a' && value.is_finite() {
            if upper { "0X" } else { "0x" }
        } else {
            ""
        };
        let mut number = if !value.is_finite() {
            double::toString(value.abs())
        } else if c == 'a' {
            hexadecimal(value.abs(), self.precision)
        } else {
            decimal(
                value.abs(),
                c,
                self.precision.unwrap_or(6),
                self.has('#'),
                self.has(','),
            )
        };
        if upper {
            number.make_ascii_uppercase();
        }
        let zeros = self.has('0') && value.is_finite();
        // Java computes hexadecimal zero padding on the rounded, shortest
        // significand before appending zeros to satisfy an explicit precision.
        let extra = if zeros && c == 'a' && self.precision.is_some() {
            let fractional = number
                .split_once('.')
                .unwrap()
                .1
                .split(['p', 'P'])
                .next()
                .unwrap();
            fractional.len() - fractional.trim_end_matches('0').len().max(1)
        } else {
            0
        };
        let width = self
            .width
            .unwrap_or(0)
            .saturating_sub(sign.len() + prefix.len() + number.len() + tail.len() - extra);
        if !self.has('-') && !zeros {
            pad(out, ' ', width);
        }
        out.push_str(sign);
        out.push_str(prefix);
        if zeros {
            pad(out, '0', width);
        }
        out.push_str(&number);
        out.push_str(tail);
        if self.has('-') {
            pad(out, ' ', width);
        }
    }
}

// Hexadecimal precision counts digits following the point. Round discarded
// binary bits to nearest even, including the carry into the next exponent.
fn hexadecimal(value: f64, precision: Option<usize>) -> String {
    let raw = value.to_bits();
    let mut exponent = (raw >> 52) as i32 - 1023;
    let mut fract = raw & ((1_u64 << 52) - 1);
    let mut leading = '1';
    let count = precision.map(|p| p.max(1));
    if raw == 0 {
        leading = '0';
        exponent = 0;
    } else if exponent == -1023 {
        if count.is_some_and(|n| n < 13) {
            let shift = fract.leading_zeros() - 11;
            fract = (fract << shift) & ((1_u64 << 52) - 1);
            exponent = -1022 - shift as i32;
        } else {
            leading = '0';
            exponent = -1022;
        }
    }
    if let Some(digits) = count.filter(|&p| p < 13) {
        let drop_bits = 52 - 4 * digits;
        let low = fract & ((1_u64 << drop_bits) - 1);
        let half = 1_u64 << (drop_bits - 1);
        let mut kept = fract >> drop_bits;
        if low > half || low == half && kept & 1 != 0 {
            kept += 1;
        }
        fract = kept << drop_bits;
        if fract == 1_u64 << 52 {
            fract = 0;
            exponent += 1;
        }
    }
    let raw_digits = format!("{fract:013x}");
    let len = count.unwrap_or_else(|| raw_digits.trim_end_matches('0').len().max(1));
    let mut s = format!("{leading}.{}", &raw_digits[..len.min(13)]);
    pad(&mut s, '0', len.saturating_sub(13));
    s.push('p');
    s.push_str(&exponent.to_string());
    s
}

// Formatter rounds the decimal sequence half up. Multiplying a binary score
// by a power of ten can put a midpoint on the wrong side of the threshold.
fn decimal(value: f64, style: char, precision: usize, alternate: bool, group: bool) -> String {
    let places = if style == 'g' {
        precision.saturating_sub(1)
    } else {
        precision
    };
    let text = double::toString(value);
    let (mantissa, scale) = text.split_once('E').map_or((text.as_str(), 0), |(m, e)| {
        (m, e.parse::<i32>().expect("Double.toString exponent"))
    });
    let decimal = mantissa.find('.').unwrap_or(mantissa.len()) as i32 + scale;
    let mut digits = mantissa.bytes().filter(|&b| b != b'.').collect::<Vec<_>>();
    let leading = digits.iter().position(|&n| n != b'0').unwrap_or(0);
    let mut exponent = decimal - leading as i32 - 1;
    let integer = if style == 'f' {
        decimal.max(1) as usize
    } else {
        1
    };
    if style != 'f' {
        digits.drain(..leading);
    } else if decimal < 1 {
        digits.splice(..0, std::iter::repeat_n(b'0', (1 - decimal) as usize));
    }
    let rounded = integer + places;
    let mut carry = digits.get(rounded).is_some_and(|&x| x >= b'5');
    digits.resize(rounded, b'0');
    for d in digits.iter_mut().rev() {
        if !carry {
            break;
        }
        if *d == b'9' {
            *d = b'0';
        } else {
            *d += 1;
            carry = false;
        }
    }
    if carry {
        if style == 'f' {
            digits.insert(0, b'1');
        } else {
            digits[0] = b'1';
            exponent += 1;
        }
    }
    let mut fraction = places;
    let fixed = style == 'f' || (style == 'g' && exponent >= -4 && exponent <= places as i32);
    if style == 'g' && fixed {
        if exponent < 0 {
            digits.splice(..0, std::iter::repeat_n(b'0', (-exponent) as usize));
        }
        fraction = (places as i64 - i64::from(exponent)) as usize;
    }
    let point = digits.len() - fraction;
    if fraction != 0 || alternate {
        digits.insert(point, b'.');
    }
    if fixed && group {
        let mut start = point;
        while start > 3 {
            start -= 3;
            digits.insert(start, b',');
        }
    }
    if !fixed {
        digits.extend_from_slice(format!("e{exponent:+03}").as_bytes());
    }
    String::from_utf8(digits).expect("ASCII decimal digits")
}
