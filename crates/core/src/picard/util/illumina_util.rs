/*
 * The MIT License
 *
 * Copyright (c) 2011 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */
//! Port of picard/util/IlluminaUtil.java (owner: U-ADAPTER).

use super::adapter_pair::AdapterPair;
use ruhtsjdk::htsjdk::samtools::util::{
    FormatUtil, SequenceUtil, SolexaQualityConverter, StringUtil,
};
use rupicard_jdk::java::lang::{
    integer,
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::sync::{Arc, LazyLock, Mutex, MutexGuard};

pub const BARCODE_DELIMITER: &str = "-";
pub struct IlluminaUtil;

fn error(class: &'static str, message: impl Into<JStr>) -> JavaException {
    JavaException {
        class,
        message: Some(message.into()),
    }
}
fn null(message: &'static str) -> JavaException {
    error("java.lang.NullPointerException", message)
}
fn null_qualities() -> JavaException {
    null(r#"Cannot read the array length because "solexaQuals" is null"#)
}
const BOUNDS: &str = "java.lang.ArrayIndexOutOfBoundsException";

#[allow(non_snake_case)]
impl IlluminaUtil {
    pub fn getTileFromReadName(read_name: Option<&JStr>) -> JResult<Option<i32>> {
        let name = read_name.ok_or_else(|| {
            null(r#"Cannot invoke "String.indexOf(int)" because "readName" is null"#)
        })?;
        let mut positions = name
            .as_units()
            .iter()
            .enumerate()
            .filter_map(|(i, &c)| (c == u16::from(b':')).then_some(i));
        let (Some(first), Some(second), Some(third)) =
            (positions.next(), positions.next(), positions.next())
        else {
            return Ok(None);
        };
        if first == 0 {
            return Ok(None);
        }
        let tile = JStr::from_slice(&name.as_units()[second + 1..third]);
        integer::parseInt(&tile).map(Some)
    }
    pub fn makePhredBinaryFromSolexaQualityAscii_1_3(qualities: Option<&JStr>) -> JResult<Vec<u8>> {
        let text = qualities.ok_or_else(|| {
            null(r#"Cannot invoke "String.length()" because "solexaQualities" is null"#)
        })?;
        Self::makePhredBinaryFromSolexaQualityAscii_1_3Range(Some(text), 0, text.length())
    }
    pub fn makePhredBinaryFromSolexaQualityAscii_1_3Range(
        qualities: Option<&JStr>,
        offset: i32,
        length: i32,
    ) -> JResult<Vec<u8>> {
        let text = qualities.ok_or_else(null_qualities)?;
        // StringUtil allocates first and copies the low byte of each UTF-16
        // unit with signed String.getBytes(begin,end,...), even half a pair.
        if length < 0 {
            return Err(error(
                "java.lang.NegativeArraySizeException",
                length.to_string(),
            ));
        }
        let end = offset.wrapping_add(length);
        if offset < 0 || offset > end || end > text.length() {
            return Err(error(
                "java.lang.StringIndexOutOfBoundsException",
                format!("begin {offset}, end {end}, length {}", text.length()),
            ));
        }
        let mut bytes = text.as_units()[offset as usize..end as usize]
            .iter()
            .map(|&c| c as u8)
            .collect::<Vec<_>>();
        SolexaQualityConverter::getSingleton()
            .convertSolexa_1_3_QualityCharsToPhredBinary(&mut bytes);
        Ok(bytes)
    }
    pub fn convertSolexaQualityAscii_1_1_ToPhredBinary(
        qualities: Option<&mut [u8]>,
    ) -> JResult<()> {
        SolexaQualityConverter::getSingleton()
            .convertSolexaQualityCharsToPhredBinary(qualities.ok_or_else(null_qualities)?)
            .map_err(|message| error(BOUNDS, message))
    }
    pub fn getSolexaQualityCharFromFourQualities(
        qualities: Option<&[Option<JStr>]>,
        cycle_number: i32,
        formatter: Option<&FormatUtil>,
    ) -> JResult<i8> {
        let mut best = i32::MIN;
        let start = cycle_number.wrapping_sub(1).wrapping_mul(4);
        for i in start..start.wrapping_add(4) {
            let q = qualities.ok_or_else(|| {
                null(r#"Cannot load from object array because "qualities" is null"#)
            })?;
            let value = q.get(i as usize).ok_or_else(|| {
                error(
                    BOUNDS,
                    format!("Index {i} out of bounds for length {}", q.len()),
                )
            })?;
            let fmt=formatter.ok_or_else(||null(r#"Cannot invoke "htsjdk.samtools.util.FormatUtil.parseInt(String)" because "formatter" is null"#))?;
            // FormatUtil delegates to Integer.parseInt. Its Rust &str input
            // cannot express a null string or unpaired UTF-16 surrogate.
            let n = match value.as_ref() {
                Some(v) if let Ok(text) = String::from_utf16(v.as_units()) => {
                    fmt.parseInt(&text)
                        .map_err(|e| error("java.lang.NumberFormatException", e))?
                }
                other => integer::parseInt(other)?,
            };
            best = best.max(n);
        }
        let encoded = best.wrapping_add(SolexaQualityConverter::SOLEXA_ADDEND);
        if encoded > 255 {
            return Err(error(
                "picard.PicardException",
                format!("Quality too large: {best}"),
            ));
        }
        Ok(encoded as i8)
    }
    pub fn barcodeSeqsToStringList(barcodes: Option<&[Option<JStr>]>) -> JResult<JStr> {
        let values = barcodes.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.size()" because "barcodes" is null"#)
        })?;
        Self::barcodeSeqsToString(Some(values))
    }
    pub fn barcodeSeqsToString(barcodes: Option<&[Option<JStr>]>) -> JResult<JStr> {
        Self::stringSeqsToString(barcodes, Some(&JStr::from(BARCODE_DELIMITER)))
    }
    pub fn barcodeSeqsToStringBytes(barcodes: Option<&[Option<Vec<u8>>]>) -> JResult<JStr> {
        Self::byteArrayToString(barcodes, Some(&JStr::from(BARCODE_DELIMITER)))
    }
    pub fn stringSeqsToString(
        barcodes: Option<&[Option<JStr>]>,
        delimiter: Option<&JStr>,
    ) -> JResult<JStr> {
        let values = barcodes
            .ok_or_else(|| null(r#"Cannot read the array length because "<local3>" is null"#))?;
        let literal = JStr::from("null");
        let mut result = JStr::from("");
        for bc in values {
            // Java tests the current builder length. Leading empty strings
            // therefore do not count as separators.
            if !result.isEmpty() {
                result.push_jstr(delimiter.unwrap_or(&literal))
            }
            result.push_jstr(bc.as_ref().unwrap_or(&literal));
        }
        Ok(result)
    }
    pub fn byteArrayToString(
        barcodes: Option<&[Option<Vec<u8>>]>,
        delimiter: Option<&JStr>,
    ) -> JResult<JStr> {
        let rows = barcodes
            .ok_or_else(|| null(r#"Cannot read the array length because "barcodes" is null"#))?;
        let values = rows
            .iter()
            .map(|row| {
                row.as_deref()
                    .map(|b| JStr::from(StringUtil::bytesToString(b)))
            })
            .collect::<Vec<_>>();
        Self::stringSeqsToString(Some(&values), delimiter)
    }
}

/// Copyable enum identity. Each constant owns separate mutable byte arrays.
#[allow(non_camel_case_types)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum IlluminaAdapterId {
    PAIRED_END,
    INDEXED,
    SINGLE_END,
    NEXTERA_V1,
    NEXTERA_V2,
    DUAL_INDEXED,
    FLUIDIGM,
    TRUSEQ_SMALLRNA,
    ALTERNATIVE_SINGLE_END,
}

impl IlluminaAdapterId {
    pub fn name(self) -> &'static str {
        ADAPTERS[self as usize].0
    }
    pub fn ordinal(self) -> i32 {
        self as i32
    }
    /// Repeated lookups see earlier array updates. Drop the guard before
    /// acquiring the same constant again.
    pub fn pair(self) -> MutexGuard<'static, IlluminaAdapterPair> {
        PAIRS[self as usize]
            .lock()
            .unwrap_or_else(|e| e.into_inner())
    }
}

pub struct IlluminaAdapterPair {
    identity: IlluminaAdapterId,
    five_prime: Arc<JStr>,
    three_prime: Arc<JStr>,
    five_prime_read_order: JStr,
    five_prime_bytes: Vec<u8>,
    three_prime_bytes: Vec<u8>,
    five_prime_read_order_bytes: Vec<u8>,
}

static PAIRS: LazyLock<[Mutex<IlluminaAdapterPair>; 9]> = LazyLock::new(|| {
    // Java string literals are shared among constants. Each conversion
    // to a byte array allocates an independent mutable copy.
    let mut literals = std::collections::HashMap::new();
    let mut intern = |text: &'static str| {
        Arc::clone(
            literals
                .entry(text)
                .or_insert_with(|| Arc::new(JStr::from(text))),
        )
    };
    let ids = IlluminaAdapterPair::values();
    std::array::from_fn(|i| {
        let (_, five, three) = ADAPTERS[i];
        Mutex::new(IlluminaAdapterPair::new(
            ids[i],
            intern(five),
            intern(three),
        ))
    })
});
#[allow(non_snake_case)]
impl IlluminaAdapterPair {
    pub const PAIRED_END: IlluminaAdapterId = IlluminaAdapterId::PAIRED_END;
    pub const INDEXED: IlluminaAdapterId = IlluminaAdapterId::INDEXED;
    pub const SINGLE_END: IlluminaAdapterId = IlluminaAdapterId::SINGLE_END;
    pub const NEXTERA_V1: IlluminaAdapterId = IlluminaAdapterId::NEXTERA_V1;
    pub const NEXTERA_V2: IlluminaAdapterId = IlluminaAdapterId::NEXTERA_V2;
    pub const DUAL_INDEXED: IlluminaAdapterId = IlluminaAdapterId::DUAL_INDEXED;
    pub const FLUIDIGM: IlluminaAdapterId = IlluminaAdapterId::FLUIDIGM;
    pub const TRUSEQ_SMALLRNA: IlluminaAdapterId = IlluminaAdapterId::TRUSEQ_SMALLRNA;
    pub const ALTERNATIVE_SINGLE_END: IlluminaAdapterId = IlluminaAdapterId::ALTERNATIVE_SINGLE_END;
    pub const fn values() -> [IlluminaAdapterId; 9] {
        [
            Self::PAIRED_END,
            Self::INDEXED,
            Self::SINGLE_END,
            Self::NEXTERA_V1,
            Self::NEXTERA_V2,
            Self::DUAL_INDEXED,
            Self::FLUIDIGM,
            Self::TRUSEQ_SMALLRNA,
            Self::ALTERNATIVE_SINGLE_END,
        ]
    }
    pub fn valueOf(name: Option<&JStr>) -> JResult<IlluminaAdapterId> {
        let text = name.ok_or_else(|| null("Name is null"))?;
        Self::values()
            .into_iter()
            .find(|id| text.as_units().iter().copied().eq(id.name().encode_utf16()))
            .ok_or_else(|| {
                error(
                    "java.lang.IllegalArgumentException",
                    JStr::from("No enum constant picard.util.IlluminaUtil.IlluminaAdapterPair.")
                        .plus(text),
                )
            })
    }
    fn new(identity: IlluminaAdapterId, five_prime: Arc<JStr>, three_prime: Arc<JStr>) -> Self {
        let five = five_prime.to_string_lossy();
        let three_prime_bytes = StringUtil::stringToBytes(&three_prime.to_string_lossy());
        let reverse = SequenceUtil::reverseComplement(&five);
        let five_prime_bytes = StringUtil::stringToBytes(&five);
        let five_prime_read_order_bytes = StringUtil::stringToBytes(&reverse);
        Self {
            identity,
            five_prime,
            three_prime,
            five_prime_read_order: JStr::from(reverse),
            five_prime_bytes,
            three_prime_bytes,
            five_prime_read_order_bytes,
        }
    }
}
#[allow(non_snake_case)]
impl AdapterPair for IlluminaAdapterPair {
    fn get3PrimeAdapter(&self) -> Option<&JStr> {
        Some(&self.three_prime)
    }
    fn get5PrimeAdapter(&self) -> Option<&JStr> {
        Some(&self.five_prime)
    }
    fn get3PrimeAdapterInReadOrder(&self) -> Option<&JStr> {
        Some(&self.three_prime)
    }
    fn get5PrimeAdapterInReadOrder(&self) -> Option<&JStr> {
        Some(&self.five_prime_read_order)
    }
    fn get3PrimeAdapterBytes(&mut self) -> Option<&mut [u8]> {
        Some(&mut self.three_prime_bytes)
    }
    fn get5PrimeAdapterBytes(&mut self) -> Option<&mut [u8]> {
        Some(&mut self.five_prime_bytes)
    }
    fn get3PrimeAdapterBytesInReadOrder(&mut self) -> Option<&mut [u8]> {
        Some(&mut self.three_prime_bytes)
    }
    fn get5PrimeAdapterBytesInReadOrder(&mut self) -> Option<&mut [u8]> {
        Some(&mut self.five_prime_read_order_bytes)
    }
    fn getName(&self) -> &str {
        self.identity.name()
    }
}

// IlluminaUtil.IlluminaAdapterPair in original Picard 3.5.0 declaration order.
// Oligonucleotide sequences (c) 2016 Illumina, Inc. All rights reserved.
// Derivative works created by Illumina customers are authorized for use with
// Illumina instruments and products only. All other uses are strictly prohibited.
const ADAPTERS: [(&str, &str, &str); 9] = [
    (
        "PAIRED_END",
        "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
        "AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "INDEXED",
        "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "SINGLE_END",
        "AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCGATCT",
        "AGATCGGAAGAGCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "NEXTERA_V1",
        "AATGATACGGCGACCACCGAGATCTACACGCCTCCCTCGCGCCATCAGAGATGTGTATAAGAGACAG",
        "CTGTCTCTTATACACATCTCTGAGCGGGCTGGCAAGGCAGACCGNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "NEXTERA_V2",
        "AATGATACGGCGACCACCGAGATCTACACNNNNNNNNTCGTCGGCAGCGTCAGATGTGTATAAGAGACAG",
        "CTGTCTCTTATACACATCTCCGAGCCCACGAGACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "DUAL_INDEXED",
        "AATGATACGGCGACCACCGAGATCTACACNNNNNNNNACACTCTTTCCCTACACGACGCTCTTCCGATCT",
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "FLUIDIGM",
        "AATGATACGGCGACCACCGAGATCTACACTGACGACATGGTTCTACA",
        "AGACCAAGTCTCTGCTACCGTANNNNNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "TRUSEQ_SMALLRNA",
        "AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCGACGATC",
        "TGGAATTCTCGGGTGCCAAGGAACTCCAGTCACNNNNNNATCTCGTATGCCGTCTTCTGCTTG",
    ),
    (
        "ALTERNATIVE_SINGLE_END",
        "AATGATACGGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGACGATC",
        "TCGTATGCCGTCTTCTGCTTG",
    ),
];

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn tile_is_the_third_field_only() {
        assert_eq!(
            IlluminaUtil::getTileFromReadName(Some(&JStr::from("x::+１２:1"))).unwrap(),
            Some(12)
        );
        assert_eq!(
            IlluminaUtil::getTileFromReadName(Some(&JStr::from(":a:42:x"))).unwrap(),
            None
        );
        assert!(IlluminaUtil::getTileFromReadName(Some(&JStr::from("x:y::z"))).is_err());
    }
    #[test]
    fn conversion_is_in_utf16_units() {
        let text = JStr::from_slice(&[0xd830, 0xdc40, 0x0180]);
        assert_eq!(
            IlluminaUtil::makePhredBinaryFromSolexaQualityAscii_1_3Range(Some(&text), 1, 2)
                .unwrap(),
            [0, 64]
        );
        let mut bytes = [64, 128, 65];
        assert!(
            IlluminaUtil::convertSolexaQualityAscii_1_1_ToPhredBinary(Some(&mut bytes)).is_err()
        );
        assert_eq!(bytes, [3, 128, 65]);
    }
    #[test]
    fn cycle_wrap_can_skip_the_entire_loop() {
        assert_eq!(
            IlluminaUtil::getSolexaQualityCharFromFourQualities(None, 536870912, None).unwrap(),
            64
        );
    }
    #[test]
    fn separators_follow_current_length() {
        let values = [Some(JStr::from("")), None, Some(JStr::from(""))];
        assert_eq!(
            IlluminaUtil::barcodeSeqsToString(Some(&values)).unwrap(),
            JStr::from("null-")
        );
    }
    #[test]
    fn typed_array_aliases() {
        let mut pair = IlluminaAdapterPair::INDEXED.pair();
        assert_eq!(
            pair.get3PrimeAdapterBytes().unwrap().as_ptr(),
            pair.get3PrimeAdapterBytesInReadOrder().unwrap().as_ptr()
        );
        assert_ne!(
            pair.get5PrimeAdapterBytes().unwrap().as_ptr(),
            pair.get5PrimeAdapterBytesInReadOrder().unwrap().as_ptr()
        );
        assert_eq!(
            IlluminaAdapterPair::values()[8],
            IlluminaAdapterPair::ALTERNATIVE_SINGLE_END
        );
    }
}
