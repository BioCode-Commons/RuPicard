//! Port of `picard/illumina/CustomAdapterPair.java` (owner: U-ADAPTER).

use crate::helpers::exceptions;
use crate::picard::util::adapter_pair::AdapterPair;
use ruhtsjdk::htsjdk::samtools::util::{SequenceUtil, StringUtil};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};

#[derive(Debug)]
pub struct CustomAdapterPair {
    five_prime: JStr,
    three_prime: Option<JStr>,
    five_prime_read_order: JStr,
    five_prime_bytes: Vec<u8>,
    three_prime_bytes: Option<Vec<u8>>,
    five_prime_read_order_bytes: Vec<u8>,
}

// HTSJDK StringUtil.stringToBytes takes the low byte of every UTF-16
// code unit, even when a string contains isolated surrogates.
fn bytes(value: &JStr) -> Vec<u8> {
    value.as_units().iter().map(|&v| v as u8).collect()
}

impl CustomAdapterPair {
    pub fn new(five_prime: Option<JStr>, three_prime: Option<JStr>) -> JResult<Self> {
        let three_prime_bytes = three_prime.as_ref().map(bytes);
        let five_prime = five_prime.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                r#"Cannot read the array length because "bases" is null"#,
            )
        })?;
        let five_prime_bytes = bytes(&five_prime);
        let mut five_prime_read_order_bytes = five_prime_bytes.clone();
        SequenceUtil::reverseComplementInPlace(&mut five_prime_read_order_bytes);
        let five_prime_read_order =
            JStr::from(StringUtil::bytesToString(&five_prime_read_order_bytes));
        Ok(Self {
            five_prime,
            three_prime,
            five_prime_read_order,
            five_prime_bytes,
            three_prime_bytes,
            five_prime_read_order_bytes,
        })
    }
}

#[allow(non_snake_case)]
impl AdapterPair for CustomAdapterPair {
    fn get3PrimeAdapter(&self) -> Option<&JStr> {
        self.three_prime.as_ref()
    }
    fn get5PrimeAdapter(&self) -> Option<&JStr> {
        Some(&self.five_prime)
    }
    fn get3PrimeAdapterInReadOrder(&self) -> Option<&JStr> {
        self.three_prime.as_ref()
    }
    fn get5PrimeAdapterInReadOrder(&self) -> Option<&JStr> {
        Some(&self.five_prime_read_order)
    }
    fn get3PrimeAdapterBytes(&mut self) -> Option<&mut [u8]> {
        self.three_prime_bytes.as_deref_mut()
    }
    fn get5PrimeAdapterBytes(&mut self) -> Option<&mut [u8]> {
        Some(&mut self.five_prime_bytes)
    }
    fn get3PrimeAdapterBytesInReadOrder(&mut self) -> Option<&mut [u8]> {
        self.three_prime_bytes.as_deref_mut()
    }
    fn get5PrimeAdapterBytesInReadOrder(&mut self) -> Option<&mut [u8]> {
        Some(&mut self.five_prime_read_order_bytes)
    }
    fn getName(&self) -> &str {
        "Custom adapter pair"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_three_prime_shares_its_array_between_orders() {
        let mut pair = CustomAdapterPair::new(Some("AaCT".into()), Some("GT".into())).unwrap();
        let pair: &mut dyn AdapterPair = &mut pair;
        pair.get5PrimeAdapterBytes().unwrap()[0] = b'X';
        pair.get3PrimeAdapterBytesInReadOrder().unwrap()[0] = b'Y';
        assert_eq!(pair.get3PrimeAdapterBytes().unwrap(), b"YT");
        assert_eq!(pair.get3PrimeAdapter().unwrap(), &JStr::from("GT"));
        assert_eq!(pair.get5PrimeAdapterBytesInReadOrder().unwrap(), b"AGtT");
        assert_eq!(pair.get5PrimeAdapter().unwrap(), &JStr::from("AaCT"));
    }

    #[test]
    fn null_three_prime_is_preserved_and_null_five_prime_fails() {
        let mut pair = CustomAdapterPair::new(Some("".into()), None).unwrap();
        assert_eq!(pair.get3PrimeAdapterInReadOrder(), None);
        assert!(pair.get3PrimeAdapterBytes().is_none());
        assert_eq!(pair.get5PrimeAdapterBytes().unwrap().len(), 0);
        let e = CustomAdapterPair::new(None, None).unwrap_err();
        assert_eq!(e.class, "java.lang.NullPointerException");
        assert_eq!(
            e.message,
            Some(r#"Cannot read the array length because "bases" is null"#.into())
        );
    }

    #[test]
    fn reverse_complement_uses_the_narrowed_utf16_units() {
        let units = JStr::from_units(vec![0xd841, 0x143, 0xff]);
        let mut pair = CustomAdapterPair::new(Some(units.clone()), None).unwrap();
        assert_eq!(pair.get5PrimeAdapter(), Some(&units));
        assert_eq!(pair.get5PrimeAdapterBytes().unwrap(), &[65, 67, 255]);
        assert_eq!(
            pair.get5PrimeAdapterBytesInReadOrder().unwrap(),
            &[255, 71, 84]
        );
        assert_eq!(
            pair.get5PrimeAdapterInReadOrder().unwrap().as_units(),
            &[255, 71, 84]
        );
    }
}
