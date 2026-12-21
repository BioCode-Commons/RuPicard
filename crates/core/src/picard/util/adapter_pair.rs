//! Port of `picard/util/AdapterPair.java` (owner: U-ADAPTER).

use rupicard_jdk::java::lang::j_str::JStr;

/// Strings retain their original UTF-16 units. Byte getters borrow the
/// backing arrays so edits remain observable through subsequent calls.
#[allow(non_snake_case)]
pub trait AdapterPair {
    fn get3PrimeAdapter(&self) -> Option<&JStr>;
    fn get3PrimeAdapterInReadOrder(&self) -> Option<&JStr>;
    fn get3PrimeAdapterBytes(&mut self) -> Option<&mut [u8]>;
    fn get3PrimeAdapterBytesInReadOrder(&mut self) -> Option<&mut [u8]>;

    fn get5PrimeAdapter(&self) -> Option<&JStr>;
    fn get5PrimeAdapterInReadOrder(&self) -> Option<&JStr>;
    fn get5PrimeAdapterBytes(&mut self) -> Option<&mut [u8]>;
    fn get5PrimeAdapterBytesInReadOrder(&mut self) -> Option<&mut [u8]>;

    fn getName(&self) -> &str;
}
