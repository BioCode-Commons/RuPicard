//! Port of `picard/util/UnsignedTypeUtil.java` (owner: U-BASE).

/// `uByteToInt(byte)`.
pub fn u_byte_to_int(unsigned_byte: i8) -> i32 {
    i32::from(unsigned_byte) & 0xFF
}

/// `uByteToShort(byte)`, which returns an int.
pub fn u_byte_to_short(unsigned_byte: i8) -> i32 {
    i32::from(unsigned_byte) & 0xFF
}

/// `uShortToInt(short)`.
pub fn u_short_to_int(unsigned_short: i16) -> i32 {
    i32::from(unsigned_short) & 0xFFFF
}

/// `uIntToLong(int)`.
pub fn u_int_to_long(unsigned_int: i32) -> i64 {
    i64::from(unsigned_int) & 0xFFFF_FFFF
}

/// `uIntToFloat(int)`: the float with these bits.
pub fn u_int_to_float(unsigned_int: i32) -> f32 {
    f32::from_bits(unsigned_int as u32)
}
