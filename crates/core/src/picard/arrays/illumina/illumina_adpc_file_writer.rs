//! Port of `picard/arrays/illumina/IlluminaAdpcFileWriter.java` (owner: T32A).

use std::io::{self, Write};
pub(crate) const HEADER: &[u8] = b"1234567890123456";

/// ADPC is sample-major, 18 little-endian bytes per marker. Missing
/// normalized intensities and all other NaNs have a canonical NaN payload.
pub(crate) fn write(
    out: &mut impl Write,
    raw: [u16; 2],
    values: [f32; 3],
    genotype: u16,
) -> io::Result<()> {
    for n in raw {
        out.write_all(&n.to_le_bytes())?;
    }
    for f in values {
        let value = if f.is_nan() { f32::NAN } else { f };
        out.write_all(&value.to_le_bytes())?;
    }
    out.write_all(&genotype.to_le_bytes())
}
