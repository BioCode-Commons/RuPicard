# HTSJDK compatibility

This local Rust implementation covers the QualityUtil probability conversion used by Picard SAM error metrics. It reuses the compensated base-10 logarithm in Commons Math and the Java-compatible rounding and narrowing rules. Inputs include zero, negative values, infinities and NaN.

On x86-64 Linux, the standard log10 path in RuHTSJDK 8ff85f6 and the fixed Java reference can fall on opposite sides of an integer Phred decision. The probability with bits 0x3fd6b54337bc3b66 gives 4 in the Java reference and 5 with the system logarithm. The reverse direction occurs at 0x3fcca7d767c030d6. The unit tests exercise both cases.

RuHTSJDK continues to supply the workspace's file formats and other utilities. Recheck the original and Rust quality scores before changing or removing this local implementation.

## Metrics tables

For the analysis data classes, the local FormatUtil helpers retain Java 17 decimal digits in the large-number range and the first half-millionth boundary. A display view preserves the original numeric fields. The in-memory table writer retains complete blocks of 8,192 UTF-16 units on validation failure. This corresponds to HTSJDK writing to a StringWriter before UTF-8 encoding. Recheck these paths when updating the pinned RuHTSJDK version.
