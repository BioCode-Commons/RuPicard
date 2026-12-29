# Commons Math

This pure Rust package implements parts of two versions of Apache Commons Math:

- 3.6.1, which Picard uses. RuPicard calls the binomial distribution, the chi-square test and the random generators.
- 3.5, which GATK 4.7.0.0 uses. These functions have `35` in their names, and the singular value decomposition belongs to them. No command of RuPicard calls them.

`linear::JamaMatrix` follows JAMA 1.0.3. `logarithm::natural_log` and `logarithm::log10` stand for `Math.log` and `Math.log10` of Java, not for `FastMath`.

The package has no Picard or HTSJDK dependency. Keep LICENSE.txt and NOTICE.txt with the source.

## Tests

`src/java_bits.tsv` has Java results for 54 operations, and the test compares every bit. The variable `JAVA_BITS` can name a longer table of the same form. Only NaNs count as equal whatever their bits. Run `cargo test --locked --offline -p commons-math` from the workspace root.

`natural_log` and `log10` can differ from a particular Java machine in the last bit: about one in 10,000 arguments did. The package `java-behavior` describes that.

`digamma` returns an error below -23,546 to bound its work. This approximates a JVM stack limit. Depending on stack size and compilation, Java can overflow around -5,000 or still return a value at -30,000.5.

`Percentile` accepts a NaN quantile at construction. Evaluation returns NaN for no observations, the observation itself for one, and an error for two or more, when Java tries to select index -1.
