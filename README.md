# RuPicard

An incremental Rust rewrite of [Picard](https://github.com/broadinstitute/picard)
3.5.0 (upstream commit `a53d7ebd`).

## Standalone Rust CLI

Build with `cargo build --release --locked -p rupicard --bin rupicard`.
Run `target/release/rupicard --list-tools` to check availability. The default
binary and `rupicard-native` use the same Rust dispatcher. The first 71
commands are available. The remaining 50 return status 69 with no Java
fallback. The upstream help and `--list-commands` include all 121 names.

The standalone commands use RuHTSJDK at `8ff85f6`. The pinned Picard jar is
the reference for differential tests. Some legacy build and diagnostic files
remain in the repository while the migration is in progress.

## Dependency ports

[third_party](third_party/README.md) collects the Rust replacements for external libraries.
Each library has its own source directory and Cargo manifest.

## Verification

The source and method maps are in `layout/picard-files.tsv` and
`layout/picard-methods.tsv`. A mapped method still needs behavioral checks.
We compare records, fields, decompressed content, index lookups, exit status
and failure behavior against the same inputs. Compression may change the
physical block offsets. We record elapsed time and peak memory separately.

License: MIT. Portions are translated from Picard, Copyright (c) 2017-2021
Broad Institute (MIT); see `licenses/picard-LICENSE.txt`.
