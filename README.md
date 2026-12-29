# RuPicard

An incremental Rust rewrite of [Picard](https://github.com/broadinstitute/picard)
3.5.0 (upstream commit `a53d7ebd`).

## Standalone Rust CLI

Build with `cargo build --release --locked -p rupicard --bin rupicard`.
Run `target/release/rupicard --list-tools` to check availability. The default
binary and `rupicard-native` use the same Rust dispatcher. Of the 121
commands listed by upstream help, 120 have a standalone entry point.
BaitDesigner remains unavailable and returns status 69. See the
[basecalls export checks](PORT_STATUS.md#basecalls-export-commands) for
limitations of the SAM and FASTQ commands.

For parity with Picard, TMP_DIR setup can add read and write permissions
for all users, even for existing paths. See [temporary directory permissions](PORT_STATUS.md#temporary-directory-permissions).

**This is a development snapshot.** The [verification status](PORT_STATUS.md)
lists the 46 newly integrated source files, including 4 under review.
A native entry point indicates availability only. Check the open differences
before relying on a command for analysis.

The standalone commands use the RuHTSJDK revision pinned in `crates/core/Cargo.toml`. The pinned Picard jar is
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
