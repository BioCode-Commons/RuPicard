# RuPicard

An incremental Rust rewrite of [Picard](https://github.com/broadinstitute/picard)
3.5.0 (upstream commit `a53d7ebd`).

## Standalone Rust CLI

Build with `cargo build --release --locked -p rupicard --bin rupicard`.
Run `target/release/rupicard --list-tools` to check availability. The default
binary and `rupicard-native` use the same Rust dispatcher. Of the 121
commands listed by upstream help, all 121 now have a standalone entry point.
Availability does not establish complete behavior for every argument or input.
BaitDesigner includes native FixedOffset, Simple and CenteredConstrained layouts. See the
[basecalls export checks](PORT_STATUS.md#basecalls-export-commands) for
limitations of the SAM and FASTQ commands.

For parity with Picard, TMP_DIR setup can add read and write permissions
for all users, even for existing paths. See [temporary directory permissions](PORT_STATUS.md#temporary-directory-permissions).

**This is a development snapshot.** The [verification status](PORT_STATUS.md)
lists the 46 newly integrated source files, including 4 under review.
A native entry point indicates availability only. Check the open differences
before relying on a command for analysis.

The standalone commands use the RuHTSJDK revision pinned in `crates/core/Cargo.toml`. The pinned Picard jar is
an external reference for differential tests only. Building, packaging and running
these native binaries requires no JDK, JRE or JAR. The obsolete Java artifact pins,
launcher command builder, JVM handshake checks, Java provenance serializer and
`rupicard-route` diagnostic binary have been removed; there is no feature that
restores them. Consumers of those historical library APIs must migrate to the
native CLI. Shared source paths are available from `rupicard::paths`.

The Rust implementations in `third_party/JDK`, Commons Math and the other
library ports remain part of the native implementation; their names do not
indicate a JVM dependency. Java-style class names in compatibility errors and
source maps describe upstream behavior and do not invoke Java.

After building both entry points, run the native regression checks without Java:

```sh
cargo build --release --locked -p rupicard --bin rupicard --bin rupicard-native
python3 scripts/native_smoke_tests.py --bin-dir target/release --evidence-dir target/native-smoke
```

The checks exercise sequence dictionaries, SAM sorting, a BAM round trip and
terminator validation with a PATH containing no executable programs. They also
check that both native launchers expose the same 121 implemented commands and
produce the expected centered BaitDesigner sequence and coordinates. These are
smoke checks, not exhaustive Picard parity tests.

## Dependency ports

[third_party](third_party/README.md) collects the Rust replacements for external libraries.
Each library has its own source directory and Cargo manifest.

## Verification

The source and method maps are in `layout/picard-files.tsv` and
`layout/picard-methods.tsv`. Run
`python3 scripts/check_correspondence.py --require-references --locations`
to locate every declaration. The stricter `--complete` check requires a
distinct Rust function for each Java declaration. It excludes
[tagged references](PORT_STATUS.md#declaration-references).
A mapped method still needs behavioral checks.
We compare records, fields, decompressed content, index lookups, exit status
and failure behavior against the same inputs. Compression may change the
physical block offsets. We record elapsed time and peak memory separately.

License: MIT. Portions are translated from Picard, Copyright (c) 2017-2021
Broad Institute (MIT); see `licenses/picard-LICENSE.txt`.

## Native cleanup and numerical extensions

The Java launcher and route inspector APIs have been removed. Existing callers
of `launch`, `pins`, `platform`, `provenance`, Java handshake/tally, or
`rupicard-route` must migrate; checkout path discovery is now
`rupicard::paths::checkout_root()`. Rust JDK/value and mathematical ports remain.

The pure Rust square left-vector DGESDD implementation now handles more than
25 columns through the existing LAPACK divide-and-conquer components. This is
not a complete implementation of every LAPACK DGESDD mode. See
[the new validation scope](PORT_STATUS.md#native-cleanup-baitdesigner-and-dgesdd).
