# Dependency ports

Each dependency reimplemented for RuPicard has one directory. The local Rust packages can be built and tested independently inside this workspace. They implement the behavior required by the Picard ports, with tests against the pinned Java reference.

| Upstream dependency | Directory | Local Cargo package | Scope |
|---|---|---|---|
| Barclay 5.0.0 | [Barclay](Barclay/) | `rupicard-barclay` | Named arguments, tagged values, documentation metadata and typed callback values for Picard help |
| Apache Commons IO | [Commons IO](Commons%20IO/) | `rupicard-commons-io` | Filename extension removal |
| Apache Commons Lang | [Commons Lang](Commons%20Lang/) | `rupicard-commons-lang` | String emptiness and UTF-16 repetition |
| Apache Commons Math 3.6.1 | [Commons Math](Commons%20Math/) | `commons-math` | Statistics, distributions, inference, random generation and numerical helpers |
| Google Cloud Storage NIO | [Google Cloud Storage NIO](Google%20Cloud%20Storage%20NIO/) | `rupicard-gcs-nio` | Bucket and object path metadata for reference arguments |
| HTSJDK | [HTSJDK](HTSJDK/) | `rupicard-htsjdk` | Phred rounding and analysis metrics table formatting |
| Java SE 17 class library | [JDK](JDK/) | `rupicard-jdk` | Java-compatible primitive values, strings, exceptions, math, collections and Linux file URI rendering |
| LAPACK 3.12.1 | [LAPACK](LAPACK/) | `rupicard-lapack` | Square real left singular vectors, up to 25 columns |
| ojAlgo 44.0.0 | [ojAlgo](ojAlgo/) | `rupicard-ojalgo` | Compact real singular value decomposition and pseudoinverse for GATK |
| zlib compression behavior | [zlib](zlib/) | `rupicard-zlib` | Streaming DEFLATE and gzip, including the bytes left after an interrupted BFQ write |

Use the directory's license and notices when reusing a port. The JDK directory includes the [RuGATK import record](JDK/IMPORT.md). The [Commons Math notice](Commons%20Math/NOTICE.txt) accompanies its Apache-2.0 license.

## Adding a port

Keep the implementation, tests, Cargo manifest, documentation and applicable notices in the corresponding directory. Register the local package in the workspace and in `layout/members.tsv`. Register its source files in `layout/modules.tsv` and update `scripts/gen_layout.py` when adding a package. Production Picard files remain under `crates/core/src/picard` with their original file and method mappings.

The workspace uses [RuHTSJDK](https://github.com/BioCode-Commons/RuHTSJDK/commit/8ff85f6d0d8b5c5dfd6583f095c679f06c9dd6fe) through a pinned Cargo dependency. Its libdeflate path remains separate from the local gzip stream used for BFQ. External dependencies stay in the Cargo manifests and lockfile.

## Offline checks

```sh
python3 scripts/gen_layout.py --check
cargo test --locked --offline -p commons-math -p rupicard-commons-io -p rupicard-commons-lang -p rupicard-gcs-nio -p rupicard-htsjdk -p rupicard-jdk -p rupicard-zlib
```
