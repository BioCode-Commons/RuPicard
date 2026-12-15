# Scope

RuPicard translates **only Picard's own code** to Rust: the sources under
`src/main/java/picard/**` of Picard 3.5.0 (upstream commit `a53d7ebd`).

Everything else keeps running in its pinned Java, inside the stock JVM:

- HTSJDK 5.0.0 (SAM, BAM, CRAM, VCF, BGZF, FASTA, intervals, and the rest),
- Barclay 5.0.0,
- GKL 0.8.11,
- commons-math3, commons-collections4, commons-lang3, commons-io,
- the JDK class library.

RuPicard does not replace any of these with a Rust crate from crates.io or
anywhere else. There is no noodles, rust-htslib, bio, flate2, libdeflater or
zlib-based substitute for BGZF, BAM, CRAM, VCF, FASTA, interval or compression
code. Picard's logic in Rust talks to those libraries through batched in-process
services, not through reimplementations.

## Why

The goal is output identical to stock Picard 3.5.0 on Temurin 17: bytes
(including BGZF blocks and indexes), stdout, stderr and exit status. A
different implementation of a third-party library is a different behaviour
source, so the libraries stay what they are. Until a command is verified, the
launcher runs stock Picard.

## Two narrow exceptions

Both are written by this project, not downloaded, and are verified exhaustively
against Java:

1. the accessor kernel: flag bits, interval predicates, the CIGAR table, base
   and quality helpers;
2. clean-room `java.lang` and `java.util` value semantics needed to run
   Picard's own logic. Anything that cannot be proven identical goes through the JVM.

## Enforcement

`vt deps check` (`scripts/deps_check.py`) and `vt layout check`
(`scripts/gen_layout.py --check`) run first in every gate, on the untouched
checkout, before anything is built or generated. Neither accepts options.

Dependencies:

- Cargo is run with `--locked --offline --all-features` (`cargo metadata`, and
  `cargo tree -e all --target all` as a cross-check). Every package it reports,
  normal, build and dev, transitive and target-specific included, is checked.
- Only the six approved workspace members listed in `layout/members.tsv` (by
  package name and canonical manifest path) need no allowlist entry. Any other
  workspace member or path package, including one vendored inside the
  repository, fails. So does any git source.
- Every other package must match a `deps-allowlist.toml` entry on name, exact
  version, registry source string and Cargo.lock checksum, and may be used only
  in the kinds (normal, build, dev) that its entry permits. Each entry needs a
  written reason. Only the lead edits the file.
- A dependency with a `links` key or a build script needs a `native` reason in
  its entry. FFI plumbing such as `jni-sys` can be approved that way; a
  compression or format native library (zlib, libdeflate, ISA-L, htslib and
  the like) never can.
- A `build.rs` anywhere in the workspace fails unless a `[[build_script]]`
  entry approves it with a reason and its sha256; it may not emit a link
  instruction for a denied native library. Members must use edition 2024 and
  inherit `unsafe_code = "forbid"`, so no `extern` block can link a library.
- `[patch]` and `[replace]` in any `Cargo.toml`, and source replacement,
  vendored or local sources, `[patch]`, `paths` overrides, native link
  overrides and link flags in any `.cargo/config*` that cargo would read, fail.
- A hard denylist is applied to every package, library and target name, every
  dependency name and alias, and every `links` value. It is absolute: the
  allowlist cannot override it. A name is denied when the whole name or any of
  its `-`/`_`-separated tokens is one of: sam, bam, cram, vcf, bcf, bgzf,
  bgzip, fasta, fastq, fai, tabix, tribble, htsjdk, hts, htslib, noodles, bio,
  picard, gatk, twobit, bigwig, flate2, deflate, libdeflate, libdeflater, zlib,
  libz, miniz, gzip, zopfli, cloudflare-zlib; and these exact names are denied:
  libz-sys, libz-ng-sys, zlib-rs, libz-rs-sys, miniz_oxide, rust-htslib,
  rust-bio, bio-types. Token matching means `same-file` or `walkdir` are not
  caught by accident.

Modules:

- every `.rs` file in the repository must be generated or named by exactly one
  row: a `file` row of `layout/ownership.tsv` (a `picard/**` source file), a
  `helper` row, or a `module` row of `layout/modules.tsv` (an approved
  boundary, spi, jdk, model, cli, registry or helpers module, with its owning
  package). `layout/ownership.tsv` is P0-INVENTORY's file, copied verbatim and
  pinned by its sha256.
- Symlinks, `#[path]` and `include!` in hand-written files, and rows that
  collide with generated names are refused. See `docs/LAYOUT.md`.
