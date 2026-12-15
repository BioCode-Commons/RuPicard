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

Four gate entry points, none of which accepts options, run in this order in
every gate profile: `vt env check`, `vt deps check`, `vt layout check` on the
untouched checkout, and later `vt build check`. The threat they address is an
accidental or agent-introduced bypass of this scope. They are structural and
check outcomes: what cargo resolved, what rustc read, what the linker produced.

Controlled compiler environment (`scripts/gate_env.py`):

- Before the first cargo call the gate refuses compiler and flag overrides in
  the caller's environment (`RUSTFLAGS`, `CARGO_ENCODED_RUSTFLAGS`,
  `RUSTC_WRAPPER`, `RUSTC_WORKSPACE_WRAPPER`, `RUSTC`, `RUSTDOC` and cargo's
  `CARGO_BUILD_*`, `CARGO_TARGET_<triple>_*`, `CARGO_PROFILE_*` forms), every
  `.cargo/config*` in the repository or in any directory above it, except a
  root `.cargo/config.toml` whose sha256 the lead pinned in
  `layout/cargo-config.sha256` (and which may carry no `include` and no `@`
  in any string, after splitting string-valued flags into arguments),
  `rust-toolchain` files, and a toolchain other than the one pinned in
  `layout/toolchain.tsv`. The repository root and every parent are examined
  by name before the repository walk, and a `.cargo` directory or config file
  that is a symlink is refused wherever it is. Every gate session runs this
  preflight itself before its first cargo call.
- Every cargo call then runs under `env -i` with only `PATH`, `HOME`, a
  gate-owned `CARGO_HOME` (a fresh copy of the registry index, downloaded
  crates and git databases; never a config file), the pinned `cargo`, `rustc`
  and `rustdoc`, and a fresh gate-owned `CARGO_TARGET_DIR`.

Dependencies (`vt deps check`, `scripts/deps_check.py`):

- Cargo is run with `--locked --offline --all-features` (`cargo metadata`, and
  `cargo tree -e all --target all` as a cross-check). Every package it reports,
  normal, build and dev, transitive and target-specific included, is checked.
- Only the six approved workspace members listed in `layout/members.tsv` (by
  package name and canonical manifest path) need no allowlist entry. Any other
  workspace member or path package, including one vendored inside the
  repository, fails. So does any git source.
- No workspace member declares a feature other than `default`, a non-empty
  `default`, or an optional dependency (an implicit feature): lead ruling
  L14. The default and all-features builds are then every configuration
  there is.
- Every other package must match a `deps-allowlist.toml` entry on name, exact
  version, registry source string and Cargo.lock checksum, and may be used only
  in the kinds (normal, build, dev) that its entry permits. Each entry needs a
  written reason. Only the lead edits the file.
- A dependency with a `links` key or a build script needs a `native` reason in
  its entry. FFI plumbing such as `jni-sys` can be approved that way; a
  compression or format native library never can: zlib, libdeflate, ISA-L,
  htslib, liblzma/xz, lz4, zstd, bzip2, brotli, snappy, lzo, minizip,
  libarchive and curl, under any spelling (`libz.so.1`, `liblzma.so.5`,
  `brotlidec`, `curl-gnutls`). The same list refuses `[[native_lib]]` entries.
- A `build.rs` anywhere in the workspace fails unless a `[[build_script]]`
  entry approves it with a reason and its sha256. Its literal instructions are
  scanned as an early warning (`rustc-link-lib`, `rustc-link-arg*` including
  `-Wl,-l,z` and `--library=z`, `rustc-link-search` other than `native=` or
  with an absolute directory, `rustc-flags`, response files); the argument
  audit and the native outcome check below do not depend on that scan.
- Members must use edition 2024 and inherit `unsafe_code = "forbid"`, so no
  `extern` block and no `global_asm!` compiles. One exception, by exact path
  (lead ruling L30, user-approved): `crates/rupicard/src/bin/rupicard.rs`, the
  launcher's `#![no_main]` entry point, may contain `unsafe`. Its unsafe
  operations are exactly: the unmangled C entry point `main`
  (`#[unsafe(no_mangle)]`), the `unsafe extern "C"` declaration of `execve`,
  reading `argv` and `envp` as C strings in that entry point, and the `execve`
  call; each unsafe block carries a `// SAFETY:` comment. Its package
  (`rupicard`) declares `unsafe_code = "deny"` instead of inheriting the
  workspace lints, and every other target root of the workspace carries
  `#![forbid(unsafe_code)]` in its own source. `vt deps check` refuses
  `unsafe` in any other file, any other lint level for `unsafe_code`, a
  missing `#![forbid(unsafe_code)]`, and any unsafe site of the allowed file
  that is not on that list or lacks its `// SAFETY:` comment; `vt build check`
  accepts `--deny=unsafe_code` only for that package's units and checks the
  in-source forbid of each of its other crate roots. Every member target must be a
  lib (the generated `src/lib.rs`) or a bin (a `module` row), edition 2024;
  build scripts must be approved; a proc-macro target needs a `macro` row.
- `[patch]` and `[replace]` in any `Cargo.toml` fail.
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

Modules (`vt layout check`, `scripts/gen_layout.py`):

- every `.rs` file in the repository must be generated or named by exactly one
  row: a `file` row of `layout/ownership.tsv` (a `picard/**` source file), a
  `helper` row, or a `module` row of `layout/modules.tsv` (an approved
  boundary, spi, jdk, model, cli, registry or helpers module, with its owning
  package), and every row's file must exist. `layout/ownership.tsv` is
  P0-INVENTORY's file, copied verbatim and pinned by its sha256.
- Hand-written files are tokenized: `include!` (also through an alias), a
  `path` attribute (also inside `cfg_attr`), an unapproved `macro_rules!`, a
  `mod` inside a macro body or a macro invocation, and item-position macros in
  donor and helper files are refused. A hand-written file has no `mod` item:
  `mod x;` declarations are generated, and an inline `mod x { .. }` needs a
  `module inline <file>#<module path> <package>` row, except the conventional
  `#[cfg(test)] mod tests { .. }` (named `tests`, `cfg(test)` its only cfg).
  A donor file defines no item (any kind, visibility or depth, associated
  functions included) named like a member moved to one of its helpers. Symlinks, hard links between owned files and rows that collide with
  generated names are refused. See `docs/LAYOUT.md`.

Build and outcome (`vt build check`, `scripts/build_check.py`):

- The gate compiles two configurations, all features and default features,
  each in its own fresh target directory: `cargo check`, `cargo clippy`,
  `cargo build` and a static library of every library member. Every one of
  these runs gets the same three checks below; nothing is compiled unchecked.
- rustc's dep-info of every workspace compilation is the authoritative list of
  every source file the compiler read in that configuration, after include!,
  `#[path]`, `cfg_attr` and macro expansion. Every file in it must be a
  regular file in the repository, owned by a row or generated (or an approved
  manifest), and no two may be the same file (device and inode).
- Every rustc command line cargo ran is reconciled with the units Cargo
  reported, and must start with the pinned rustc and carry no response file
  or `--sysroot`; every `-L` of any kind must point inside the gate's target
  directory or the pinned toolchain's sysroot (a `native=` directory may be
  approved by a `[[native_lib]]` entry's `search` key, for S0A's JVM); every
  `--extern` file and every Rust crate file in a crate-capable search
  directory must be an artifact Cargo reported for an approved package. For
  workspace code also no `--cap-lints`, no lint flag beyond
  `[workspace.lints]`, edition 2024 and no linker arguments.
- The built artifacts are inspected: `readelf -d` NEEDED entries and
  `--print native-static-libs` must be on a small list (libc, libm, libgcc_s,
  the dynamic loader, libpthread, libdl, librt, libutil; libjvm only after the
  lead approves it as a `[[native_lib]]` entry). Archives (rlibs and static
  libraries) are inspected member by member (`ar t`, then `nm` on every
  object), so a bundled native object is seen; no unmangled (non-Rust) symbol
  may be a zlib, libdeflate, ISA-L, htslib, BGZF, lzma, lz4, zstd, bzip2,
  brotli, snappy or curl API beyond those the pinned toolchain itself defines.
  A missing artifact, a failing inspection tool or an unrecognised artifact
  fails the gate.
