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

`vt deps check` (`scripts/deps_check.py`) runs in every gate.

- Every crate in `cargo metadata`, normal, build and dev, transitive included,
  must be listed in `deps-allowlist.toml`. Workspace members are exempt.
- Every allowlist entry needs a written reason. Only the lead edits the file.
- A hard denylist inside the checker is applied first and cannot be overridden
  by the allowlist: `noodles*`, `rust-htslib`, `htslib*`, `bio`, `bio-types`,
  `bam`, `rust-bio`, `flate2`, `libdeflater`, `libdeflate*`, `zlib*`, `miniz*`,
  `cramtools`, `bigtools`, `vcf`, and any crate name containing `sam`, `bam`,
  `cram`, `vcf`, `bgzf`, `fasta`, `fastq`, `tabix` or `htsjdk`.
- Every Rust module under `crates/core/src/picard/` must map, through
  `ownership.tsv`, to a `picard/**` source file; helpers map to a helper row.
  `scripts/gen_layout.py --check` (`vt layout check`) rejects anything else.
