# Layout

```
Cargo.toml                    workspace (members: crates/boundary, crates/core, crates/jdk, crates/model, crates/rupicard, crates/spi)
Cargo.lock                    committed; every gate step runs cargo with --locked
layout/ownership.tsv          verbatim copy of P0-INVENTORY's ownership.tsv (lead only)
layout/ownership.sha256       its sha256; the generator refuses a mismatch
layout/modules.tsv            approved non-mirrored modules (lead only)
layout/members.tsv            the six approved workspace members (lead only)
deps-allowlist.toml           dependency and build-script allowlist (lead only)
scripts/gen_layout.py         generator and layout check
scripts/deps_check.py         dependency gate
scripts/build_boot.sh         boot jar build (Temurin 17, pinned picard.jar)
scripts/vt                    shim for `vt deps check` and `vt layout check`
gen/                          generated tables: registry.tsv, modules.tsv, owned.tsv
boot/src/main/java/org/rupicard/boot/   boot jar sources (S0A); empty package for now
crates/core/src/picard/**     one Rust file per Java file, same path, snake_case
crates/core/src/helpers/<id>.rs   member-level helpers, one owner each
crates/rupicard/              shared library and native binary; src/registry.rs is generated
crates/{jdk,boundary,spi,model}/  skeleton crates owned by later packages
docs/                         LAYOUT, SCOPE
licenses/                     Picard MIT notice
```

Not here yet: `bin/rupicard` (P0-LAUNCH), the boot classes (S0A),
`routing/<Tool>.toml` (tool packages).

## Ownership: every `.rs` file has one row

Every `.rs` file in the repository (outside `target/` and `.git/`) is either
generated or named by exactly one row:

- `file` rows of `layout/ownership.tsv` own `crates/core/src/picard/**`;
- `helper` rows own `crates/core/src/helpers/<id>.rs`;
- `module` rows of `layout/modules.tsv` own the approved non-mirrored modules.

A `module` row names an area, a path and the owning package. The path must lie
in its area's directory:

| area | directory |
|---|---|
| boundary | `crates/boundary/` |
| spi | `crates/spi/` |
| jdk | `crates/jdk/` |
| model | `crates/model/` |
| cli, registry | `crates/rupicard/` |
| helpers | `crates/core/src/helpers/` |

Within a crate, `src/main.rs` and `src/bin/<x>.rs` are binary roots, `build.rs`
is a build script (it also needs a `[[build_script]]` entry in
`deps-allowlist.toml`), and every other path under `src/` is a library module.

The layout check also refuses:

- any symlink in the repository (the gitignored `src/test` link to the verify
  worktree excepted) and two rows that resolve to one file;
- `#[path]` attributes and `include!` in hand-written files;
- rows that map to a generated or reserved name: `mod.rs`, `lib.rs`,
  `registry.rs`, or a donor wrapper's `<name>_donor` module;
- a change to `layout/ownership.tsv` without the matching `layout/ownership.sha256`.

## Module mapping

`picard/sam/CalculateReadGroupChecksum.java` becomes
`crates/core/src/picard/sam/calculate_read_group_checksum.rs`. Every path
component is converted CamelCase to snake_case (`SAMComparison` becomes
`sam_comparison`, `IntervalList/` becomes `interval_list/`). A Rust keyword
becomes a raw identifier (`pub mod r#type;`). A class named like its package
(`fingerprint/Fingerprint.java`) gets `#[allow(clippy::module_inception)]`.
Two rows that map to one Rust path are refused.

## What is generated

Files starting with `// @generated` are never edited. Their directories and
module declarations come from the rows alone, never from what is on disk:

- every `mod.rs` in the six crates' `src/` trees;
- every crate's `lib.rs`;
- `crates/rupicard/src/registry.rs` (the `TOOLS` table, every route `Stock`,
  stamped with the sha256 of `layout/ownership.tsv`);
- `gen/registry.tsv`, `gen/modules.tsv`, `gen/owned.tsv`.

A missing module file for a `file` or `helper` row is created once as a stub;
after that it belongs to its package and the generator never touches it.
`scripts/gen_layout.py --list-generated` prints the generated paths.

The generator validates everything first. If anything is wrong it reports every
error and writes nothing. Writes replace files (no writing through links), and
`--check` compares bytes, so a CRLF change is caught.

## Row formats

Tab-separated; `#` starts a comment line; no empty cells.

```
layout/ownership.tsv
file    <java path under picard/>  <package>
tool    <name>  <java path>  <program group>  <package>
helper  <id>  <donor java path>  <members,comma>  <owner>  <consumers,comma>

layout/modules.tsv
module  <area>  <path from the repository root>  <package>

layout/members.tsv
<package name>  <manifest path from the repository root>
```

A tool's Java path and a helper's donor must have a `file` row.

## Helpers (PLAN-v2 section 2.3)

A helper lives in `crates/core/src/helpers/<id>.rs`. The donor's mirrored path
still resolves: the generated `mod.rs` of the donor's directory declares

```rust
#[path = "abstract_alignment_merger.rs"]
mod abstract_alignment_merger_donor;
pub mod abstract_alignment_merger {
    pub use super::abstract_alignment_merger_donor::*;
    pub use crate::helpers::u_alnfix::*;
}
```

so `picard::sam::abstract_alignment_merger::<helper item>` works and the donor's
hand-written file never contains the helper. The `#[allow(unused_imports)]` on
that block is needed only while the globs are empty.

Checks: every helper has a nonempty owner; a donor member is claimed by one
helper only; two helpers on one donor may not export the same Rust name; the
donor file may not define a member that moved to a helper; and no public item
may appear in two of the files glob-exported under one mirrored path (the
`E0659` ambiguity). Glob `pub use` is refused in donor and helper files because
it would hide such collisions.

## Commands

```
source ~/opt/rugatk-env.sh
scripts/vt deps check            # dependency gate, no options
scripts/vt layout check          # = gen_layout.py --check --expect-tools 121, no options
scripts/gen_layout.py            # validate, then write generated files and stubs
scripts/build_boot.sh [DIR]      # boot jar into DIR (default target/boot)
```

The gate (`run_gate.sh` in the verify worktree) runs the two checks on the
untouched checkout first, then regeneration in an isolated copy with a
byte-exact comparison, then fmt, clippy, build, the boot jar and the tests,
and finally confirms that it changed nothing in the checkout.
