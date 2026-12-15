# Layout

```
Cargo.toml                    workspace (members: crates/*)
ownership.tsv                 lead-owned input of the generator (FIXTURE until P0-INVENTORY lands)
deps-allowlist.toml           dependency allowlist (lead only)
scripts/gen_layout.py         generator and layout check
scripts/deps_check.py         dependency gate
scripts/vt                    shim for `vt deps check` and `vt layout check`
gen/                          generated tables: registry.tsv, modules.tsv
crates/core/src/picard/**     one Rust file per Java file, same path, snake_case
crates/core/src/helpers/<id>.rs   member-level helpers, one owner each
crates/rupicard/              shared library; src/registry.rs is generated
crates/{jdk,boundary,spi,model}/  skeleton crates owned by later packages
docs/                         LAYOUT, SCOPE
licenses/                     Picard MIT notice
```

Not here yet: `bin/rupicard` (P0-LAUNCH), `boot/` Java sources (S0A),
`routing/<Tool>.toml` (tool packages).

## Module mapping

`picard/sam/CalculateReadGroupChecksum.java` becomes
`crates/core/src/picard/sam/calculate_read_group_checksum.rs`. Every path
component is converted CamelCase to snake_case (`SAMComparison` becomes
`sam_comparison`, `IntervalList/` becomes `interval_list/`). A Rust keyword
becomes a raw identifier (`pub mod r#type;`). Two Java paths that map to one
Rust path abort the generator.

## What is generated

Files starting with `// @generated` are never edited:

- every `mod.rs` under `picard/` and `helpers/`;
- every crate's `lib.rs`, built from the files in `src/` (a new service-family
  file in `crates/spi/src/` is picked up with no edit);
- `crates/rupicard/src/registry.rs` (the `TOOLS` table, every route `Stock`);
- `gen/registry.tsv`, `gen/modules.tsv`.

Hand-written: `main.rs`, `cli.rs`, `tool.rs`, and every module file for a Java
file or helper. A missing module file for an ownership row is created once as a
stub; after that it belongs to its package.

## ownership.tsv

Tab-separated; `#` starts a comment.

```
file    <java path under picard/>  <package>
tool    <name>  <java path>  <program group>  <package>
helper  <id>  <donor java path>  <members>  <owner>  <consumers>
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

## Commands

```
source ~/opt/rugatk-env.sh
scripts/gen_layout.py            # write generated files and stubs
scripts/gen_layout.py --check    # fail if stale, hand-edited, or outside the tree
scripts/vt deps check            # dependency gate (needs cargo on PATH)
scripts/vt layout check
```

The layout check fails on: a stale or hand-edited generated file, a `.rs` file
under `picard/` or `helpers/` that no ownership row allows, a hand-written
`mod.rs` or `lib.rs`, and (with `--expect-tools N`) a registry of another size.
The real inventory should be checked with `--expect-tools 121`.
