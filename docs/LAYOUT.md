# Layout

```
Cargo.toml                    workspace (members: crates/boundary, crates/core, crates/jdk, crates/model, crates/rupicard, crates/spi)
Cargo.lock                    committed; every gate step runs cargo with --locked
layout/ownership.tsv          verbatim copy of P0-INVENTORY's ownership.tsv (lead only)
layout/ownership.sha256       its sha256; the generator refuses a mismatch
layout/modules.tsv            approved non-mirrored modules (lead only)
layout/native.tsv             the tools with a native implementation (lead only)
layout/members.tsv            the six approved workspace members (lead only)
layout/toolchain.tsv          pinned Rust toolchain (lead only)
layout/cargo-config.sha256    sha256 of an approved .cargo/config.toml; none approved (lead only)
deps-allowlist.toml           dependency, build-script and native-library allowlist (lead only)
scripts/gen_layout.py         generator and layout check
scripts/rust_lex.py           tokenizer for the token-level layout checks (no third-party code)
scripts/gate_env.py           controlled compiler environment: preflight, env -i cargo
scripts/deps_check.py         dependency gate
scripts/build_check.py        build gate: dep-info ownership, rustc argv audit, native outcome
scripts/build_boot.sh         boot jar build (Temurin 17, pinned picard.jar)
scripts/vt                    `vt env|deps|layout|build check`
gen/                          generated tables: registry.tsv, modules.tsv, owned.tsv
boot/src/main/java/org/rupicard/boot/   boot jar sources (S0A); empty package for now
crates/core/src/picard/**     one Rust file per Java file, same path, snake_case
crates/core/src/helpers/<id>.rs   member-level helpers, one owner each
crates/rupicard/              shared library and native binary; src/registry.rs is generated;
                              src/bin/rupicard.rs is the launcher (target/release/rupicard, P0-LAUNCH),
                              the one file allowed `unsafe` (L30, see SCOPE)
crates/{jdk,boundary,spi,model}/  skeleton crates owned by later packages
docs/                         LAYOUT, SCOPE
licenses/                     Picard MIT notice
```

Not here yet: the boot classes (S0A),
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
| jdk-private | `crates/jdk/`, for a module that its parent declares as private (`mod x;`, L25.1) |
| model | `crates/model/` |
| cli, registry | `crates/rupicard/` |
| helpers | `crates/core/src/helpers/` |

Within a crate, `src/main.rs` and `src/bin/<x>.rs` are binary roots, `build.rs`
is a build script (it also needs a `[[build_script]]` entry in
`deps-allowlist.toml`), and every other path under `src/` is a library module.
Every row's file must exist as a regular file; the generator creates stubs for
`file` and `helper` rows only.

A `macro` row approves one `macro_rules!` definition (path and macro name) or a
proc-macro target (its `src/lib.rs` and target name). Without one, both are
refused, and even an approved macro may not contain a `mod` item.

The layout check also refuses, with comments and string literals ignored
(`scripts/rust_lex.py` tokenizes every hand-written file):

- any symlink in the repository (the gitignored `src/test` link to the verify
  worktree excepted), and two owned or generated paths that are the same file
  (device and inode, so hard links count);
- `include!`, `include_str!` and `include_bytes!` (also through a `use`
  alias) and any `path = ...` attribute (also inside `cfg_attr`) in
  hand-written files;
- macro invocations in item position in donor and helper files;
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
- `crates/rupicard/src/registry.rs` (the `TOOLS` table, stamped with the sha256
  of `layout/ownership.tsv`; a tool is `Native` if `layout/native.tsv` lists it,
  else `Stock`);
- `crates/rupicard/src/native_tools.rs` (the dispatcher: a native tool's name to
  its body);
- `gen/registry.tsv`, `gen/modules.tsv`, `gen/owned.tsv`.

A missing module file for a `file` or `helper` row is created once as a stub;
after that it belongs to its package and the generator never touches it.
`scripts/gen_layout.py --list-generated` prints the generated paths.

The generator validates everything first, including every output destination
(no symlink or non-directory on the way, no directory or other non-regular
file at the path). If anything is wrong it reports every error and writes
nothing. Generated files are written to an exclusive, unpredictable temporary
file and renamed into place (never written through an existing name or a hard
link); stubs are created exclusively. `--check` compares bytes, so a CRLF
change is caught.

These token-level checks are the early warning. The authoritative ownership
check is `vt build check`: every file in rustc's dep-info for a workspace unit
must be owned or generated (see `docs/SCOPE.md`).

## Row formats

Tab-separated; `#` starts a comment line; no empty cells.

```
layout/ownership.tsv
file    <java path under picard/>  <package>
tool    <name>  <java path>  <program group>  <package>
helper  <id>  <donor java path>  <members,comma>  <owner>  <consumers,comma>

layout/modules.tsv
module  <area>  <path from the repository root>  <package>
macro   <path from the repository root>  <macro or target name>  <package>

layout/native.tsv
native  <tool name>  <package>

layout/members.tsv
<package name>  <manifest path from the repository root>
```

A tool's Java path and a helper's donor must have a `file` row.

## A tool becomes native (lead ruling L68)

1. The tool's package writes the body in the mirrored file: a
   `#[derive(Default)] pub struct <Java class name>;` that implements
   `command_line_program::Program`.
2. The lead adds its `native` row, and `scripts/gen_layout.py` writes the
   registry and the dispatcher. No shared file is edited by hand.

A row for an unknown tool, with another package than `layout/ownership.tsv`'s,
twice, or for a tool whose mirrored file has no `pub struct <Java class name>`
is refused. `Route::Native` means only that an implementation exists. Whether an
invocation runs natively is decided by `RUPICARD_BACKEND`, `routing/<Tool>.toml`
and the approvals; by default every tool runs stock Picard.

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
donor file may not define any item named like a member that moved to a helper
(any kind, visibility or depth, associated functions included); and no public item
may appear in two of the files glob-exported under one mirrored path (the
`E0659` ambiguity). The public items are read from tokens at the top level of
each file, `pub use` trees are parsed (nested groups, renames, `self`), and a
glob anywhere in a `pub use` tree is refused in donor and helper files because
it would hide such collisions. Macro invocations in item position are refused
there for the same reason.

## Commands

```
source ~/opt/rugatk-env.sh
scripts/vt env check             # controlled-environment preflight only
scripts/vt deps check            # dependency gate, no options
scripts/vt layout check          # = gen_layout.py --check --expect-tools 121, no options
scripts/vt build check           # fmt; per configuration: check, clippy, build, staticlib, all audited
scripts/vt build check --keep-binaries DIR   # the same; copies the verified binaries into empty DIR under the build lock
scripts/gen_layout.py            # validate, then write generated files and stubs
scripts/build_boot.sh [DIR]      # boot jar into DIR (default target/boot)
```

The gate (`run_gate.sh` in the verify worktree) runs `vt env check`, then the
deps and layout checks on the untouched checkout, then regeneration in an
isolated copy with a byte-exact comparison, then `vt build check`, the boot jar
and the tests, and finally confirms that it changed nothing in the checkout.
Every cargo call runs inside `scripts/vt` under `env -i`; the gate's own target
and cargo home live in `target/gate/` and are recreated on every run.
