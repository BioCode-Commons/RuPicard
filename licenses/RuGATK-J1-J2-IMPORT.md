# Import record: clean-room JDK value semantics from RuGATK (B4J)

| | |
|---|---|
| Source repository | BioCode-Commons/RuGATK |
| Branch, commit | `origin/handoff/2026-12-14`, `5ad05b3da260ae03bf77e3fdacc23e5395262cbb` |
| Source paths | `staging/j1/src/java/lang/*.rs`, `staging/j2/src/java/{lang,util}/*.rs`, `staging/j2/docs/{HashMap,Random}-model.md` |
| Original licence | Apache-2.0 (as declared in the staging crates' `Cargo.toml`) |
| Licence here | MIT, like the rest of RuPicard (`LICENSE`) |
| Authority | The owner of both projects approved relicensing this code as MIT for RuPicard (RuPicard plan decision 9, 2026-12-15) |
| Imported by | work package B4J, branch `port/b4j` |

Both staging crates were written by the RuGATK project from the Java SE 17
specification (Javadoc), the Java Language Specification and black-box probes
of Temurin 17.0.21.1+2. No OpenJDK source was read, then or during this import.

Every imported file starts with the line

    // Imported from BioCode-Commons/RuGATK 5ad05b3 staging/<j1|j2>; relicensed MIT by the owner for RuPicard.

## Files

| RuGATK `staging/` | RuPicard `crates/jdk/src/` |
|---|---|
| `j1/src/java/lang/Byte.rs` | `java/lang/byte.rs` |
| `j1/src/java/lang/Character.rs` | `java/lang/character.rs` |
| `j1/src/java/lang/CharacterData.rs` | `java/lang/character_data.rs` |
| `j1/src/java/lang/Double.rs` | `java/lang/double.rs` |
| `j1/src/java/lang/Float.rs` | `java/lang/float.rs` |
| `j1/src/java/lang/Integer.rs` | `java/lang/integer.rs` |
| `j1/src/java/lang/JStr.rs` | `java/lang/j_str.rs` |
| `j1/src/java/lang/Long.rs` | `java/lang/long.rs` |
| `j1/src/java/lang/Math.rs` | `java/lang/math.rs` |
| `j1/src/java/lang/Short.rs` | `java/lang/short.rs` |
| `j1/src/java/lang/Throwable.rs` | `java/lang/throwable.rs` |
| `j1/src/java/lang/jls.rs` | `java/lang/jls.rs` |
| `j2/src/java/lang/Object.rs` | `java/lang/object.rs` |
| `j2/src/java/lang/StrictMath.rs` | `java/lang/strict_math.rs` |
| `j2/src/java/util/Collections.rs` | `java/util/collections.rs` |
| `j2/src/java/util/HashMap.rs` | `java/util/hash_map.rs` |
| `j2/src/java/util/HashSet.rs` | `java/util/hash_set.rs` |
| `j2/src/java/util/LinkedHashMap.rs` | `java/util/linked_hash_map.rs` |
| `j2/src/java/util/LinkedHashSet.rs` | `java/util/linked_hash_set.rs` |
| `j2/src/java/util/Random.rs` | `java/util/random.rs` |
| `j2/src/java/util/TreeMap.rs` | `java/util/tree_map.rs` |
| `j2/docs/HashMap-model.md` | `../docs/HashMap-model.md` (in `crates/jdk/`) |
| `j2/docs/Random-model.md` | `../docs/Random-model.md` (in `crates/jdk/`) |

The import itself is mechanical (script `rust-tests/jdk/import/import_rugatk.py`
in the verify worktree): snake_case file names (docs/LAYOUT.md), the header
line, `use` and inline module paths rewritten to the new names, and
`#![allow(non_snake_case)]` moved from the staging crates' `lib.rs`/`mod.rs`
into each file, because RuPicard generates `lib.rs` and `mod.rs`. The
`mod.rs` re-exports of J1 (`JString`, `JResult`, `JavaException`,
`NeedsJvm`) are gone for the same reason; use `java::lang::j_str::JStr` and
`java::lang::throwable::*`.

Not imported: `j1/src/java/lang/StringFormat.rs` (`String.format`), the crate
manifests and lock files, `j1/tools/GenCharacterData.java` and the test suites
(those moved to the verify worktree, `rust-tests/jdk/`).
The model documents cite `tests/...`, `docs/evidence/...` and
`docs/results/...` relative to the staging crate; in RuPicard these are
`rust-tests/jdk/j2/tests/...`, `rust-tests/jdk/j2/docs/evidence/...` and
`rust-tests/jdk/j2/docs/results/...` in the verify worktree.

`java/lang/strict_math.rs` contains a Rust rendering of fdlibm 5.3's
`e_log.c` (the algorithm the `StrictMath` Javadoc requires). Its SunPro notice
("Permission to use, copy, modify, and distribute this software is freely
granted, provided that this notice is preserved") is kept in the file's
module documentation; that portion stays under the fdlibm notice. fdlibm is
not OpenJDK source.

## Dropped after the import (outside the J1/J2 allowlists)

The allowlists are those of `manifest/check.py` in the verify repository:
J1 = java.lang value operations, `String.hashCode` and array clone; J2 =
java.util collection order and `Random` over Picard-owned values.

| Dropped | Where | Why |
|---|---|---|
| `StringFormat.rs`: `format`, `format_str`, `FmtArg`, `FormatError` | J1 | `String.format` is not on the J1 allowlist (its mapping row is OPEN); not imported |
| `JStr::split`, `split_limit`, `split_literal`, `literal_of_regex`, `is_regex_meta` | `j_str.rs` | lead note L1: regex and `String.split` stay JVM-executed (B4); `check.py` refuses `split` in J1 |
| `JStr::getBytes_UTF_8` | `j_str.rs` | `check.py` refuses `String.getBytes` in J1 (charset encoding) |
| `StrictMath::log`, `StrictMath::sqrt` made `pub(crate)` | `strict_math.rs` | transcendental; kept only because `Random.nextGaussian` (a Phase 1a J2 row) is specified with them |
| `Random::gatk`, `GATK_RANDOM_SEED` | `random.rs` | GATK's seed, not a Java member; use `Random::new(47382911)` |

Not imported from the staging tree either: `j2/examples/logcheck.rs` (a
StrictMath.log evidence tool).
