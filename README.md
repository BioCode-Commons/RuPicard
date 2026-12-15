# RuPicard

An incremental Rust rewrite of [Picard](https://github.com/broadinstitute/picard)
3.5.0 (upstream commit `a53d7ebd`).

**Goal:** for every ported command, the observable behaviour is identical to stock
Picard 3.5.0 on Temurin 17: output bytes (including BGZF and indexes), stdout,
exit status and stderr. Optimization comes only after a command is verified.

**Design:** each command is ported whole. Picard's own logic is in Rust.
HTSJDK and the other third-party libraries stay in their pinned Java versions,
reached through batched in-process services. Until a command is verified, the
launcher runs stock Picard.

Status: no command verified. The workspace skeleton (499 mirrored module stubs,
five helpers, a registry of all 121 tools), the boot jar build, the generator
and the environment, dependency, layout and build gates exist; every command still runs stock Picard.

See `docs/SCOPE.md` (what is and is not translated) and `docs/LAYOUT.md`.

License: MIT. Portions are translated from Picard, Copyright (c) 2017-2021
Broad Institute (MIT); see `licenses/picard-LICENSE.txt`.
