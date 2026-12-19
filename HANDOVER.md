# RuPicard handover (2026-12-19)

RuPicard is a Rust rewrite of Picard 3.5.0. Each command must produce byte-identical
observable output to the original (files, stdout, stderr, exit code). Anything not yet
proven equal is handed to the original Picard ("stock") by the launcher's routing rules.

Work paused at the owner's request. Nothing is running.

## Status

- Commands verified: 0 of 121. Commands tested: 0.
- Launcher fault check: all 512 planted faults are caught as predicted, none survive.
- Full comparison of the 108 commands with a native path: 8,665 cases, all compared,
  no difference in RuPicard code. The one flagged case (MergeSamFiles with
  USE_THREADING=true) runs the original on both sides and varies by itself.
- First tested batch (twelve commands): failed. The large-file comparisons were equal or
  differed only in a random R script name. All twelve failures have one cause, below.

## Branches

- `main`: the initial commit.
- `develop` (this branch): all finished product code plus this document. Work continues
  from here on feature branches; nothing is merged into `main`.
- The test harness, test data and reports are kept off GitHub, on the lead's machine.

## Building

- Rust 1.100.1, Temurin JDK 17, Picard 3.5.0 (`picard.jar`).
- RuHTSJDK is a git dependency pinned to commit `8ff85f6` (`crates/core/Cargo.toml`),
  published on branch `fix/combined-3` of BioCode-Commons/RuHTSJDK.
- `bash scripts/build_boot.sh && cargo build --release --locked` builds the boot jar and
  the `rupicard` launcher.
- `layout/launcher.toml` pins the installation paths of `java`, `libjvm.so` and
  `picard.jar` on the original machine; set them for a new machine.
- The default backend is stock; `RUPICARD_BACKEND=rust` enables native routes.
  `rupicard --explain-route <Tool> <args>` prints the routing decision and its reason.

## Next steps, in order

1. **GKL-HELPERS (blocks every tested batch).** The launcher's check of the temporary
   directory for Intel's compression library runs `/usr/bin/test` and `/usr/bin/stat`
   with a cleared environment. The test harness requires every process of an observed
   run to be approved and instrumented, so it rejects these runs. The fix: do both checks
   inside the launcher, or in the already approved helper `rupicard-precheck`, keeping
   the environment. Approving system binaries in the harness was rejected: results would
   depend on the machine's coreutils, and the processes would still be uninstrumented.
2. Three remaining product differences:
   - **INFLATER-LOG-LINE:** with `USE_JDK_INFLATER=true`, stock logs
     "DeflaterFactory libdeflate is available; using libdeflate for DEFLATE compression."
     at the first BGZF block it inflates. Until RuPicard prints the same line, that
     setting goes to stock, except for CalculateReadGroupChecksum.
   - **SPILL-LIMIT-TRACE:** MarkDuplicates under a file-size limit while spilling prints
     a different stack trace (output files equal).
   - **HOSTNAME-TRACE:** when the machine cannot resolve its own name, log4j's status
     trace on stdout lists RuPicard's start-up frames instead of PicardCommandLine's.
3. After the fixes: rerun the launcher fault check on the new code, rerun batch 1, then
   the full comparison.
4. Batches 2 to 9; they can run on the idle test nodes.

## Who does what

- Codex does most of the code and test work; it is unavailable until 21 December 2026.
- Claude coordinates and handles what Codex's sandbox cannot: commits, pushes, other
  nodes, the gates.

## Open questions for the owner

1. May Claude write product code until Codex is available again?
2. Plain `.vcf` with an index in Rust for seven VCF commands.
3. LiftoverVcf finishing where stock runs out of memory.
4. Known differences in CollectRnaSeqMetrics and ValidateSamFile.
5. Use of the `sha2` crate in the launcher.
6. Is "tested" enough to start using a command?
7. RuHTSJDK licence and origin (the code is on GitHub in this private repository by the
   owner's decision of 2026-12-19; shipping still waits for this).
8. Log search on the test nodes for "disk full" and differing MarkDuplicates files.
9. Compression levels 1 and 2.
