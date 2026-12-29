# RuPicard

RuPicard is a Rust rewrite of [Picard](https://github.com/broadinstitute/picard)
3.5.0 (upstream commit `a53d7ebd`), the Java tools for SAM, BAM, CRAM and VCF
files. It is one executable, takes the same arguments as Picard and needs no
Java. The aim is to produce the same results as Picard, faster and with less
memory.

**This is a development version.** Most of the ported files have passed
comparisons with Picard. Others are under review, and some differences are
known. Read [PORT_STATUS.md](PORT_STATUS.md) before relying on a command.

## Build and run

RuPicard is developed and tested on Linux on x86-64, with the Rust version
named in `layout/toolchain.tsv`.

```sh
cargo build --release --locked -p rupicard
target/release/rupicard --list-tools
target/release/rupicard SortSam -I in.bam -O sorted.bam -SO coordinate
```

`--list-tools` prints the commands. All 121 commands of Picard are there.
`rupicard <command> --help` prints the arguments. Picard's older `INPUT=in.bam`
syntax works too.

Charts are drawn by Picard's own R scripts, so commands that write a PDF need
`Rscript`.

### Memory

Picard derives buffer sizes from the JVM heap, and EstimateLibraryComplexity
reports the resulting `MAX_RECORDS_IN_RAM`. For such numbers RuPicard assumes
the heap that Java 17 would choose for the same process: usually a quarter of
the physical memory or of the memory limit of its control group (cgroup version
2), at most about 30 GiB. To match a run of `java -Xmx4g`, set
`RUPICARD_MAX_HEAP=4g`. The variable takes the same values as `-Xmx`.

The buffers themselves are smaller, because larger ones save little time. RuPicard
sizes them as Picard would with a heap of 1 GiB. `RUPICARD_WORK_MEMORY` changes
that, for example `RUPICARD_WORK_MEMORY=256m`; the minimum is `16m`, and the heap
above is the maximum. The results do not depend on it
([why](docs/EQUIVALENCES.md#eqp-run-length-run-length)). MarkDuplicates needs about 0.9 GB for a
genome. The variable does not limit the memory of the process.

For CRAM files whose records are not in the order of their coordinates, RuPicard keeps
the reference sequences that it needs again, as Picard mostly does. They take at most
7/8 of the heap above, and not more than `RUPICARD_WORK_MEMORY` if that is set. If the
reference does not fit, RuPicard reads each sequence once completely and then only the
pieces that the records need. The results are the same.

EstimateLibraryComplexity is an exception. On three or more CPUs its result depends
on how many read pairs Picard sorts at a time, so RuPicard holds as many as Picard
would with the heap above, and `RUPICARD_WORK_MEMORY` has no effect. For a 16 GB BAM
file it used 1.9, 7.1 and 13.3 GB with heaps of 4, 16 and 30 GiB, which was 49 to 61%
of what Picard used. A smaller `RUPICARD_MAX_HEAP` lowers this, but it can change the
result, as a smaller `-Xmx` does in Picard. MarkDuplicates can need as many entries as
Picard for [a few kinds of input](docs/KNOWN-CONDITIONS.md#memory-that-follows-the-heap).

### Threads

The shared worker pool uses up to 8 CPUs by default, subject to CPU affinity
and container quotas. An explicit thread option such as `THREAD_COUNT=16`
or `NUM_PROCESSORS=16` can raise that limit to 16 if the CPUs are available.
`RUPICARD_THREADS` takes precedence and is also capped by the available CPUs.

For VCF metrics, `RUPICARD_THREADS=1` runs the jobs on one thread while
keeping the requested number of accumulators. Changing `THREAD_COUNT`
itself can change the order of rows, as in Picard.

On a large machine with several last-level caches, a command that runs alone can be
faster on CPUs that share one of them. `lscpu -e=CPU,CACHE` shows the groups: the
CPUs with the same last number. The file
`/sys/devices/system/cpu/cpu0/cache/index3/shared_cpu_list` lists the group of CPU 0.

```sh
taskset -c 0-6,84-90 rupicard SortSam -I in.bam -O sorted.bam -SO coordinate
```

On an idle AMD EPYC 9634 (12 groups of 7 cores) eight commands took 5 to 20% less
time this way than with all 168 CPUs allowed, 12% in the geometric mean. This does
not hold for several commands at once or a busy machine. As in Picard, the number of
CPUs allowed can change the order of records that compare as equal.

## Layout

| Path | Content |
| --- | --- |
| `crates/core/src/picard` | The port. One Rust file for each Java file, in the same directories |
| `crates/core/src/helpers` | Code shared by several ported files |
| `crates/rupicard` | The executable: arguments, help and the start of each command |
| `third_party` | Rust ports of the parts of Picard's other libraries that it uses ([overview](third_party/README.md)) |
| `layout` | Tables that describe the port, among them the mapping from Java to Rust |
| `gen` | Tables generated from `layout` |
| `scripts` | Checks and generators |

HTSJDK itself is replaced by [RuHTSJDK](https://github.com/BioCode-Commons/RuHTSJDK),
pinned to one revision in `crates/core/Cargo.toml`.

## Mapping from Java to Rust

`layout/picard-files.tsv` names the Rust file of every Java file, and
`layout/picard-methods.tsv` the Rust function of every Java method. All 3,790
methods are mapped. A method that is split names several functions, joined by
`+`: first the one with the name of the Java method, then private ones that only it
uses. The mapping describes structure only. A mapped method still has to be compared
with Picard.

```sh
python3 scripts/check_correspondence.py
python3 scripts/check_correspondence.py --source <picard>/src/main/java/picard
python3 scripts/check_correspondence.py --locations
```

The first call checks that every mapped file and function exists exactly once.
The second also checks that the Java files are those of commit `a53d7ebd`. The
third prints the line of each pair.

Many functions leave the structure of their Java method: they use threads or a cache,
call a function that HTSJDK lacks, or have more or fewer loops. `layout/departures.tsv` has
a row with a verdict for each of them. `entry` names the entry of
[docs/EQUIVALENCES.md](docs/EQUIVALENCES.md) that says why the result is the same, `part`
the Java methods of which the function is a part, and `harmless` gives the reason in one
line. `own` is for code that no method of Picard has, and says what it must satisfy. `restore`
and `open` mark what still has to be done. Rows with the sign `none` are helpers without a
departure, and a file with such rows has one for each of its helpers. `scripts/departures.py`
explains the signs. `scripts/vt equivalences check` fails if a row is missing or if the
signs of a function change. The signs are found by words, so they do not prove that the other
functions have the structure of Java. `layout/picard-loops.tsv` holds the number of
loops of each Java method, which this check needs.

[docs/VERIFICATION.md](docs/VERIFICATION.md) is a guide for a formal verification: what the
tables and documents claim, what has been checked, and what has not.

The module tree is generated. After adding a file, add a row to
`layout/modules.tsv` and run `python3 scripts/gen_layout.py`.

## Checks

```sh
cargo test --workspace --locked
scripts/vt layout check    # mapping tables, generated files and module tree
scripts/vt deps check      # dependencies against deps-allowlist.toml
scripts/vt equivalences check  # docs/EQUIVALENCES.md and layout/departures.tsv against the code
scripts/vt build check     # format, clippy, and what the build reads and links
```

Comparisons with Picard run outside this repository. They use the same inputs
for both programs and compare records, fields, decompressed content, index
lookups, exit status and failures. Compressed bytes may differ.
[docs/KNOWN-CONDITIONS.md](docs/KNOWN-CONDITIONS.md) lists the situations in
which Picard's own output varies.

## License

Include the following licenses and notices with binary distributions.

- [RuPicard](LICENSE) and [Picard](licenses/picard-LICENSE.txt) (MIT). Portions
  are translated from Picard, Copyright (c) 2017-2021 Broad Institute.
- The [Barclay license](third_party/Barclay/LICENSE.txt) (BSD-3-Clause) and
  the Commons Math [Apache-2.0 license](third_party/Commons%20Math/LICENSE.txt)
  and [NOTICE](third_party/Commons%20Math/NOTICE.txt). Also include the licenses
  of the [local ports](third_party/README.md) of Commons IO, Commons Lang,
  Google Cloud Storage NIO, HTSJDK, the Java class library and zlib.
- RuHTSJDK's `NOTICE.md` and `LICENSES/`, including the notices for
  java-behavior's Unicode tables and fdlibm translations. The Intel inflater
  model follows ISA-L, Copyright (c) 2011-2017 Intel Corporation (BSD), and
  puff by Mark Adler (zlib license). See [ISA-L](licenses/ISA-L-LICENSE.txt),
  [puff](licenses/puff-LICENSE.txt) and [fdlibm](licenses/fdlibm-NOTICE.txt).
- The [zlib license](licenses/zlib-LICENSE.txt). The gzip encoder in
  `third_party/zlib` is an altered version of zlib 1.3.1 written in Rust,
  Copyright (C) 1995-2024 Jean-loup Gailly and Mark Adler.

For each build, collect the licenses and notices of the other dependencies
and their bundled libraries from the pinned sources. Use
`cargo tree --locked -p rupicard -e normal --target <target-triple>` with
the release features to check the list. These include libdeflate, libbz2-rs-sys,
snap, subtle, the Unicode data and the TLS libraries and root certificates.
