# Guide to a formal verification

For the person who will prove that RuPicard does what Picard does. It says what is mapped and how to find it, what
each table and document claims, how far each claim has been checked, what nobody has judged, and in which order to
start. `python3 scripts/check_equivalences.py --coverage` counts the entries, the verdicts and the lines that each
verdict covers, and lists the entries with weak premises.

## The statement to prove

For every command, arguments and input files, RuPicard writes the same files, standard output and standard error and
ends with the same exit status as the reference. The reference is Picard 3.5.0 (`a53d7ebd`) with HTSJDK 5.0.0 on
Temurin 17.0.21.1, Linux x86-64, locale en_US.

This is not true as it stands. Three groups of exceptions belong into the statement:

- **Differences by decision or by lack.** [PORT_STATUS.md](../PORT_STATUS.md) lists the deliberate differences and
  those of the command line. The largest: an output that destroys its own input is refused, and only a few commands
  read remote files. Some log lines of Picard's libraries are missing. Compressed bytes can differ, their content cannot.
- **Cases in which one of the two fails.** [KNOWN-CONDITIONS.md](KNOWN-CONDITIONS.md) lists them, with the conditions.
- **Cases in which Java's own result varies.** Identity hashes, threads, random numbers, the clock and the size of the
  heap. For these the statement has to be weaker: the result of RuPicard is one that Java can give.
  KNOWN-CONDITIONS.md names the places in Picard's source.

## What is mapped, and how to find it

| Question | Where |
| --- | --- |
| Which Rust file belongs to a Java file? | `layout/picard-files.tsv`, 497 files with the hash of each Java source |
| Which Rust function belongs to a Java method? | `layout/picard-methods.tsv`, 3,790 methods and constructors with their Java lines |
| At which line is it? | `python3 scripts/check_correspondence.py --locations` |
| Are the Java files the right ones? | `python3 scripts/check_correspondence.py --source <picard>/src/main/java/picard` |
| Where does a function leave the structure of Java? | `layout/departures.tsv`, explained in `scripts/departures.py` |
| Why is the result the same there? | [EQUIVALENCES.md](EQUIVALENCES.md), entries `EQP-...`, and the file of the same name in RuHTSJDK, entries `EQH-...` |
| Which entry is this code about? | The comment `// Equivalence: ID` before the item |
| Which RuHTSJDK is meant? | The revision in `crates/core/Cargo.toml` |

A Java method that is split has several Rust functions, joined by `+`. The first one has the name of the Java method.
The others are private, and only these parts call them.

RuHTSJDK has no table of methods. Its files have the paths and names of HTSJDK's files below `src/main/rust`, and its
functions mostly the names of the methods. A reader has to pair overloaded methods by the comments in the source. The
ports of Barclay, Commons Math and other libraries in `third_party` have no table; most have a README.

How Java's language appears in the Rust code:

- An `int` or `long` is `i32` or `i64`. Arithmetic that can overflow in Java uses `wrapping_...`.
- An exception is an `Err` with the Java class and message (`JavaException`, `helpers/exceptions.rs`). A null
  reference that Java allows is an `Option`. The message of a `NullPointerException` names the variable of the Java
  code.
- A string with characters that UTF-8 cannot hold, or whose length counts, is a `JStr` of UTF-16 units.
- `HashMap` with a visible order is a model from `java-behavior`, not the map of Rust.
- `unsafe` is forbidden in this repository and in RuHTSJDK. RuHTSJDK calls the C library libdeflate through a crate.

## What each document claims, and how far it is checked

| Claim | Checked by machine at each merge | Checked by tests | By reading only |
| --- | --- | --- | --- |
| Each Java method has its Rust function | Name and number of the functions | | That the function is a port of this method |
| An entry `EQP-` or `EQH-` | Form, items, comments, Java lines, names in the premises | All entries but EQP-CLUSTER-MEMORY name unit tests that run both forms | The argument, and that the premises are complete |
| A verdict `harmless` in `departures.tsv` | That the signs of the function have not changed | | The reason. One reader has compared both sources, and nobody has repeated it |
| A verdict `entry` or `part` | That the entry or the Java method exists | | That it covers the function |
| A verdict `own` | That each helper in the files concerned has a row | | What the function must satisfy, and that it does |
| A model in `java-behavior` | | Millions to billions of calls against the JVM | |
| PORT_STATUS.md, KNOWN-CONDITIONS.md | | Runs of both programs outside this repository | Conditions marked as such |

`scripts/vt equivalences check` and `scripts/vt layout check` are the checks by machine. The signs in `departures.tsv`
are found by words and by counting loops, so a function without a sign can still differ from its Java method.

A premise of an entry says in brackets how it is ensured. For a proof these groups matter:

- `branch`, `error`, `type`, `code`, `java`: to be proved from the source.
- `entry`: another entry. These references have no cycle.
- `assert`: checked only in debug builds.
- `test`: rests on a test. If the test runs through the whole domain, as for the 256 bytes of a table, it is a proof.
- `model`, `observed`: rests on runs of Java. A proof can only assume it.
- `assumed`: nothing ensures it. Each is an obligation for the callers or a condition of the statement.

`--coverage` lists the entries with a premise of the kinds `assert`, `model`, `observed` and `assumed`.

## What nobody has judged

`--coverage` divides the functions of `crates/core` into those that a Java method is mapped to and the others, and by
their verdicts. More than half of the lines are in mapped functions without a sign. About a fifth is in functions
that are neither mapped nor have a sign or a verdict.

- **Helpers without a verdict.** They have no loop, thread, cache or search, and seven lines on average. Most are
  parts of a Java method, conversions or messages. Nobody has gone through them.
- **Helpers with a verdict.** They have been read once. Nearly all are used by SortSam, MarkDuplicates or
  MergeBamAlignment. Each row names the Java method whose part it is, or what the code must satisfy. The functions
  that these commands reach were taken from the intermediate code of the compiler.
- **Mapped functions without a sign.** They were ported and tested file by file, and the check found no word that
  points to another structure. Nobody has compared all of them line by line in one pass.
- **RuHTSJDK.** It has entries for its shortcuts and no table of departures. So a shortcut without an entry would not
  be noticed there. Much of the work of some commands is in the library, for example all of ValidateSamFile's
  validation.
- **`third_party`.** Tested, without entries. The table of departures does not cover it.
- **`crates/rupicard`**, the command line: it turns arguments into the fields of the commands. It has neither mapping
  nor table.

## What the models of Java assume

`java-behavior` is a package in the repository of RuHTSJDK. It models what the documentation of Java's classes leaves
open. Its authors used neither the source nor the byte code of the JDK. Each module has its rules, its evidence and
its limits in `java-behavior/docs`. All were compared with one JVM on one type of processor. There is no
other code for the same purpose.

| Module | Evidence | Limits that a proof must take over |
| --- | --- | --- |
| `hash_map` | 455 million orders, no difference | No order for many keys with equal hashes and no `compareTo`; no change during an iteration |
| `concurrent_hash_map` | 25 million maps from `putAll`, 77 million states, no difference | One thread at a time. No order after some removals from crowded groups |
| `sorted_collections` | 10^9 calls with every comparison, no difference | No live views, no callbacks that change the collection |
| `object_sort` | 51.5 million sorts with every comparison, no difference | None known for up to 7 x 10^7 elements |
| `parallel_sort` | 42,021 lengths up to 10^8, parallelism 1 to 256, no difference | If the ordering contradicts itself, the JVM may not end, and the model returns an error. The array after a failure is not covered |
| `priority_queue` | 2.7 x 10^9 calls, no difference | One thread |
| `decimal` | `float` completely, 1.4 x 10^9 values of `double`, no difference known | `double` is a sample. Locale en_US |
| `double_sum` | 1.5 x 10^9 terms, no difference | No parallel streams |
| `math` | `log1p`, `expm1`: no difference. **`log10`, `pow`, `log`, `exp` differ in the last bit** in up to 0.23 % of the arguments | Equality of bits is false here. A proof has to carry the error to the printed digits |
| `stream_buffering` | 5.9 million sequences of calls, no difference | Default charset UTF-8; members of less than 4 GiB. Writers of compressed output have their own code, which follows the rules of 10 million traces |
| `temp_file_name` | 181,503 names | ext4 |
| `zone_names` | 632 zones, 63.2 million instants, no difference | 1900 to 2100. The zone data and English names of this JVM |

Outside every model are sine, cosine, tangent and arc tangent (EQP-ARRAY-ANGLES), the bytes that libdeflate produces,
the file system, the clock, the XML parser roxmltree and the script engine for JavaScript filters.

## Order of proof

### Where an error would hurt most

An error that makes a run fail is noticed. One that writes a valid file with a wrong record is not. By this measure:

1. **The encoded form of a record** (EQH-DEFERRED-FIELDS, EQH-RECORD-OUTPUT, EQH-TAG-EDITS, EQH-MATE-TAGS,
   EQH-READ-END-PROJECTION, EQH-PACKED-TAGS). Nearly every command that writes BAM uses it. An error changes tags,
   flags or positions silently.
2. **Sorting** (EQH-EQUAL-RECORDS, EQH-SORTED-RUNS, EQH-SORT-KEYS). An error in the order of equal elements decides
   which read of a set stays unmarked. Six other entries name EQH-EQUAL-RECORDS in a premise, more than any other.
3. **Duplicate marking** (EQP-READ-ENDS-SORTER, EQP-COMPACT-READ-ENDS, EQP-PAIRED-FRAGMENTS). An error sets wrong
   duplicate flags, and later programs drop the reads.
4. **The pool of threads** (EQH-POOL, EQH-BGZF-POOL). An error can swap or lose blocks. Swapped blocks are still a
   valid file.
5. **The choice between alignments** in MergeBamAlignment (`AbstractAlignmentMerger`, the selection strategies). It
   has nearly the structure of Java and so no entry, except for EQP-MATE-CIGAR. No argument is written down, and it
   has to be compared with Java directly.
6. **VCF columns** (EQH-INFO-TEXT, EQH-INFO-BCF, EQH-INFO-ORDER, EQH-VCF-COLUMNS).
7. **Metrics.** An error gives a wrong number in a report, and no data are lost.

### Premises that many entries share

Prove each of these once:

- **A comparator is a total preorder.** For EQH-EQUAL-RECORDS, EQH-SORTED-RUNS, EQP-READ-ENDS-SORTER and all that
  build on them. The comparators are those for coordinate, query name and duplicate order in RuHTSJDK, and
  `compare_members`, `PairedReadComparator` and those in EQP-SORT-USERS here. Some subtract an `int` as Java does.
  Then it holds only while the difference does not overflow, and that condition belongs into the statement.
- **The encoded bytes are those of the record.** An invariant of `SAMRecord`: while the bytes count as valid, decoding
  them gives the fields that have not been set since. Every setter has to keep it. An edit of an array in place does
  not, as in HTSJDK. The six entries of point 1 and EQH-PACKED-RECORDS use it. It is best stated as one invariant of
  the type.
- **A job of the pool uses only its own data and waits for no other job.** For EQH-POOL, EQH-BGZF-POOL, EQH-SPILL-POOL
  and EQH-BLOCKS-AHEAD. The callers of `Ordered::submit` have to keep it. The workers of EQP-VCF-CHUNKS share a list of
  segments. That entry says which part of EQH-POOL it uses.
- **A floating-point sum has the same terms in the same order.** Then bits are equal without a theory of rounding.
- **No other program changes the input during the run.** A condition of the statement, not to be proved.

### Steps

1. **A pilot without dependencies.** `SingleBarcodeDistanceMetric::hamming_distance` (EQP-BARCODE-DISTANCE) is a few
   lines long, has three loops against one of Java, and needs the exact order of a failure. An overflow at the largest
   limit was found by reading and not by its test, which has such limits since. A proof would have found it. Next
   `Stats::measure` (EQP-INSERT-WIDTHS), and `iupac_mask` with its 256 cases (EQH-BASE-MASKS). They settle how Java's
   integers, exceptions and arrays are expressed on both sides.
2. **Entries of the first level.** They name no other entry: EQP-ASCII-FASTQ, EQP-MEAN-QUALITY, EQP-GC-WINDOWS,
   EQP-TRANSCRIPTS, EQP-ARTIFACT-CONTEXTS, EQP-VARIANT-SEGMENTS, EQP-ADAPTER-SEARCH, EQP-VCF-SUBSET, EQP-VCF-STATES,
   EQP-VCF-SITE-METRICS, EQP-VCF-SITE-ALLELES, EQH-OVERLAP-WALK, EQH-INTERVAL-MASK, EQH-DUPLICATE-KEYS,
   EQH-LOCUS-PAGES, EQH-LOCUS-COUNTER, EQH-INDEX-WINDOW, EQP-CONVERSION-TURNS, EQP-WORKER-COUNTS, EQP-BARCODE-LOOKUP,
   EQP-ELC-HASHES, EQP-NON-N-COUNT, EQH-FASTA-SEQUENTIAL. They can be proved in parallel. EQP-WGS-COUNTS follows from
   EQH-LOCUS-COUNTER.
3. **The record.** The invariant above, then EQH-DEFERRED-FIELDS, EQH-PACKED-TAGS, EQH-TAG-EDITS and
   EQH-RECORD-OUTPUT, then EQH-READ-END-PROJECTION and EQH-MATE-TAGS.
4. **Sorting.** The comparators, EQH-EQUAL-RECORDS, EQH-SORTED-RUNS, EQH-SORT-KEYS. What `Arrays.parallelSort` does
   with equal elements is only observed. The premise stays an assumption about the JVM.
5. **One thread first.** The pool can run every job on the calling thread (`RUPICARD_THREADS=1`). Prove the commands
   for that, and afterwards, separately, that the pool gives the results in the order of submission (EQH-POOL). The
   threads of the collectors (EQP-COLLECTOR-THREADS) need the same argument with failures. The Illumina converters
   have threads of their own. NUM_PROCESSORS=1 reads and converts one tile after the other, but each writer still has its
   thread. EQP-CONVERSION-TURNS comes first there, then EQP-ADAPTER-ORDER, and EQP-FAILED-CONVERSIONS last.
6. **Whole commands.** CleanSam has one short loop and shows how reading, one change and writing fit together. Then
   SortSam, MarkDuplicates and MergeBamAlignment, then the metrics, then the VCF commands.
7. **Mapped methods without a sign**, along the call graph of the commands that are done, and the helpers that they
   call.

### Before a proof of a function

- Read its row in `departures.tsv` and the entries in its comments. If it has none, compare it with the Java lines
  from `picard-methods.tsv` first. The mapping names the function and does not promise the same structure.
- Take the limits of the entry into the statement. They are not proved away anywhere else.
- If a premise turns out to be false, look for an input that shows it and run Picard and RuPicard on it. A false
  premise with equal results is an error of the entry. With different results it is an error of the program, or a case
  for KNOWN-CONDITIONS.md.
