# Rust port verification status

This snapshot targets the production sources of Picard 3.5.0 at
`a53d7ebd`. The preceding mapping inventory covered 496 of 497 files and
3,768 declarations. Its [22-declaration BaitDesigner gap](#unmapped-declarations)
is retained below as historical inventory; the new native implementation is
described separately and is not a newly verified complete declaration mapping.

Of the 496 mapped files, 492 have passed individual differential checks.
The remaining 4 are under review. Individual results do not cover every
combination of commands.

CheckIlluminaDirectory now rebinds empty DATA_TYPES fields to the shared
defaults used by BasecallsConverter. Existing Rust callers can use
BTreeSet::new().into() to construct a private set. Retain the returned
handle to see later updates. A borrowed slice is an immutable snapshot.

The standalone dispatcher now exposes all 121 upstream command names, including
BaitDesigner. Entry-point availability is not complete functional acceptance;
some commands retain known limitations.
RuHTSJDK is pinned to `3d2ede3c53618e4cd50376f623a74749433aa41e`.
The RunInfo.xml reader uses roxmltree 0.21.3.

PicardHtsPath.isOther uses RuHTSJDK to query GCS attributes. The default
transport makes anonymous requests. Callers can supply an HTTP transport
for authenticated requests. The differential tests used a local Storage API
fixture, including missing objects, directories, and service errors.
The pinned RuHTSJDK also adds an IteratorError::RuntimeException variant
for CRAM removal errors. Exhaustive matches may need an additional arm.

## Reader setup and decompression

The native launcher now selects the inflater before the default SAM reader
factory captures it. USE_JDK_INFLATER skips installation. It can therefore
retain an inflater installed by an earlier invocation in the same process.
The tests compared 72 sequences of four invocations against Picard 3.5.0.

The Intel fallback in RuHTSJDK handles incomplete code trees and checks
back-references even with a zero-length output. The two inputs in
[RuHTSJDK issue 66](https://github.com/BioCode-Commons/RuHTSJDK/issues/66)
matched in 288 command comparisons across SortSam, CollectQualityYieldMetricsFlow
and ValidateSamFile, using the default and explicit JDK modes. The eight-host
block checks covered 51,600 comparisons of return values, errors and destination
bytes. These results cover the tested inputs and the fixed reference runtime.

ValidateSamFile matched all 4,800 exit statuses. There were 4,368 exact
comparisons and 408 equivalent failures with different diagnostic wording.
The remaining 24 verbose reports differed only in the array identifier
following `[I@`. The reference itself produced two identifiers across hosts.
The Rust display uses an array content hash. The functional check
accepts these 24 reports with the identifiers recorded separately.
Each report had exactly one such field in CG_TAG_FOUND_IN_ATTRIBUTES.
All other bytes matched, including the read name and record number.

## Barcode lane and output validation

ExtractBarcodesProgram.LANE now uses `Option<Vec<i32>>`. Rust callers can
use `None` for an unset field, `Some(Vec::new())` for an explicit empty
list, and `Some(vec![1])` for one lane. Command-line syntax is unchanged.
Output preflight retains the original error type. All 1,080 completed
comparisons matched the error and output criteria.

ExtractIlluminaBarcodes also passed 24 missing-second-lane cases on eight
hosts with three rounds each. Both programs produced the same 60 rows for
lane one, wrote no metrics and reported the same missing data types for
lane two. The Java main thread threw PicardException before the executor
shut down. The JVM stayed alive. Rust reported the error and exited with
status 1. These cases pass on the matching error and partial files. There
is no Java exit status to compare. This exception to the exit check requires
an observed Java error. It does not apply to a stalled write without one.

## Basecalls export commands

The standard and native launchers replayed 6,990 comparisons on eight
hosts against saved Picard 3.5.0 results for the same inputs and trials.
Both launchers agreed in every completed comparison. The totals below
count a case once per host and round.

| Command | Completed comparisons | Equivalent errors | Records |
| --- | ---: | ---: | ---: |
| IlluminaBasecallsToSam | 2,544 | 1,320 | 21,844,416 |
| IlluminaBasecallsToFastq | 3,246 | 1,224 | 29,482,224 |
| Additional FASTQ boundary cases | 1,200 | 624 | 0 |

The SAM checks covered 262,190,424 fields. Callback threads and ambiguous
barcode assignments can affect output. The callback review is open.
Command availability is separate from full API acceptance.

For IlluminaBasecallsToFastq, both launchers matched all 30
completed single-worker trials with MAX_RECORDS_IN_RAM set to four.
The remaining 18 of 48 Java trials were still waiting for queue space at
the time of review. No exception or final output was available. The
acceptance decision allows these 18 stalls as an explicit exception.
They are excluded from the completed comparison count.

When a null quality array causes a write to fail, the writer preserves
the bytes Java emitted before the error. In the empty sequence case this
includes the first six bytes. All 4,248 direct checks matched the Java
bytes and error stage on eight hosts. This includes 144 observations
where the earlier build omitted those six bytes.

The timing comparison used 24 runs per workload and launcher. On the
standard launcher, median paired changes relative to the shared-array
build ranged from a 1.1% reduction in time to a 0.2% increase. Relative
to the build before array sharing, plain SAM and FASTQ took 9.0% and
11.5% longer. Median times for plain FASTQ were 1.827 s for Java,
1.072 s before sharing, 1.185 s with sharing and 1.187 s with the write
fix. Median peak memory was 228.9, 99.6, 100.8 and 100.8 MiB respectively.

A separate replay on the same eight hosts tested the two command forms
for all 48 single-worker cases. Both Rust launchers returned success with
120 records and 10,320 bytes each. Every file matched a completed Java
output for the same input. No final comparison is possible for the 18
individual Java invocations with an open, empty output file.

## Tile order and lane metrics

Across eight hosts, 6,984 public calls yielded 538,368 tiles. All six
fields matched by lane and tile. Replaying the original reducer with
the same tile order reproduced the finite results. The linear fit
check covered 2,925,024 pairs. All finite values and exception details
matched. A NaN can have different sign or payload bits. These raw bits
are recorded separately.

Of 336 command comparisons, 288 agreed after excluding run metadata.
One synthetic sparse-lane case changed row order in 24 comparisons.
Join those outputs by lane and read type. A second stress case changed
the serialized density in 24 comparisons. The original Java command
produced both 9007199254741000 and 9007199254741004 in repeated calls,
384 times each. A threshold between these two values can change the
outcome on this artificial input.

## Barcode metrics map

The exposed metrics map preserves iteration order after deletion and
reinsertion. In an isolated comparison, all 145,920 snapshots matched
Java. The earlier build differed in 74,352 of these observations. A
separate selection problem remains when equal scores and colliding
keys interact. In the combined set of 432 comparisons, 360 matched and
72 changed the selected label or per-label counts. Each of these 72
comparisons created 32 independent extractors. On the same inputs Java
selected eight or nine different labels. Every Rust choice occurred
in the corresponding Java series. Match flags, distances and total
counts agreed. Only 192 of 2,304 choices agreed at the same position.
Acceptance covers individual choices and does not guarantee identical
per-label totals or frequencies.

## BasecallsConverter label assignment

The direct maybeDemultiplex comparison passed under the repeated-Java
criterion. It checked the return value, stored label, exception and all
six counters for every label and the unmatched group. On eight hosts
over three rounds, 192 of 216 comparisons matched exactly, including
default settings, real input and a 108,000-call replay. The abstract
processing hook is evaluated with each concrete converter separately.

The other 24 comparisons used 16 colliding artificial keys and permitted
ties. Each comparison created 32 fresh objects in one JVM. Java produced
nine distinct complete two-call outcomes per comparison. Every Rust
outcome including its final counters occurred in the corresponding JVM.
Only 120 of 768 outcomes matched at the same ordinal. A tied record can
go to a different label, and aggregate counts by label can change.
This result does not establish identical selection frequencies. See also
[parser order](#tile-boundaries-and-parser-order).

## Adapter selection

All 72 ordinary comparisons matched, allowing two parameter names
to differ in null-pointer messages in each edge trial. For each of
14 plans on eight hosts over three rounds, the original Java code ran
128 independent constructions. Every Rust object produced a complete
history, including its final XT tags, observed in the corresponding
Java set. The two aggregate tests covered 1,488 independent objects.
672 matched positionally. None of the 48 full concatenations matched.
Ties can change the clipping position for an individual read.

## Fingerprint score comparisons

A separate eight-host check of FingerprintChecker matched 600 of 624
cases exactly. The remaining 24 had small probability differences when
combining read groups. Merging distinct groups in encounter order in
the Java test harness reproduced the Rust values in all 24 cases.
In separate runs on each host, six fresh Java processes agreed with
one another. In each of 24 new JVMs, ten successive calls on the same
input varied in the low bits of the probabilities. The largest absolute
difference from Rust in this check was below 2.2e-14. The reported
genotypes, counts and match results agreed for these inputs. A future
threshold between two differing values could still change a decision.

The collision tests now retain all 16 distinct read groups in one
hash bin. Across eight hosts, the follow-up suite checked 960 API cases
and 432 command runs. Of the command runs, 384 matched exactly and
48 differed only in order. The largest absolute probability difference
in the collision tests was below 2.2e-14. Repeated Java runs also
produced the Rust scores. Differences in low bits can span many ULPs
near zero.

Reading partially updated scores can change their ranking. In 73,728
reads, 2,571 rankings differed before the evidence refresh. Repeated
reads in a single JVM produced both rankings. After the refresh, the
rankings agreed. The genotype and threshold decisions agreed in this
test. Callers relying on intermediate rankings should check their own
inputs.

## Shared Illumina arrays

ClusterDataToSamConverter now shares bases and qualities with the source
ReadData. Replacing a field detaches only that field. Rust callers can
use SharedBytes::new(bytes) instead of Rc::new(RefCell::new(bytes)).
The array has a fixed length. Drop the borrow_mut guard before reading
an edit through a different handle. A borrowed slice is a snapshot.

All 72 converter comparisons on eight hosts passed across edge, real and
large inputs. The checks included 12,063,600 cases. A separate 1,728
scenarios matched all 10,800 state observations, including 216 null
exceptions. The previous build differed in 8,640 observations. A reader
check covered 6,463,992 records in 96 groups. A further 24 groups with
order-dependent parser results remain separate from this acceptance.

For 500,000 converter cases the median time including output was 5.552 s
in Java, 5.464 s in the previous Rust build and 5.181 s with sharing.
Some end-to-end cases were slower in separate runs. The shared-buffer
change is accepted for correctness. No overall speedup is claimed.

## Command help and heap limits

The exit status and both output streams matched live Java for 2,952
comparisons per launcher at a 1 GiB Java heap limit. The test covered
120 long help requests and three short help requests on eight hosts in
three rounds. At a 768 MiB limit, 24 EstimateLibraryComplexity results
per launcher differed. Java computes the default MAX_RECORDS_IN_RAM from
its heap. Rust uses a 1 GiB baseline. Set MAX_RECORDS_IN_RAM explicitly
when comparing runs with different memory limits.

## HiSeq PF failure metrics

The command and its reuse checks passed on eight hosts, three trials per
input. The 1,944 CLI comparisons covered both Rust launchers. We counted
each host, input and trial once. Another 360 comparisons exercised repeated
calls to the same command object. The exit statuses, reported metrics and
file effects agreed. In 48 CLI cases, diagnostics listed the same missing
data types in a different order. In another 48 cases, a truncated input
caused a different reader diagnostic. Each command returned 4 and left
existing reports unchanged.

A separate test repeated that failure 96 times on each command object
before a successful call. Across 24 JVMs, all 2,304 failures returned 4.
Each JVM logged three distinct diagnostics for the same input, including
the one Rust produced. The test alternated between existing and absent
report files. Both implementations preserved the existing files and
created no reports on failure. All 24 successful calls then produced
byte-identical summary and detailed reports.

The public reader is tracked separately. In 16,128 observations, all
records matched in order. At the same iteration, 6,024 observations differed
in the failing method and exception class and 456 differed in diagnostic
text alone. For each input and trial, every Rust outcome occurred in the
corresponding JVM. The multi-tile observations are [recorded separately](#tile-boundaries-and-parser-order).

## Tile boundaries and parser order

CollectIlluminaBasecallingMetrics matched the agreed criteria in 2,232
command comparisons on eight hosts with three rounds per input. Each pair
used identical arguments and files. Both Rust launchers agreed. All 744
successful reports matched after decompression and exclusion of the start
time. The 1,488 nonzero exits included 57 differences in the display order
of missing data types. In 120 other cases the fresh JVM reported a
different failure. Each complete Rust error and each fresh Java error
recurred in the corresponding 96-call Java run on the same input.

Reusing a command object gave 720 additional comparisons covering 1,608
calls. All 1,224 reports matched byte for byte. For 48 comparisons the
first Java error differed. The complete Rust sequence, including the
reports after that failure, occurred in the corresponding JVM. No reports
were assembled from separate trials.

IlluminaDataProviderFactory passed 8,112 cases covering 6,463,992 records
and 114,766,272 fields on the tested inputs. A separate order test opened
1,728 providers. Every complete Rust result occurred in the corresponding
JVM on the same input. Java chooses the first parser by iterating a map
keyed by parser objects. Rust uses the format list. Both use the first
parser to select the tile and check for more records. A test-only reverse
order control confirmed that all records and operations matched with the
same first parser. Neither production code nor the tests inject JVM
identity hashes.

**Malformed input can change tile assignments.** With aligned boundaries
all 576 comparisons agreed across both orders. With equal totals but
misaligned boundaries, 312 of 576 comparisons assigned a different tile to
the second and third records. Their bases and filter flags agreed. The
624 tile differences can change per-tile summaries and identifiers derived
from tile numbers. With unequal totals, 216 of 576 comparisons differed
in when and how the reader failed, affecting 648 operations. Acceptance
uses the behavior observed across repeated Java calls. It does not promise
the same tile or error at a particular call number on malformed input.

## Primary alignment keys

The acceptance criteria for PrimaryAlignmentKey cover equality, ordering,
key lookups, hash differences between names with the same pairing status,
and downstream reports. Across eight hosts and three rounds, all 72 direct
groups matched these criteria, including 3,007,848 pair comparisons.
All 1,392 CompareSAMs runs matched on exit status, standard output and
metrics after excluding the start time. These included 408 nonzero exits.

Absolute hash values differed in 4,859,208 observations. The Java enum
identity contribution can vary across JVM instances with different
initialization orders. The Rust implementation keeps a process-local
contribution. Neither implementation provides persistent identifiers.
The tests supplied no JVM identity values to Rust.

## Temporary directory permissions

As in Picard, the command line setup requests read and write permissions
for everyone on each TMP_DIR target, including existing targets. Symbolic
links resolve to the target. Use a private parent for sensitive data.
The tests ran under private parents. With umask 077, all 2,304 observed
temporary subdirectories had mode 0766 in both programs. The tests also
covered existing files, symbolic links, nested paths and failed creation.

## Unmapped declarations

Historical inventory before the native BaitDesigner increment below. The table
records the previous mapping status; it is not the current CLI availability list.

Picard 3.5.0 at `a53d7ebd` has 22 declarations without a verified Rust
counterpart, all in `util/BaitDesigner.java`. The list includes one
constructor, 20 concrete methods and one abstract method. The Rust file
`crates/core/src/picard/util/bait_designer.rs` exists. Its presence
does not establish a verified mapping or a standalone command.

**Scope** — The synthetic probe design feature is excluded from this porting
pass. Supporting methods are listed with the excluded feature, including
ordinary accessors. No mapping or test result is claimed for them. A row
marked *Abstract* is a declaration with no Java implementation body.
Methods in other files with unresolved behavior are tracked separately.

| Java lines | Declaring type | Member | Kind | Rust mapping |
| ---: | --- | --- | --- | --- |
| 78–80 | `BaitDesigner.Bait` | `Bait` | Constructor | Unmapped |
| 83–92 | `BaitDesigner.Bait` | `addBases` | Method | Unmapped |
| 94–96 | `BaitDesigner.Bait` | `getMaskedBaseCount` | Method | Unmapped |
| 98–104 | `BaitDesigner.Bait` | `toString` | Method | Unmapped |
| 106 | `BaitDesigner.Bait` | `setBases` | Method | Unmapped |
| 108 | `BaitDesigner.Bait` | `getBases` | Method | Unmapped |
| 117–161 | `BaitDesigner.DesignStrategy (anonymous class 1)` | `design` | Method | Unmapped |
| 169–237 | `BaitDesigner.DesignStrategy (anonymous class 2)` | `design` | Method | Unmapped |
| 245–264 | `BaitDesigner.DesignStrategy (anonymous class 3)` | `design` | Method | Unmapped |
| 268 | `BaitDesigner.DesignStrategy` | `design` | Abstract | Unmapped |
| 339–342 | `BaitDesigner` | `requiresReference` | Method | Unmapped |
| 345–353 | `BaitDesigner` | `makeBaitName` | Method | Unmapped |
| 356–364 | `BaitDesigner` | `getMaskedBaseCount` | Method | Unmapped |
| 366–381 | `BaitDesigner` | `customCommandLineValidation` | Method | Unmapped |
| 383–386 | `BaitDesigner` | `estimateBaits` | Method | Unmapped |
| 388–498 | `BaitDesigner` | `doWork` | Method | Unmapped |
| 501–525 | `BaitDesigner` | `calculateStatistics` | Method | Unmapped |
| 528–551 | `BaitDesigner` | `writeParametersFile` | Method | Unmapped |
| 553–559 | `BaitDesigner` | `writeDesignFastaFile` | Method | Unmapped |
| 562–575 | `BaitDesigner` | `writeBaitFasta` | Method | Unmapped |
| 578–585 | `BaitDesigner` | `getBaitSequence` | Method | Unmapped |
| 594–640 | `BaitDesigner` | `writePoolFiles` | Method | Unmapped |

## Default alignment filtering and sparse cycle lookup

The default implementation of AlignmentProvider.ignoreAlignment now keeps
all records. SamAlignmentMerger retains its own override. The comparison
used the original ten-record input and a 500,000-record replay, with three
runs on each of eight hosts. For each record it checked the filter result,
the flags and preservation of the name.

TileMetricsUtil now constructs the phasing file lookup with Java Integer
key ordering for crowded buckets. The comparison covered 17 API cases and
two CLI cases on eight hosts, each repeated three times. Both CLI entry
points produced the same lane and phasing metrics as Picard for the real
and sparse fixtures. The public iteration order of other tile collections
remains under review.

## Verification with RuHTSJDK 5a61804

Each case used identical inputs for Picard and Rust on eight hosts,
with three rounds per host. Each group counts once across launchers
and repeated builds. The suites include real, large and edge cases.

| Command | Cases | Groups | Equivalent errors | Additional checks |
| --- | ---: | ---: | ---: | --- |
| FilterSamReads | 70 | 1,680 | 888 | Script filters, records and error behavior |
| FilterVcf | 52 | 1,248 | 288 | 18,312 index queries across 984 indexed comparisons |
| CollectIlluminaLaneMetrics | 121 | 2,904 | 1,248 | 2,040 CLI and 864 direct API comparisons, including mixed metric classes |

The large five-filter script case in FilterVcf took 22.98 seconds in Rust
and 6.47 seconds in Java, with median peak memory of 27.7 and 714.8 MiB
respectively. This performance regression remains open.

## BAM record storage with RuHTSJDK d3399fd

RuHTSJDK shares immutable reference names and stores single-operation
CIGARs inline. Read names and cached CIGAR text use boxed strings. On the
tested x86-64 build, a SAMRecord occupies 320 bytes before heap storage,
down from 336 bytes. These changes require no new dependencies.

The table compares Picard 3.5.0, RuPicard at 372b12d with RuHTSJDK
5a61804, and the same RuPicard sources with RuHTSJDK d3399fd. The three
executables rotated through the same four physical cores, with three
rounds on each of eight hosts. Values are median elapsed seconds and
median peak RSS in MiB over 24 runs. The million-record inputs are
expansions of a shared test sample.

| Workload | Java s | Previous Rust s | Rust s | Java MiB | Previous Rust MiB | Rust MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MarkDuplicates, 1M records | 11.299 | 7.909 | 7.333 | 827.6 | 167.6 | 168.4 |
| Mate CIGAR, 1M records | 8.834 | 6.245 | 5.585 | 766.8 | 28.8 | 27.2 |
| MarkDuplicates, SNVQ | 3.963 | 1.082 | 0.985 | 660.2 | 26.3 | 26.4 |
| Mate CIGAR, HG008 | 3.112 | 0.782 | 0.682 | 409.4 | 21.2 | 21.2 |

Adding both million-record times within each host and round gave a
median paired reduction of 8.68% against the previous Rust build and
35.96% against Java. On one host MarkDuplicates still took 15.43 s
versus 14.05 s for Java. Peak RSS for that command increased slightly
across the eight hosts. Isolating just the boxed strings against 7d94a97
showed a 0.78% slowdown for MarkDuplicates and a 0.91% improvement for
the mate CIGAR variant on these inputs.

The full comparison with 7d94a97 and d3399fd matched the reference
in 10,848 groups, including equivalent errors, 70,219,968 records and
4,800 index queries. Separate direct comparisons with 372b12d and the
earlier reference-name optimization passed 96 groups each. These
checks cover duplicate marking. The historical checks below retain
their original versions.

## Earlier four-core duplicate marking benchmarks with RuHTSJDK 5a61804

Picard 3.5.0, Rust at `cae379a` and the ordered BAM writer ran on the
same four physical cores per invocation. Each of eight hosts ran three
rounds with rotating execution order. The JVM used four active processors.
The table shows medians over 24 runs per executable, including startup.
Elapsed time is in seconds and peak RSS is in MiB.

| Workload | Java s | Previous Rust s | Rust s | Java MiB | Previous Rust MiB | Rust MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MarkDuplicates, 1M records | 11.291 | 10.184 | 7.931 | 828.5 | 168.1 | 168.1 |
| Mate CIGAR, 1M records | 8.935 | 9.654 | 6.271 | 766.2 | 28.7 | 28.8 |
| MarkDuplicates, SNVQ | 4.038 | 1.306 | 1.116 | 641.9 | 23.7 | 26.3 |
| Mate CIGAR, HG008 | 3.172 | 1.395 | 0.786 | 408.5 | 21.1 | 21.2 |

One worker writes BAM records in order while the caller marks the next
batch. It uses the existing RuHTSJDK encoder, index and checksum settings.
This path requires one regular input with a `.bam` suffix of at least
128 KiB, a new `.bam` output path and at least two available processors.
Other inputs, streams and overwrites keep synchronous output.

Both million-record runs improved over the previous Rust executable in
all 24 paired comparisons per command. Median paired elapsed time fell
22.0% for MarkDuplicates and 35.3% for Mate CIGAR. Median CPU time rose
from 10.17 to 11.74 seconds and from 9.65 to 10.05 seconds respectively.
Each command beat Java in 21 of the 24 runs. On w3, Rust took 16.85 s
against 14.52 s for Java and 12.23 s against 10.45 s for Java respectively.
These million-record fixtures are expansions of a shared test sample.

Of 294 successful workloads, 147 had higher median paired elapsed time
ratios than the previous Rust build. All 147 had median elapsed times
below 50 ms in both Rust builds. Only `flow_start` exceeded a 5% increase
in the paired timing ratio. Its median ratio rose 7.0%.

The comparison covered 5,496 MarkDuplicates cases and 5,352 Mate CIGAR
cases. Both builds matched the reference across 70,219,968 records and
4,800 index queries per executable, including checks for equivalent errors,
partial files, decoded content, record order, tags and metrics. The native
launcher passed 452 additional cases on w0. Tests on all eight hosts also
compared serial and threaded output around batch boundaries, including
failures during input, writing and close.

## Earlier two-core duplicate marking benchmarks

Both commands ran against Picard 3.5.0 and the Rust build at `33c9ff6`.
The tests used the same inputs, compression, index and checksum settings
for all three executables. Execution order rotated over three rounds on
each of eight hosts. The sample includes every host, including w3.
Timings include process startup. Memory is peak RSS in MiB. Each column
reports the median of 24 runs for that executable.

| Workload | Java s | Prior Rust s | Rust s | Java MiB | Prior Rust MiB | Rust MiB |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| MarkDuplicates, 1M records | 12.266 | 11.021 | 10.153 | 795.4 | 168.0 | 168.5 |
| Mate CIGAR, 1M records | 9.492 | 11.858 | 9.627 | 751.7 | 28.7 | 28.9 |
| MarkDuplicates, SNVQ | 4.438 | 1.317 | 1.305 | 629.1 | 25.0 | 23.7 |
| Mate CIGAR, HG008 | 3.553 | 1.525 | 1.398 | 350.5 | 21.1 | 21.2 |
| MarkDuplicates, dense optical group | 3.716 | 0.253 | 0.033 | 498.9 | 23.8 | 19.8 |

The million-record input is an expansion of a shared test fixture.
The dense optical case puts 768 read pairs into one group. Its timing
should not be extrapolated to whole genomes. The two real inputs above
contain 26,577 and 100,000 records respectively.

All 24 million-record pairs were faster than the prior Rust build for
each command. Mate CIGAR remained 1.4% slower than Java by median
paired ratio. On w3 the million-record medians were 22.37 s versus
15.40 s for MarkDuplicates and 19.65 s versus 11.72 s for Mate CIGAR
(Rust versus Java). Among 294 successful workloads, 95 showed a higher
paired time ratio than the prior Rust build. All 95 had median elapsed
times below 22 ms in both Rust builds. Process startup is included.

All 5,496 MarkDuplicates and 5,352 MarkDuplicatesWithMateCigar comparisons
matched for both Rust versions, including equivalent errors. The comparison
covered decompressed output, ordered records, tags, metrics, index counts
and 4,800 region queries per executable. The native launcher separately
passed all 452 cases on w0. Additional checks covered optical flags, queue
events and read name parsing. Order-sensitive cases are described below.

## Order-sensitive results

Except for the overlap check below, we use two checks when Java varies. The implementations
must agree when given the same traversal, and ordinary Rust output must
occur in unmodified Java runs on the same input. A match can require
repeated Java calls in one JVM. Each direct collection test covers a
complete independent collection. It does not establish a match for a
batch of unrelated collections.

- **Fingerprints.** Both crosscheck commands preserved all 19 fields and
  keyed matrix values. Use labels to identify rows and columns.
- **RNA.** CollectRnaSeqMetrics matched directly in 1,251 of 1,440 cases.
  Another 144 involved header order. In 45 cases with colliding transcript
  keys, traversal can change the two end-bias medians and 32 of 101
  coverage values, or cause an index error. All 384 same-order controls
  agreed, including 96 equivalent errors. Each observed Rust outcome had
  a complete Java counterpart. The CLI now applies Picard's defaults
  when the caller omits them.
- **Mate CIGAR.** Each of 9,216 independent sets had a complete Java
  counterpart. The selected duplicate IDs can change while histogram
  totals stay the same.
- **Merging.** MergeSamFiles passed 576 paired comparisons with 2,592
  index queries per launcher. All 72 extra tie cases differed from a
  fresh JVM in record order. Repeated unmodified Picard calls produced
  the same complete SAM as Rust in every case. A downstream step that
  keeps the first tied record can retain a different sequence.
- **Multiple metrics.** Of 2,952 comparisons, 2,937 matched immediately.
  In the other 15, only the order of accumulation levels in the header
  varied. Java also produced both complete reports in Rust's order.
  All 456 additional RNA results had a Java counterpart on the same
  host. The 1,440 controlled comparisons included 240 equivalent errors.
  These suites overlap with the parser tests and are counted separately.

In the large indexed merge, the median elapsed times for the main launcher
were 4.81 seconds in Rust and 3.84 in Java. For the native launcher they
were 9.12 and 3.91 seconds respectively. Both launchers ran concurrently
on separate CPU sets. The cause of this slowdown remains open.

### Overlapping read pairs

CollectSamErrorMetrics, ErrorType and OverlappingReadsErrorCalculator
passed under a specific rule for multiple eligible mates. Rust takes the
first eligible mate in input order. Picard uses the first match in a
HashSet of record objects. This rule accepts matching output with the
same candidate order even if a complete report has never been observed
in the original JVM runs. It applies only to these three files.

We compared 26 cases on eight hosts in three rounds. A test-only build
of Picard 3.5.0 used LinkedHashSet for this one candidate set. Both Rust
launchers and the preceding Rust build matched all 624 ordered trials,
including 96 equivalent errors. The comparison covered 7,104 reports
and 636,240 fields. Production builds use no JVM identity hashes.

Against unmodified Picard, 351 trials matched directly, including all
72 trials on real data. Another nine matched complete Java results from
other trials of the same case. The remaining 264 trials across 11 cases
had no observed complete Java match. Only overlapping_error reports
differed. The 5,313 changed fields included 2,013 quality scores. In one
deliberately ambiguous case, the overlap count was 484 in Java and 512 in
Rust. The reference-only quality score was 5 and 7 respectively.

These reports do not modify input alignments. A downstream quality filter
that uses these counts or scores can reach a different decision.

## New files

| Picard source | Status | Verification notes |
| --- | --- | --- |
| [analysis/CollectMultipleMetrics.java](./crates/core/src/picard/analysis/collect_multiple_metrics.rs) | Passed with order checks | The nested parser now retains the selected mode across successive commands. See the accumulation levels and RNA tests above. |
| [analysis/CollectRnaSeqMetrics.java](./crates/core/src/picard/analysis/collect_rna_seq_metrics.rs) | Passed with order checks | Transcripts with the same name and bounds can share coverage across genes. Traversal can change the reported strand bias or cause a Java exception. |
| [analysis/directed/RnaSeqMetricsCollector.java](./crates/core/src/picard/analysis/directed/rna_seq_metrics_collector.rs) | Passed with order checks | Transcripts with the same name and bounds can share coverage across genes. Traversal can change the reported strand bias or cause a Java exception. |
| [analysis/replicates/CollectIndependentReplicateMetrics.java](./crates/core/src/picard/analysis/replicates/collect_independent_replicate_metrics.rs) | Passed separately | Repeat the checks in the integrated build. |
| [annotation/GeneAnnotationReader.java](./crates/core/src/picard/annotation/gene_annotation_reader.rs) | Passed with order checks | Transcripts with the same name and bounds can share coverage across genes. Traversal can change the reported strand bias or cause a Java exception. |
| [annotation/RefFlatReader.java](./crates/core/src/picard/annotation/ref_flat_reader.rs) | Passed with order checks | Transcripts with the same name and bounds can share coverage across genes. Traversal can change the reported strand bias or cause a Java exception. |
| [cmdline/CommandLineProgram.java](./crates/core/src/picard/cmdline/command_line_program.rs) | Passed | All 2,520 process comparisons and 168 permission cases matched on eight Linux hosts. |
| [fingerprint/CalculateFingerprintMetrics.java](./crates/core/src/picard/fingerprint/calculate_fingerprint_metrics.rs) | Passed separately | Repeat the checks in the integrated build. |
| [fingerprint/CheckFingerprint.java](./crates/core/src/picard/fingerprint/check_fingerprint.rs) | Passed separately | Repeat the checks in the integrated build. |
| [fingerprint/ClusterCrosscheckMetrics.java](./crates/core/src/picard/fingerprint/cluster_crosscheck_metrics.rs) | Passed separately | Repeat the checks in the integrated build. |
| [fingerprint/CrosscheckFingerprints.java](./crates/core/src/picard/fingerprint/crosscheck_fingerprints.rs) | Passed with order checks | Concurrent traversal can permute matrix rows and columns. Compare identifiers and all keyed values. |
| [fingerprint/CrosscheckReadGroupFingerprints.java](./crates/core/src/picard/fingerprint/crosscheck_read_group_fingerprints.rs) | Passed with order checks | Concurrent traversal can permute matrix rows and columns. Compare identifiers and all keyed values. |
| [fingerprint/ExtractFingerprint.java](./crates/core/src/picard/fingerprint/extract_fingerprint.rs) | Passed separately | Repeat the checks in the integrated build. |
| [fingerprint/FingerprintChecker.java](./crates/core/src/picard/fingerprint/fingerprint_checker.rs) | Passed with order checks | [Score comparisons](#fingerprint-score-comparisons) include colliding keys and partial score reads. |
| [fingerprint/IdentifyContaminant.java](./crates/core/src/picard/fingerprint/identify_contaminant.rs) | Passed separately | Repeat the checks in the integrated build. |
| [illumina/BarcodeExtractor.java](./crates/core/src/picard/illumina/barcode_extractor.rs) | Passed with order checks | [Permissive barcode ties](#barcode-metrics-map) can change the selected label and per-label counts. |
| [illumina/BasecallsConverter.java](./crates/core/src/picard/illumina/basecalls_converter.rs) | [Passed with order checks](#basecallsconverter-label-assignment) | Permissive ties can change label assignments and per-label totals. |
| [illumina/BasecallsConverterBuilder.java](./crates/core/src/picard/illumina/basecalls_converter_builder.rs) | Under review | Callbacks can run on a different thread than in Java even when record output matches. |
| [illumina/CheckIlluminaDirectory.java](./crates/core/src/picard/illumina/check_illumina_directory.rs) | Passed | 744 comparisons across eight hosts covered shared defaults, retained references, command reuse, and both CLI forms. |
| [illumina/ClusterDataToSamConverter.java](./crates/core/src/picard/illumina/cluster_data_to_sam_converter.rs) | [Passed](#shared-illumina-arrays) | Edits through either handle agree with Java, including when fields share the same array. |
| [illumina/CollectIlluminaBasecallingMetrics.java](./crates/core/src/picard/illumina/collect_illumina_basecalling_metrics.rs) | [Passed with order checks](#tile-boundaries-and-parser-order) | Repeated commands and post-error reports matched Java outcomes. |
| [illumina/CollectIlluminaLaneMetrics.java](./crates/core/src/picard/illumina/collect_illumina_lane_metrics.rs) | Passed | CLI and direct tests passed, including mixed metric classes. |
| [illumina/ExtractBarcodesProgram.java](./crates/core/src/picard/illumina/extract_barcodes_program.rs) | Passed with order checks | [Permissive barcode ties](#barcode-metrics-map) can change the selected label and per-label counts. |
| [illumina/ExtractIlluminaBarcodes.java](./crates/core/src/picard/illumina/extract_illumina_barcodes.rs) | Passed with shutdown difference | [Lane validation, matching errors and partial output](#barcode-lane-and-output-validation). Java can leave an executor alive after a missing lane. |
| [illumina/IlluminaBasecallsToFastq.java](./crates/core/src/picard/illumina/illumina_basecalls_to_fastq.rs) | Passed with a Java stall exception | Both launchers matched all 4,446 completed comparisons. The [18 Java waits](#basecalls-export-commands) are documented separately. |
| [illumina/IlluminaBasecallsToSam.java](./crates/core/src/picard/illumina/illumina_basecalls_to_sam.rs) | Under review | Both launchers matched 2,544 comparisons. Callback threads and upstream parsing remain under review. |
| [illumina/MarkIlluminaAdapters.java](./crates/core/src/picard/illumina/mark_illumina_adapters.rs) | Passed separately | Repeat the checks in the integrated build. |
| [illumina/SortedBasecallsConverter.java](./crates/core/src/picard/illumina/sorted_basecalls_converter.rs) | Under review | Callbacks can run on a different thread than in Java even when record output matches. |
| [illumina/UnsortedBasecallsConverter.java](./crates/core/src/picard/illumina/unsorted_basecalls_converter.rs) | Under review | Callbacks can run on a different thread than in Java even when record output matches. |
| [illumina/parser/IlluminaDataProviderFactory.java](./crates/core/src/picard/illumina/parser/illumina_data_provider_factory.rs) | [Passed with order checks](#tile-boundaries-and-parser-order) | Malformed input can change tile labels and the operation that fails. |
| [illumina/parser/TileMetricsUtil.java](./crates/core/src/picard/illumina/parser/tile_metrics_util.rs) | Passed with order checks | [Tile values](#tile-order-and-lane-metrics) matched by lane and tile. Numeric comparisons treat NaN payloads separately. |
| [illumina/quality/CollectHiSeqXPfFailMetrics.java](./crates/core/src/picard/illumina/quality/collect_hi_seq_x_pf_fail_metrics.rs) | [Passed with diagnostic differences](#hiseq-pf-failure-metrics) | Failed inputs preserved existing reports. The next successful call matched Java. |
| [sam/FilterSamReads.java](./crates/core/src/picard/sam/filter_sam_reads.rs) | Passed | JavaScript filtering and equivalent failures verified. |
| [sam/MergeSamFiles.java](./crates/core/src/picard/sam/merge_sam_files.rs) | Passed with order checks | Tied records in an unsorted merge can change which sequence survives downstream duplicate removal. |
| [sam/SamErrorMetric/CollectSamErrorMetrics.java](./crates/core/src/picard/sam/sam_error_metric/collect_sam_error_metrics.rs) | [Passed with fixed candidate order](#overlapping-read-pairs) | All 624 comparisons matched with the same candidate order. Raw Java results and quality filter risks are recorded separately. |
| [sam/SamErrorMetric/ErrorType.java](./crates/core/src/picard/sam/sam_error_metric/error_type.rs) | [Passed with fixed candidate order](#overlapping-read-pairs) | The overlapping error supplier uses the same candidate selection rule. |
| [sam/SamErrorMetric/OverlappingReadsErrorCalculator.java](./crates/core/src/picard/sam/sam_error_metric/overlapping_reads_error_calculator.rs) | [Passed with fixed candidate order](#overlapping-read-pairs) | The first eligible mate in input order determines the error category. |
| [sam/ValidateSamFile.java](./crates/core/src/picard/sam/validate_sam_file.rs) | Passed with identifier checks | All [4,800 comparisons](#reader-setup-and-decompression) passed the functional criteria. The array identifier suffix is process-specific. |
| [sam/markduplicates/MarkDuplicatesWithMateCigar.java](./crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar.rs) | Passed | Integrated eight-host Mate CIGAR checks passed. |
| [sam/markduplicates/MarkDuplicatesWithMateCigarIterator.java](./crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar_iterator.rs) | Passed | Integrated eight-host Mate CIGAR checks passed. |
| [sam/markduplicates/util/MarkQueue.java](./crates/core/src/picard/sam/markduplicates/util/mark_queue.rs) | Passed | Integrated eight-host Mate CIGAR checks passed. |
| [sam/markduplicates/util/PhysicalLocationForMateCigarSet.java](./crates/core/src/picard/sam/markduplicates/util/physical_location_for_mate_cigar_set.rs) | Passed with order checks | Membership in optical duplicate groups can differ even with matching aggregate counts. |
| [sam/markduplicates/util/ReadEndsForMateCigar.java](./crates/core/src/picard/sam/markduplicates/util/read_ends_for_mate_cigar.rs) | Passed with order checks | Membership in optical duplicate groups can differ even with matching aggregate counts. |
| [sam/util/PrimaryAlignmentKey.java](./crates/core/src/picard/sam/util/primary_alignment_key.rs) | Passed with hash qualification | [Logical key behavior and downstream reports](#primary-alignment-keys) match. Absolute hash values are process-specific. |
| [util/AdapterMarker.java](./crates/core/src/picard/util/adapter_marker.rs) | Passed with order checks | [Tied adapters](#adapter-selection) can change the XT tag. Results were checked per independent object. |
| [vcf/filter/FilterVcf.java](./crates/core/src/picard/vcf/filter/filter_vcf.rs) | Passed | JavaScript filtering and index lookups verified. See the performance regression above. |

## Native cleanup, BaitDesigner and DGESDD

This increment removes obsolete Java launcher/pin/provenance and handshake/tally
interfaces while preserving Rust compatibility libraries and repository tooling.
It adds the real native BaitDesigner entry point, all three layout strategies,
nullable primer/design-name handling, complete design/pool outputs, and UTF-16
eight-unit prefix truncation with the upstream UTF-8 replacement behavior.

The integrated RuGATK candidate14 suite completed 19 cases on each of eight
Sphere nodes: 13 successful designs and six controlled rejections per node,
with fresh official GATK4.7 comparisons. Candidate15 separately exercised nine
additional boundaries per node, including Unicode. The first w0 run retained
one raw invariant-check failure despite matching products; read-only review
corrected the checker's ambiguous-base reverse-complement rule and validated
both existing outputs. That raw record was not replaced. Different synthetic
references, targets and masks were used per node. These results apply to those
pinned builds with the older RuHTSJDK revision, not automatically to this
publication branch, which preserves current main's RuHTSJDK pin.

Five core BaitDesigner tests and one CLI test passed on the Unicode-corrected
source. Coverage does not establish every integer boundary, filesystem failure,
Unicode/locale combination or external API. Nonpositive bait sizes/offsets are
explicitly rejected instead of permitting unbounded iteration.

The square left-vector DGESDD driver now connects real DBDSDC/DLASD0 splitting,
merging, scaling and sorting above 25 columns. Two Rust tests cover analytical
Toeplitz spectra/residuals/orthogonality at 25/26/51/52/103 columns and split
blocks/zero/extreme scales. An independent 62-matrix test-only native LAPACK
comparison met the recorded residual/orthogonality diagnostics; 33 singular-value
arrays matched exactly. Complete PON tests retained actual floating-point model
differences even when public six-decimal denoising tables matched. No bitwise
identity or all-SVD-mode claim is made. ARPACK routing and PON integration live
in RuGATK and are not part of this RuPicard increment.

Publication-branch builds and tests must be recorded separately after merging
with current main. Historical acceptance is context, not a substitute for that
validation.

## Current-main publication regression

The native cleanup, BaitDesigner and square-left DGESDD implementation in
commit `835deca46424804a0ef248d6b21940cd1e325291` was rebuilt and tested with
RuHTSJDK `0df08cb63c6b368ec5c4db59843126cc2a33f71b`. The full source snapshot
was checked before and after execution. This section records fresh results
for that commit, separately from the older RuGATK candidate14/15 evidence.

- The locked offline release build for all `rupicard` binary targets passed.
  All 662 workspace library tests passed. Focused CLI, BaitDesigner and DGESDD
  runs passed 26, five and two tests respectively; those focused counts overlap
  the workspace total. Both native entry points passed the 15 smoke checks.
- Generated layout and correspondence checks passed. Formatting of the changed
  Rust files passed. Whole-repository formatting still fails on 12 files whose
  content is unchanged from parent `cd7b7b4a5b989cc4b935fffb0fe7cf56c10c5ef3`.
  The complete build gate, including clippy and all-configuration artifact
  reconciliation, is not claimed to have passed.
- BaitDesigner was compared afresh with the pinned official GATK 4.7.0.0 oracle
  on Sphere w0 through w7. Each node used its own synthetic reference and target
  intervals, with eight distinct reference hashes and eight distinct target
  hashes in each suite. The tests exercised the production `run_gatk` API through
  a thin native test driver, plus the standalone CLI smoke checks above.
- Across the eight nodes, 168 nonempty design cases, eight valid empty-design
  boundaries and 48 controlled rejection cases met their respective assertions.
  Empty designs and expected failures are separate from positive nonempty work.
  All 776 complete output-file comparisons passed: 608 were byte-identical;
  the other 168 matched after replacing only each side's own absolute output
  directory prefix. Saved file hashes and full synthetic products were checked
  again independently. Sequence, interval, strand and pool invariants passed.
- All 224 native differential invocations had clear Java-execution/JAR/JVM
  trace checks. Input and executable hashes remained unchanged. ELF inspection
  of all three release executables and the test driver found system libraries
  only in NEEDED, no Java libraries, and no RPATH or RUNPATH.

The native `rupicard` executable SHA-256 is
`f8dcbf8acf5fb07ab656cf729eeb05a933a113eaaf1bede20f05e04176529e55`.
The Bait test driver SHA-256 is
`d8ae26c6a9084d99d6ad78016bf26f35ebd3ebee951df7efbca15290aed9028a`.
The isolated Java oracle JAR SHA-256 is
`882e180707e0e6887885853fc486fa54098620fe9a80bdcdaaa655c7e3861365`;
that oracle is not a production dependency.

Java-free does not mean Rust-only. The preserved upstream dependency graph
includes `libdeflate-sys` 1.27.1 and `ring` 0.17.14, built with `cc` 1.14.0.
Their static native archives contribute 20 and 114 matching global symbols,
respectively, to the production executable. These C/assembly dependencies were
not introduced by this increment. Dynamic-library inspection alone would not
have revealed them.

These are bounded regression results, not complete Picard or RuGATK functional
acceptance. At that publication, the separately reproduced ReorderSam dictionary
rejection status difference was still open in
[issue #4](https://github.com/BioCode-Commons/RuPicard/issues/4). The follow-up
correction and its separate validation are recorded below.


## ReorderSam dictionary rejection status

The follow-up correction for [issue #4](https://github.com/BioCode-Commons/RuPicard/issues/4)
restores Picard's handled nonzero return for an absent extracted dictionary,
missing target contig or disallowed contig-length mismatch. The GATK adapter
therefore returns exit 4 for these cases, while unrelated reader/parser/file
exceptions retain exit 3. The existing public `doWork -> NativeResult<()>`
contract and diagnostic errors remain available; the native CLI uses the new
`doWorkWithStatus` method. A private typed rejection distinguishes these cases
without global message matching or a Java dependency.

The final formatted source preserves RuHTSJDK
`0df08cb63c6b368ec5c4db59843126cc2a33f71b`. Its focused library/API regression,
all 26 CLI library tests, changed-file formatting, generated layout and locked
offline release binary build passed. Fresh current-pin runtime validation used
ten synthetic cases across four actual product entry points: original GATK,
original Picard, native `run_gatk`, and the standalone `rupicard` executable.
All 40 invocations met their expected outcomes; the four positive cases had
complete canonical output and independent record checks. Both native entry
points had clear Java/JAR/JVM trace checks, and source hashes stayed unchanged.
The tested standalone executable SHA-256 is
`350447f7243bd70d2af7b79594cdfa8baf4bb5247b624fbd3e776a5dbc69c5a2`.

The same compatible correction was also integrated into RuGATK candidate16,
SHA-256 `7786031075bc36ee07ddd77c2630d55e1a7fb1d3bb63a657b2eca4b05b36812d`,
which retains its separately pinned older dependency revision. A fresh
ten-case batch on each of eight Sphere nodes passed 32 nonempty transformations
and 48 expected rejections. All 32 positive BAM artifacts were byte-identical
to the official outputs. Each successful transformation conserved 400 records,
including the explicitly permitted missing-contig case that correctly unmapped
them. The nodes used eight distinct, nonoverlapping 400-record slices from one
cohort, with controlled dictionary derivatives; these are not eight independent
cohorts. All 80 native traces were Java-free and all input hashes stayed unchanged.
The original candidate15 exit-status failures remain separate evidence.

These checks close the reported dictionary-rejection defect. They do not
establish complete ReorderSam acceptance for every format, multi-contig
sorting arrangement or failure mode, and do not complete the full RuGATK goal.
