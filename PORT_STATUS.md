# Rust port verification status

This snapshot targets the production sources of Picard 3.5.0 at
`a53d7ebd`. Of 497 source files, 496 have Rust mappings covering 3,768
declarations. The [22 unmapped declarations](#unmapped-declarations)
all belong to BaitDesigner.

Of the 496 mapped files, 476 have passed individual differential checks.
The remaining 20 are under review. Individual results do not cover every
combination of commands.

CheckIlluminaDirectory now rebinds empty DATA_TYPES fields to the shared
defaults used by BasecallsConverter. Existing Rust callers can use
BTreeSet::new().into() to construct a private set. Retain the returned
handle to see later updates. A borrowed slice is an immutable snapshot.

The two basecalls export commands and BaitDesigner have no standalone
entry point. Some other commands are available with known limitations.
RuHTSJDK is pinned to `49911bb54575f5186f772c07c253d545dfbe299d`.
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
The Rust display uses an array content hash. No JVM hash is injected.

## Barcode lane and output validation

ExtractBarcodesProgram.LANE now uses `Option<Vec<i32>>`. Rust callers can
use `None` for an unset field, `Some(Vec::new())` for an explicit empty
list, and `Some(vec![1])` for one lane. Command-line syntax is unchanged.
Output preflight retains the original error type. All 1,080 completed
comparisons matched the error and output criteria. This excludes 24
historical runs without a completed Java result.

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

When Java varies across runs, we check two things. The implementations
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
| [fingerprint/FingerprintChecker.java](./crates/core/src/picard/fingerprint/fingerprint_checker.rs) | Under review | Check floating-point accumulation beyond the last digit, group ordering and early score reads. |
| [fingerprint/IdentifyContaminant.java](./crates/core/src/picard/fingerprint/identify_contaminant.rs) | Passed separately | Repeat the checks in the integrated build. |
| [illumina/BarcodeExtractor.java](./crates/core/src/picard/illumina/barcode_extractor.rs) | Under review | Tied, colliding barcode keys can change assignments with permissive matching settings. |
| [illumina/BasecallsConverter.java](./crates/core/src/picard/illumina/basecalls_converter.rs) | Under review | Direct comparisons passed. Parser behavior and barcode ties remain open. |
| [illumina/BasecallsConverterBuilder.java](./crates/core/src/picard/illumina/basecalls_converter_builder.rs) | Under review | Callbacks can run on a different thread than in Java even when record output matches. |
| [illumina/CheckIlluminaDirectory.java](./crates/core/src/picard/illumina/check_illumina_directory.rs) | Passed | 744 comparisons across eight hosts covered shared defaults, retained references, command reuse, and both CLI forms. |
| [illumina/ClusterDataToSamConverter.java](./crates/core/src/picard/illumina/cluster_data_to_sam_converter.rs) | Under review | The converter still copies the caller’s arrays. [RuHTSJDK #53](https://github.com/BioCode-Commons/RuHTSJDK/issues/53) added a shared buffer API after the pinned revision. |
| [illumina/CollectIlluminaBasecallingMetrics.java](./crates/core/src/picard/illumina/collect_illumina_basecalling_metrics.rs) | Under review | Malformed tile data can change the first parser error or shift a record between tiles. |
| [illumina/CollectIlluminaLaneMetrics.java](./crates/core/src/picard/illumina/collect_illumina_lane_metrics.rs) | Passed | CLI and direct tests passed, including mixed metric classes. |
| [illumina/ExtractBarcodesProgram.java](./crates/core/src/picard/illumina/extract_barcodes_program.rs) | Under review | Tied, colliding barcode keys can change assignments with permissive matching settings. |
| [illumina/ExtractIlluminaBarcodes.java](./crates/core/src/picard/illumina/extract_illumina_barcodes.rs) | Under review | Typed output checks and absent lane lists now match. Missing second-lane runs without a Java result remain open. |
| [illumina/IlluminaBasecallsToFastq.java](./crates/core/src/picard/illumina/illumina_basecalls_to_fastq.rs) | Under review | An isolated CLI passed 2,280 comparisons. The ram-4 case and the production entry point remain open. |
| [illumina/IlluminaBasecallsToSam.java](./crates/core/src/picard/illumina/illumina_basecalls_to_sam.rs) | Under review | An isolated CLI passed 1,032 comparisons. Mutable buffers, callback threads and the production entry point remain open. |
| [illumina/MarkIlluminaAdapters.java](./crates/core/src/picard/illumina/mark_illumina_adapters.rs) | Passed separately | Repeat the checks in the integrated build. |
| [illumina/SortedBasecallsConverter.java](./crates/core/src/picard/illumina/sorted_basecalls_converter.rs) | Under review | Callbacks can run on a different thread than in Java even when record output matches. |
| [illumina/UnsortedBasecallsConverter.java](./crates/core/src/picard/illumina/unsorted_basecalls_converter.rs) | Under review | Callbacks can run on a different thread than in Java even when record output matches. |
| [illumina/parser/IlluminaDataProviderFactory.java](./crates/core/src/picard/illumina/parser/illumina_data_provider_factory.rs) | Under review | Malformed tile data can change the first parser error or shift a record between tiles. |
| [illumina/parser/TileMetricsUtil.java](./crates/core/src/picard/illumina/parser/tile_metrics_util.rs) | Under review | The public tile sequence can vary. Compare by tile and check numeric rounding and NaN values separately. |
| [illumina/quality/CollectHiSeqXPfFailMetrics.java](./crates/core/src/picard/illumina/quality/collect_hi_seq_x_pf_fail_metrics.rs) | Under review | Seeded sampling agrees. Errors on damaged input still need verification. |
| [sam/FilterSamReads.java](./crates/core/src/picard/sam/filter_sam_reads.rs) | Passed | JavaScript filtering and equivalent failures verified. |
| [sam/MergeSamFiles.java](./crates/core/src/picard/sam/merge_sam_files.rs) | Passed with order checks | Tied records in an unsorted merge can change which sequence survives downstream duplicate removal. |
| [sam/SamErrorMetric/CollectSamErrorMetrics.java](./crates/core/src/picard/sam/sam_error_metric/collect_sam_error_metrics.rs) | Under review | In 264 of 624 comparisons the complete Rust result was absent from the observed Java outcomes. Pair selection can change counts and quality scores. |
| [sam/SamErrorMetric/ErrorType.java](./crates/core/src/picard/sam/sam_error_metric/error_type.rs) | Under review | The choice among multiple eligible mates can change overlap error counts. |
| [sam/SamErrorMetric/OverlappingReadsErrorCalculator.java](./crates/core/src/picard/sam/sam_error_metric/overlapping_reads_error_calculator.rs) | Under review | The choice among multiple eligible mates can change overlap error counts. |
| [sam/ValidateSamFile.java](./crates/core/src/picard/sam/validate_sam_file.rs) | Under review | [Reader and block checks](#reader-setup-and-decompression) passed. Verbose array identifiers differ across processes. |
| [sam/markduplicates/MarkDuplicatesWithMateCigar.java](./crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar.rs) | Passed | Integrated eight-host Mate CIGAR checks passed. |
| [sam/markduplicates/MarkDuplicatesWithMateCigarIterator.java](./crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar_iterator.rs) | Passed | Integrated eight-host Mate CIGAR checks passed. |
| [sam/markduplicates/util/MarkQueue.java](./crates/core/src/picard/sam/markduplicates/util/mark_queue.rs) | Passed | Integrated eight-host Mate CIGAR checks passed. |
| [sam/markduplicates/util/PhysicalLocationForMateCigarSet.java](./crates/core/src/picard/sam/markduplicates/util/physical_location_for_mate_cigar_set.rs) | Passed with order checks | Membership in optical duplicate groups can differ even with matching aggregate counts. |
| [sam/markduplicates/util/ReadEndsForMateCigar.java](./crates/core/src/picard/sam/markduplicates/util/read_ends_for_mate_cigar.rs) | Passed with order checks | Membership in optical duplicate groups can differ even with matching aggregate counts. |
| [sam/util/PrimaryAlignmentKey.java](./crates/core/src/picard/sam/util/primary_alignment_key.rs) | Passed with hash qualification | [Logical key behavior and downstream reports](#primary-alignment-keys) match. Absolute hash values are process-specific. |
| [util/AdapterMarker.java](./crates/core/src/picard/util/adapter_marker.rs) | Under review | Equal counts and colliding adapter keys can change the XT clipping tag. |
| [vcf/filter/FilterVcf.java](./crates/core/src/picard/vcf/filter/filter_vcf.rs) | Passed | JavaScript filtering and index lookups verified. See the performance regression above. |
