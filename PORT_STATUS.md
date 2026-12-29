# Rust port verification status

This snapshot targets the production sources of Picard 3.5.0 at
`a53d7ebd`. All 497 source files have Rust mappings, covering 3,790
declarations.

Of the 497 mapped files, 476 have passed individual differential checks and
one is closed by argument. The remaining 20 are under review. We reopened CheckIlluminaDirectory
after testing how changes to shared default values affect later callers.
Individual results do not cover every combination of commands.

All 121 commands have an entry point. Some have known limitations.
RuHTSJDK is pinned to `d9abc269bdf15b56344f84e72a1a748fb6935f94`.
The RunInfo.xml reader uses roxmltree 0.21.3.

## Differences of the command line that remain

Both of Barclay's parsers are ported, and `layout/args-definitions.tsv` holds the
arguments of every command as the Picard jar declares them. Usage, messages, exit
status and the recorded command line are compared with Picard up to the start of
the command. These differences are deliberate:

- **The line "Executing as".** It names RuPicard and its version in the place of
  the Java virtual machine, and `libdeflate` as the deflater and inflater. It is
  printed also if the host name has no address, because RuPicard does not ask.
- **`Runtime.totalMemory()`.** The value is the heap that a JVM started in the same
  place could use (see "Memory" in docs/KNOWN-CONDITIONS.md).
- **Intel's library.** The line about loading it, and the warning if it cannot be
  unpacked, do not appear. USE_JDK_DEFLATER has
  no effect. USE_JDK_INFLATER chooses which damaged BGZF blocks are accepted.
- **Stack frames.** An uncaught exception prints its class, message and causes.
- **A null VERBOSITY.** Picard fails when the command logs its first message, and
  completes a command that logs nothing (39 of 120 in one successful case each).
  RuPicard fails with the same exception when the command starts.
- **A null VALIDATION_STRINGENCY.** HTSJDK rejects it when it reads a SAM header.
  RuPicard rejects it when a command starts that reads one, and at Picard's place in
  the commands that log something before. MergeVcfs with a
  dictionary file completes, and the fingerprint commands name the null itself
  where Picard says "Failed to fingerprint".
- **Remote paths.** ViewSam, MarkDuplicates, MarkDuplicatesWithMateCigar,
  SimpleMarkDuplicatesWithMateCigar and UmiAwareMarkDuplicatesWithMateCigar read a SAM
  or BAM input from an http URL, as in Picard. All other files are local: a path with
  another scheme than `file` gets the error that Picard gives for an unknown scheme.
  Most commands take such a REFERENCE_SEQUENCE for the name of a file, as in Picard.
- **A null and a missing file together.** RuPicard names the null, which it finds when
  the command starts. Picard names what the command touches first. The exit status
  is the same.
- **Causes from the system.** Where Java names the path again ("NoSuchFileException:
  x"), RuPicard may say `java.io.IOException` with the reason only. No case of the tests shows
  this any more. The readers of `.pos` and `.barcode.txt` files give no cause.
- **An empty name** of an output, or of an input of GatherBamFiles, fails in both. Java takes it
  for the working directory, and RuPicard says that there is no such file.
- **A compressed output on a full device.** RuPicard writes the blocks in other steps than
  Java, so that the write can fail in another call. IntervalListToBed then names
  RuntimeIOException once and Picard twice. Class, exit status and size of the file are the same.

The commands print the log messages of Picard. docs/KNOWN-CONDITIONS.md names, both under
"Log lines", the lines of its libraries that are missing and the values that differ.

## Script filters

FilterVcf and FilterSamReads run a JavaScript filter with the engine of
RuHTSJDK. Picard uses Nashorn and Java objects. docs/SCRIPTS.md of RuHTSJDK
describes what a script can use and lists the differences.

**The rule.** A script that works in Picard gives the same result, or it ends
with exit status 1 and a message that names the reason. The exceptions are
below.

**Covered.** The language of Nashorn, which is ECMAScript 5.1 with a few
additions. A script with later syntax is an error in both. The result is the
value of the last expression statement that ran, also inside of `if`, loops,
`switch`, `try` and `finally`. A script can call every public instance method
of the objects it reaches from `variant`, `record` and `header`, except those
listed in SCRIPTS.md, and the setters of the record in FilterSamReads. `print`,
`for each`, Java streams, collections and the methods of `java.lang.String`
work as well.

**Refused before any output.** A script that uses `Java.type`, `Packages` or
another way to Java classes, that calls a method listed as unavailable, or that
assigns to an element of an array of a genotype or an allele. The syntax tree
decides, so names of the script itself, keys, labels and code behind a constant
condition don't count. Two limits come from the engine: jumps to different
places out of two `finally` blocks inside of each other, and more than about
3,000 parentheses or 30,000 operators in one expression. Deep scripts below that
limit run on a thread with a larger stack. Picard overflows its stack earlier.

**Ends the script when it gets there.** What the source doesn't show, such as
`this["Ja" + "va"]`, reflection beyond the class name, a change of the lists and
arrays of a variant, a change of a read that the script kept from an earlier
call, and some operands made with `&&` or `||`. Nashorn converts the parts of
such an operand to numbers in some places and not in others. The rules are the
same here. Where the source doesn't show which one applies, both results are
calculated, and the script ends only if they differ. The usual
`(variant.getAttribute("FS") || 0) < 60` gives the same result either way. The
script can't catch these errors. FilterVcf then leaves the records
written so far, as Picard does after a script error. FilterSamReads deletes its
output.

**Different without an error.** These are the exceptions. An Integer and a
Double with the same value are equal, so `list.contains(i)` finds a counter that
Nashorn doesn't find. A `java.lang.Long` is a number for `typeof` and `===`. The
other rows of SCRIPTS.md concern the text and identity of objects without a text
of their own, error messages, and rare forms of regular expressions and numbers.

**Compared with Picard 3.5.0.** The outputs, what `print` wrote and the exit
statuses of 294 runs with 98 scripts were compared, on small files with real and
hand-made records. 287 matched. Three runs used `Java.type` and two used
reflection. In the other two, `typeof` told a Long from a number. The same holds
for 115 of 130 further runs. Of the others, eight scripts are refused or
stopped, five print or compare something that SCRIPTS.md explains, one goes
beyond the depth of recursion in Java, and one has another index of a compressed
file.

Of 1,236 command lines with a sample of the scripts described next, 1,205
matched. Of the others, RuPicard refused eleven and stopped eight with an error
that SCRIPTS.md describes, Picard failed on seven, five of them with an overflow
of its stack, and five printed or wrote something else for a reason in
SCRIPTS.md.

Local times of `Date` were compared in 22 time zones, with 8,000 random dates in
each, most of them within three hours of a change of the clocks. All were equal.

Random scripts found most of what lists had missed. With a seed that had not
been used before, 141,103 scripts ran on both sides:

| Scripts | Number | Same | Error only here | Error only in Picard | Errors in both, other output before | Different without an error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Conditions of usual filters, over values such as `0`, `0.000`, `.` and lists | 20,920 | 20,801 | 0 | 0 | 0 | 119 |
| Hand-made scripts, long chains and deep nestings | 6,015 | 5,869 | 40 | 97 | 1 | 8 |
| Every kind of statement, and the result of a script | 33,168 | 33,076 | 6 | 83 | 0 | 3 |
| Exceptions and jumps through `finally` | 18,000 | 16,744 | 1,193 | 2 | 13 | 48 |
| Random expressions and operands | 37,000 | 33,833 | 3,077 | 17 | 3 | 70 |
| Members of the objects | 10,000 | 9,813 | 2 | 0 | 0 | 185 |
| Changes of a read or a variant | 16,000 | 15,866 | 68 | 16 | 13 | 37 |
| All | 141,103 | 136,002 | 4,386 | 215 | 30 | 470 |

"Same" includes scripts that end with an error on both sides. Error messages were
not compared. No usual condition ended with an error only here. Of the 3,077
random expressions and operands that did, all but 24 concern `&&` and `||`, which
the generator put into almost every operand. All 1,193 errors in the row
above are refused jumps.

Of the 470 differences without an error, 48 are faults of Nashorn in nested
`finally` blocks and one method that got too large for it. node gives the same as
RuPicard there. 28 come from rare operands beside `||`, two from products of more
than 32 bits, and three from the result after an exception inside of nested `try`
statements. Most others are the type `java.lang.Long`, the text or hash code of an
object, and the value `1e400`. SCRIPTS.md lists the reasons.

14,459 of the scripts without optional spaces, and 7,703 with comments and other
line ends between the words, gave no further difference except one: Nashorn
rejects a comment between a label and its colon.

The coverage runs called 1,636 expressions for real and hand-made records. Of
3,199,666 values, 98.9% were equal. The others come from 25 expressions, most of
them with an error on both sides. The order of `getSAMFlags()` is one of them. It
changes between two runs of Picard.

The table gives the median of three runs, or of five in the rows with a star, in
seconds on four physical cores of one host, for a VCF with 272,549 sites, one
with 1,424,043 records of three samples, and a BAM file with 576,085 reads. All
outputs were identical. "Before" is the state without the rules above. RuPicard
used up to 46 MiB of memory and Picard up to 1.4 GiB.

| Input and script | Before | RuPicard | Picard |
| --- | ---: | ---: | ---: |
| Sites, start position * | 1.43 | 1.46 | 4.00 |
| Sites, type and INFO fields | 1.74 | 1.72 | 4.08 |
| Three samples, no script | 4.65 | 4.60 | 8.01 |
| Three samples, start position | 6.78 | 6.77 | 8.61 |
| Three samples, loop over genotypes * | 9.00 | 9.21 | 8.84 |
| Three samples, the same with all five thresholds * | 8.99 | 9.32 | 9.04 |
| BAM, flag and mapping quality * | 1.12 | 1.14 | 4.36 |
| BAM, CIGAR loop and NM * | 2.13 | 2.18 | 4.25 |
| BAM, loop over the qualities | 7.00 | 6.99 | 4.52 |
| Three samples, many objects and texts (one run) | 37.3 | 29.6 | 9.9 |
| BAM, many objects and texts (one run) | 23.9 | 20.5 | 4.6 |

The rows with a star take 2 to 4% longer than before. The cause isn't known.
Loops that run many instructions for each record stay slower than Picard,
because the engine interprets the script and Nashorn compiles it.

## Deliberate differences

- **Input equal to output.** If OUTPUT is also an input that Picard still has
  to read when it opens OUTPUT, the command stops with "Input and output cannot
  be the same file." and exit status 1, and the file stays intact, also through
  a link. Picard 3.5.0 empties the file first. Most commands then fail with exit
  status 1, some end with exit status 0 and a wrong file. Where Picard has read
  the input before, RuPicard replaces it too, mostly with a warning. The
  commands are listed in [KNOWN-CONDITIONS](docs/KNOWN-CONDITIONS.md#input-and-output-are-the-same-file).
- **Heap size.** Picard derives buffer sizes from `Runtime.maxMemory()`.
  RuPicard uses the value that Java 17 would report for the same process, or for
  `-Xmx` with the value of `RUPICARD_MAX_HEAP`. The value appears as
  `MAX_RECORDS_IN_RAM` in the metrics of EstimateLibraryComplexity.
  MarkDuplicates, EstimateLibraryComplexity and the sequence dictionary check
  hold less than that in memory, see
  [docs/EQUIVALENCES.md](docs/EQUIVALENCES.md#eqp-run-length-run-length). It was equal in 33
  surroundings: heap sizes from 98 MiB to 33 GiB, control groups from 1 to 121
  GiB, one to four processors and a limited address space. Control groups of
  version 1, collectors chosen with `-XX` options and `JAVA_TOOL_OPTIONS` are
  not taken into account.
- **CONTEXT_SIZE.** CollectOxoGMetrics and CollectSequencingArtifactMetrics create
  all contexts of this size, four times as many with each further base, and Picard
  ends with `OutOfMemoryError` where the heap is too small. RuPicard gives the same
  error before it starts, from the memory that Picard needed per context in
  measurements (3 to 5 bases, one and three libraries). The limit is about 4% below
  the measured one: with a heap in this band RuPicard succeeds where Picard fails.
  RuPicard itself takes up to 1.7 times the smallest heap of Picard there.

## Identity hashes

Some results of Picard follow `System.identityHashCode`, which a JVM draws at
random. Rust cannot reproduce a given JVM. A JVM started with
`-XX:+UnlockExperimentalVMOptions -XX:hashCode=2` gives every object the same
identity hash and is a repeatable reference for these cases.
[docs/KNOWN-CONDITIONS.md](docs/KNOWN-CONDITIONS.md) lists all places in the source.

- **CollectSamErrorMetrics.** For a base with several eligible mates, Picard
  takes the first in a `HashSet` of records with identity hashes. Rust takes the
  first in input order. On input with two eligible mates, `hashCode=2` and Rust
  agree in all files, while three runs of a default JVM agree with each other
  but not with Rust (7 files). On real data without such bases all three agree.
  `hashCode=2` follows the input order only up to 10 records of one name at a
  locus. With 11 to 15 it chose another mate than the first, and so differed from Rust.
- **MergeSamFiles, unsorted.** `MergingSamRecordIterator` compares the readers
  by identity hash, so the interleaving is arbitrary. RuPicard gives the order of
  `hashCode=2`, except with INTERVALS and 11 or more inputs, see
  [docs/KNOWN-CONDITIONS.md](docs/KNOWN-CONDITIONS.md#order-of-merged-records).
- **PrimaryAlignmentKey.** The hash contains the identity hash of an enum. It
  cannot be observed: the keys are used only in `LinkedHashMap`s of
  SamComparison, which iterate in insertion order and compare keys by value.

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

## Files with a remark

The files that are not listed have passed their checks without one.

| Picard source | Status | Verification notes |
| --- | --- | --- |
| [analysis/CollectMultipleMetrics.java](./crates/core/src/picard/analysis/collect_multiple_metrics.rs) | Passed with order checks | The nested parser now retains the selected mode across successive commands. See the accumulation levels and RNA tests above. |
| [analysis/CollectRnaSeqMetrics.java](./crates/core/src/picard/analysis/collect_rna_seq_metrics.rs) | Passed with order checks | Transcripts with the same name and bounds share their coverage across genes, as in Picard. The metrics are the same in eight hash modes of the JVM, also with 16 transcripts that have one hash code. |
| [analysis/directed/RnaSeqMetricsCollector.java](./crates/core/src/picard/analysis/directed/rna_seq_metrics_collector.rs) | Passed with order checks | Transcripts with the same name and bounds share their coverage across genes, as in Picard. The metrics are the same in eight hash modes of the JVM, also with 16 transcripts that have one hash code. |
| [analysis/replicates/CollectIndependentReplicateMetrics.java](./crates/core/src/picard/analysis/replicates/collect_independent_replicate_metrics.rs) | Passed | 146 cases agree in the merged program (25 December 2026). |
| [annotation/GeneAnnotationReader.java](./crates/core/src/picard/annotation/gene_annotation_reader.rs) | Passed with order checks | Transcripts with the same name and bounds share their coverage across genes, as in Picard. The metrics are the same in eight hash modes of the JVM, also with 16 transcripts that have one hash code. |
| [annotation/RefFlatReader.java](./crates/core/src/picard/annotation/ref_flat_reader.rs) | Passed with order checks | Transcripts with the same name and bounds share their coverage across genes, as in Picard. The metrics are the same in eight hash modes of the JVM, also with 16 transcripts that have one hash code. |
| [cmdline/CommandLineProgram.java](./crates/core/src/picard/cmdline/command_line_program.rs) | Compared | See "Differences of the command line that remain". |
| [fingerprint/CalculateFingerprintMetrics.java](./crates/core/src/picard/fingerprint/calculate_fingerprint_metrics.rs) | Passed | 146 cases agree in the merged program (25 December 2026). |
| [fingerprint/CheckFingerprint.java](./crates/core/src/picard/fingerprint/check_fingerprint.rs) | Passed | 180 cases agree in the merged program (25 December 2026). |
| [fingerprint/ClusterCrosscheckMetrics.java](./crates/core/src/picard/fingerprint/cluster_crosscheck_metrics.rs) | Passed | 99 cases agree in the merged program (25 December 2026). |
| [fingerprint/CrosscheckFingerprints.java](./crates/core/src/picard/fingerprint/crosscheck_fingerprints.rs) | Passed with order checks | Concurrent traversal can permute matrix rows and columns. Compare identifiers and all keyed values. |
| [fingerprint/CrosscheckReadGroupFingerprints.java](./crates/core/src/picard/fingerprint/crosscheck_read_group_fingerprints.rs) | Passed with order checks | Concurrent traversal can permute matrix rows and columns. Compare identifiers and all keyed values. |
| [fingerprint/ExtractFingerprint.java](./crates/core/src/picard/fingerprint/extract_fingerprint.rs) | Passed | 140 cases agree in the merged program (25 December 2026). |
| [fingerprint/FingerprintChecker.java](./crates/core/src/picard/fingerprint/fingerprint_checker.rs) | Under review | Check floating-point accumulation beyond the last digit, group ordering and early score reads. |
| [fingerprint/IdentifyContaminant.java](./crates/core/src/picard/fingerprint/identify_contaminant.rs) | Passed | 129 cases agree in the merged program (25 December 2026). |
| [illumina/BarcodeExtractor.java](./crates/core/src/picard/illumina/barcode_extractor.rs) | Under review | If eight or more barcodes have one hash code, the barcode of a tied read (MIN_MISMATCH_DELTA 0) changes with the options of the JVM and can differ in RuPicard. With fewer it is the same. |
| [illumina/BasecallsConverter.java](./crates/core/src/picard/illumina/basecalls_converter.rs) | Under review | Direct comparisons passed. Parser behavior and barcode ties remain open. |
| [illumina/BasecallsConverterBuilder.java](./crates/core/src/picard/illumina/basecalls_converter_builder.rs) | Under review | Tiles and writers use NUM_PROCESSORS threads. The output is that of one thread, also where the adapter choice of stock depends on timing. |
| [illumina/CheckIlluminaDirectory.java](./crates/core/src/picard/illumina/check_illumina_directory.rs) | Under review | Changes to shared default data types are not visible to all later callers. |
| [illumina/ClusterDataToSamConverter.java](./crates/core/src/picard/illumina/cluster_data_to_sam_converter.rs) | Under review | CLI comparisons passed. Records take the arrays of the cluster without a copy. |
| [illumina/CollectIlluminaBasecallingMetrics.java](./crates/core/src/picard/illumina/collect_illumina_basecalling_metrics.rs) | Under review | Malformed tile data can change the first parser error or shift a record between tiles. |
| [illumina/CollectIlluminaLaneMetrics.java](./crates/core/src/picard/illumina/collect_illumina_lane_metrics.rs) | Passed | CLI and direct tests passed, including mixed metric classes. |
| [illumina/ExtractBarcodesProgram.java](./crates/core/src/picard/illumina/extract_barcodes_program.rs) | Under review | If eight or more barcodes have one hash code, the barcode of a tied read (MIN_MISMATCH_DELTA 0) changes with the options of the JVM and can differ in RuPicard. With fewer it is the same. |
| [illumina/ExtractIlluminaBarcodes.java](./crates/core/src/picard/illumina/extract_illumina_barcodes.rs) | Under review | Stock never exits when a later lane is missing. Rust writes the tiles of the earlier lanes, reports the error and exits. |
| [illumina/IlluminaBasecallsToFastq.java](./crates/core/src/picard/illumina/illumina_basecalls_to_fastq.rs) | Under review | The production entry point agrees on Picard's test data and on changed and damaged run folders with 1, 4 and 8 processors. |
| [illumina/IlluminaBasecallsToSam.java](./crates/core/src/picard/illumina/illumina_basecalls_to_sam.rs) | Under review | The production entry point agrees on Picard's test data and on changed and damaged run folders with 1, 4 and 8 processors. |
| [illumina/MarkIlluminaAdapters.java](./crates/core/src/picard/illumina/mark_illumina_adapters.rs) | Passed | 266 cases agree in the merged program (25 December 2026), except where OUTPUT is the input. See the deliberate differences. |
| [illumina/SortedBasecallsConverter.java](./crates/core/src/picard/illumina/sorted_basecalls_converter.rs) | Under review | Tiles and writers use NUM_PROCESSORS threads. The output is that of one thread, also where the adapter choice of stock depends on timing. |
| [illumina/UnsortedBasecallsConverter.java](./crates/core/src/picard/illumina/unsorted_basecalls_converter.rs) | Under review | Tiles and writers use NUM_PROCESSORS threads. The output is that of one thread, also where the adapter choice of stock depends on timing. |
| [illumina/parser/IlluminaDataProviderFactory.java](./crates/core/src/picard/illumina/parser/illumina_data_provider_factory.rs) | Under review | Malformed tile data can change the first parser error or shift a record between tiles. |
| [illumina/parser/TileMetricsUtil.java](./crates/core/src/picard/illumina/parser/tile_metrics_util.rs) | Under review | The public tile sequence can vary. Compare by tile and check numeric rounding and NaN values separately. |
| [illumina/quality/CollectHiSeqXPfFailMetrics.java](./crates/core/src/picard/illumina/quality/collect_hi_seq_x_pf_fail_metrics.rs) | Under review | Seeded sampling agrees. Errors on damaged input still need verification. |
| [sam/FilterSamReads.java](./crates/core/src/picard/sam/filter_sam_reads.rs) | Passed, scripts with limits | Scripts that need Java classes are refused. See the section on script filters. |
| [sam/MergeSamFiles.java](./crates/core/src/picard/sam/merge_sam_files.rs) | Passed with order checks | Tied records in an unsorted merge follow identity hashes in Java. This can change which sequence survives downstream duplicate removal. |
| [sam/SamErrorMetric/CollectSamErrorMetrics.java](./crates/core/src/picard/sam/sam_error_metric/collect_sam_error_metrics.rs) | Under review | In 264 of 624 comparisons the complete Rust result was absent from the observed Java outcomes. The choice among several mates follows identity hashes in Java. Repeat these cases against `-XX:hashCode=2`, see above. |
| [sam/SamErrorMetric/ErrorType.java](./crates/core/src/picard/sam/sam_error_metric/error_type.rs) | Under review | The choice among multiple eligible mates can change overlap error counts. See the identity hashes above. |
| [sam/SamErrorMetric/OverlappingReadsErrorCalculator.java](./crates/core/src/picard/sam/sam_error_metric/overlapping_reads_error_calculator.rs) | Under review | The choice among multiple eligible mates can change overlap error counts. See the identity hashes above. |
| [sam/ValidateSamFile.java](./crates/core/src/picard/sam/validate_sam_file.rs) | Under review | Malformed compressed input can lead to partial reports or a different exit status. Verbose array identifiers also differ. |
| [sam/markduplicates/MarkDuplicatesWithMateCigar.java](./crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar.rs) | Passed | Integrated eight-host Mate CIGAR checks passed. |
| [sam/markduplicates/MarkDuplicatesWithMateCigarIterator.java](./crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar_iterator.rs) | Passed | Integrated eight-host Mate CIGAR checks passed. |
| [sam/markduplicates/util/MarkQueue.java](./crates/core/src/picard/sam/markduplicates/util/mark_queue.rs) | Passed | Integrated eight-host Mate CIGAR checks passed. |
| [sam/markduplicates/util/PhysicalLocationForMateCigarSet.java](./crates/core/src/picard/sam/markduplicates/util/physical_location_for_mate_cigar_set.rs) | Passed with order checks | Membership in optical duplicate groups can differ even with matching aggregate counts. |
| [sam/markduplicates/util/ReadEndsForMateCigar.java](./crates/core/src/picard/sam/markduplicates/util/read_ends_for_mate_cigar.rs) | Passed with order checks | Membership in optical duplicate groups can differ even with matching aggregate counts. |
| [sam/util/PrimaryAlignmentKey.java](./crates/core/src/picard/sam/util/primary_alignment_key.rs) | Closed by argument | The enum identity hash is specific to a JVM instance, but no result depends on it. See above. |
| [util/AdapterMarker.java](./crates/core/src/picard/util/adapter_marker.rs) | Passed with order checks | Of adapter pairs that are seen equally often, the hash codes decide which is kept. The XT tags are the same in six hash modes of the JVM. |
| [vcf/filter/FilterVcf.java](./crates/core/src/picard/vcf/filter/filter_vcf.rs) | Passed, scripts with limits | Index lookups verified. Scripts that need Java classes are refused. See the section on script filters. |
