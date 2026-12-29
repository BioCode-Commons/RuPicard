# Known conditions

Situations in which the result of Picard 3.5.0 is not fixed by the input and
the arguments alone, or in which a comparison needs a particular setup. They
come from an audit of Picard's sources and from runs of unmodified Picard, and
are a guide for testing and for judging a difference.
[PORT_STATUS.md](../PORT_STATUS.md) says what has been compared, and with which
result.

A difference in one of these situations is not automatically acceptable. Show
with repeated runs of unmodified Picard that its result varies, and that the
Rust result is one of those it produces.

## Order taken from identity hashes

In these places Picard goes through a hash map or set whose keys have no hash code
that follows from their content. The order then depends on the JVM: on its options, on
the command line, and in some places on the run. RuPicard always uses the same order,
usually that in which the entries were added.

| Command | When | What can change | Picard source |
| --- | --- | --- | --- |
| MergeSamFiles, FixMateInformation, all MarkDuplicates commands | More than one INPUT and a merge order of unsorted, unknown or none | Order of the inputs' records. See [below](#order-of-merged-records) | HTSJDK `MergingSamRecordIterator` |
| MergeSamFiles | INTERVALS is given | Order of the inputs, therefore of records that compare equal, and with a merge order of unsorted of all records. See [below](#order-of-merged-records) | `sam/MergeSamFiles.java` |
| CalculateFingerprintMetrics, CrosscheckFingerprints, CrosscheckReadGroupFingerprints | Distinct fingerprint IDs with equal hash codes share a crowded bucket. Seen with colliding sample and library names from 11 read groups onward | Order of metrics rows and of matrix rows and columns. When read groups from several samples share a platform unit, the first sample supplies SAMPLE_ALIAS in CalculateFingerprintMetrics with CALCULATE_BY=READGROUP. RuPicard places the incoming ID before a tie, including when a bucket splits, as observed with `-XX:hashCode=2` | `fingerprint/FingerprintChecker.java`, `fingerprint/Fingerprint.java`, `fingerprint/CrosscheckFingerprints.java` |
| CalculateFingerprintMetrics, CrosscheckFingerprints, CrosscheckReadGroupFingerprints, ExtractFingerprint, IdentifyContaminant | Several fingerprints of one sample or library are merged | Order of summation, therefore the last bits of log-likelihoods, and RESULT if the LOD is about 0. If one sample comes from both reads and genotypes, the order also decides whether Picard stops because it cannot merge the two kinds. If one of them has a PL for a haplotype and another only a genotype, Picard stops in either order, and the order decides which of two messages it prints. Whole LODs, RESULT and the exit status can change if the haplotype map [repeats a SNP name](#haplotype-maps-that-repeat-a-snp-name) or has haplotypes [2^31 or more apart](#positions-231-or-more-apart) | `fingerprint/Fingerprint.java` |
| MarkDuplicatesWithMateCigar | A set of more than 1,000 duplicates | "Last read position" in the progress lines of `OpticalDuplicateFinder`. It changes with options of the JVM or the command, and RuPicard's can differ from Picard's also with `-XX:hashCode=2`. The records and the metrics were the same | `sam/markduplicates/util/PhysicalLocationForMateCigarSet.java:39` |
| EstimateLibraryComplexity | A group is large enough for the hash-based search | Order of duplicates, therefore optical duplicates | `sam/markduplicates/ElcHashBasedDuplicatesFinder.java:77,94` |
| CollectSamErrorMetrics | A read has several possible mates at one position: reads with its name and the other pair flag that start where its mate should. This happens if a name is used for more than one pair | Which of them counts as the mate, therefore the counts of the metrics for overlapping reads (`OVERLAPPING_ERROR`). RuPicard takes the first in the order of the input, as Picard with `-XX:hashCode=2` does for up to 10 reads of one name | `sam/SamErrorMetric/OverlappingReadsErrorCalculator.java:52` |
| SamToFastq, SamToFastqWithTags | Two of the outputs are [one file](#one-output-file-named-twice) | Which of the two is closed last, therefore the end of the file. RuPicard writes the file that Picard writes with `-XX:hashCode=2` | `sam/SamToFastq.java:542` |
| CombineGenotypingArrayVcfs | More than one INPUT | Which input's header line wins for one key | `arrays/CombineGenotypingArrayVcfs.java:116,124` |
| Commands that write an uncompressed VCF with an index | Linear and interval tree index have equal density | Type of the `.idx` file | HTSJDK `DynamicIndexCreator` |
| Metrics commands with METRIC_ACCUMULATION_LEVEL | A level other than ALL_READS is given | Order of the levels in the command line of the metrics header | Barclay prints a `HashSet` of enums. The order depends on the JVM's options, not on the run. RuPicard keeps the order in which they were given, which need not be one of Picard's |
| CollectMultipleMetrics | EXTRA_ARGUMENT names programs that PROGRAM lacks | Order of the names in the error message | `analysis/CollectMultipleMetrics.java:761` |
| ExtractIlluminaBarcodes and the base calls commands | Eight or more barcodes share a hash code and `MIN_MISMATCH_DELTA=0` allows ties | Which barcode receives a tied read. RuPicard can select a barcode that Picard never selects. | `illumina/BarcodeExtractor.java` |
| Commands that read a run folder | A tile has several damaged files, or one that is shorter than the others | Which exception ends the command. Its class can change too, for example `NoSuchElementException` or `PicardException`. RuPicard reports what Picard reports with `-XX:hashCode=2` | `illumina/parser/IlluminaDataProviderFactory.java:247` |
| Commands that read a run folder | Two or more requested data types have no file | Order of the names in the error message | `illumina/parser/IlluminaDataProviderFactory.java:266` |

Some texts contain an identity hash and never repeat between two runs of Picard:

- AddOATag prints an array-valued NM or OA tag with `Object.toString`.
- An exception about a record of a BCF input shows the undecoded genotypes that way.
- A CRAM read with inconsistent mapping fields prints `CRAMCompressionRecord@<hash>`.
- A failed write to a VCF stream, such as a full device, names the stream object.
- ValidateSamFile prints a CG array tag that way.
- MergeBamAlignment names the array of qualities if it clips a read that has bases but no
  qualities (`new read bases have different length`). RuPicard prints their number there.

### Order of merged records

HTSJDK orders the records of an unsorted merge by their identity hashes. The same
command repeats its order (5 of 5 runs), and so it does with another heap size or
with 2 to 8 processors. But options that have nothing to do with the order change it:
VALIDATION_STRINGENCY, QUIET, CREATE_MD5_FILE, one processor, another garbage
collector or `-Xint`. With 18 such settings, Picard wrote the same records in 8 or 9
orders. So no single one can be the reference. The reference is a JVM started with
`-XX:+UnlockExperimentalVMOptions -XX:hashCode=2`, which gives every object the same
identity hash.

The order reaches the output of MergeSamFiles in two cases:

- With SORT_ORDER=unsorted it is the order of all records, also with ASSUME_SORTED
  or USE_THREADING.
- If the records are sorted after the merge, it is the order of those that compare
  equal. Without such records the output is always the same.

Inputs that already have the order asked for are merged by that order, and equal
records come out alike in both. The positions and names in the progress lines of an
unsorted merge follow its order, too.

If a record is damaged so that only sorting or writing notices it, the order decides whether that is
before or after the line `Finished reading inputs.`, because it decides which records are sorted
together. RuPicard agrees with the reference.

RuPicard compared with the reference:

- Without INTERVALS, RuPicard merges in the order of this JVM, for every merge order
  and any number of inputs (6,000 random cases).
- With INTERVALS and up to 10 inputs it does so as well. In 365 cases, 314 runs
  succeeded on both sides, and their records had the same order.
- With INTERVALS and 11 or more inputs the order differs, also for coordinate and
  queryname, where it decides between records that compare equal. Of 191 runs that
  succeeded on both sides, 114 differed. Each record is still there once, and the
  output is sorted as requested. This is an open item.

### Haplotype maps that repeat a SNP name

Give every SNP of a haplotype map its own name. If a block has two SNPs of one name,
Picard keeps only the later one, but the block still begins and ends where it did with
both. So two blocks can have the same chromosome, start and end, and Picard takes them
for the same haplotype although their SNPs and frequencies differ. RuPicard does the same.

If several fingerprints of one sample or library are then merged, the first one decides
which of the two blocks counts. This changes whole LODs, RESULT and the exit status, not
only the last digits. Which one is first depends on the path of the input files, among
other things. In five such cases, Picard gave 2 to 8 different results for the same files
when only the name of their directory changed (16 to 158 names). In one of them, the LOD
of two samples was 0.088 or -0.311, and the exit status 1 or 0.

RuPicard's result also depends on the path, but not on the number of threads. For the
same path it can differ from Picard's. In four of the five cases it was always one that
Picard gives under another name. In the fifth, 51 of 158 names gave a result that Picard
gave for none of them.

So do not rely on the results of either program with such a map. If the SNPs of the two
blocks get names of their own, both programs refuse the map with `Same snp name cannot be
used twice` and the position that is in both blocks. Then correct the blocks.

## Random numbers

- DownsampleSam with `RANDOM_SEED null` draws a seed and prints it.
- CollectHiSeqXPfFailMetrics with PROB_EXPLICIT_READS other than 0 picks the
  reads for its detail table with an unseeded generator.

## Threads

With more than one thread, the order of work differs between runs. This
concerns THREAD_COUNT (CollectVariantCallingMetrics, FindMendelianViolations),
NUM_THREADS (CrosscheckFingerprints, CrosscheckReadGroupFingerprints) and
NUM_PROCESSORS (CollectArraysVariantCallingMetrics, CollectHiSeqXPfFailMetrics,
ExtractIlluminaBarcodes, IlluminaBasecallsToFastq, IlluminaBasecallsToSam).
For CollectArraysVariantCallingMetrics and the two basecalls commands,
the default NUM_PROCESSORS resolves to the processor count seen by Picard.

The shared pool normally uses up to 8 CPUs. An explicit thread option can
raise the budget, subject to the CPUs allowed. An explicit NUM_PROCESSORS of
zero requests all processors, and a negative value leaves that many out.
RUPICARD_THREADS, if set, limits the pool even for an explicit option.

The three VCF metrics commands still create and merge one accumulator per
requested processor, including idle ones. A large count can therefore use
more memory even on one CPU. The order of sample and trio rows can depend
on that count. For example, on a 13-sample input THREAD_COUNT=2 can give
a different order from THREAD_COUNT=1. Keep the same option and use
RUPICARD_THREADS to limit concurrency. The number and order of child errors
and the approximate line numbers in diagnostics can vary with scheduling.

The output of ExtractIlluminaBarcodes and IlluminaBasecallsToFastq does not
depend on NUM_PROCESSORS in RuPicard. The XT tags of IlluminaBasecallsToSam
can. In Picard all threads together choose the adapters to keep, so its tags
differ between runs. RuPicard always chooses those that one thread would
choose. But a record that is in a temporary file by then keeps its tag, in
both programs, and MAX_RECORDS_IN_RAM is divided by NUM_PROCESSORS. To compare
a run of RuPicard with `n` processors, run Picard with NUM_PROCESSORS=1 and
MAX_RECORDS_IN_RAM divided by `n`.

If a write of IlluminaBasecallsToFastq or IlluminaBasecallsToSam fails, for example on a
full disk, both programs fail. The incomplete FASTQ files that remain depend on the timing
in Picard, and RuPicard often leaves less. Incomplete BAM files end at another place. Do
not use any of these files.

**Fingerprints of several files.** The workers of CrosscheckFingerprints and
CrosscheckReadGroupFingerprints put the fingerprints of a file into one
concurrent map when they are done with it, and its order decides the order of
the rows. In a test of 40,000 such maps filled by 2 to 32 threads, 2.5 % had an
order that does not even follow from the sequence in which the files were done.
RuPicard always takes the files in the order of the inputs, which is Picard's
order with NUM_THREADS=1. The same holds for the error if several files
cannot be read: Picard reports the one whose worker fails first, RuPicard the
first of the inputs. In two such cases Picard named another file in 3 of 3 runs
with NUM_THREADS=8, and the same file as RuPicard with 1.

The number of processors also matters without such an argument. HTSJDK sorts with
`Arrays.parallelSort`, which did not keep the order of equal elements in our tests
with 20,000 elements or more and at least three processors. RuPicard gives the order
of Picard with the same heap on the same number of processors. For
EstimateLibraryComplexity this order decides which read pairs form a group, so its
counts change with the number of processors and with the heap. With 173 million reads
and `-Xmx4g`, Picard reported 4,581,268 READ_PAIR_DUPLICATES on 2 and 4 processors, and
4,581,265 on 16. RuPicard gave the same files.

**A failing writer with USE_THREADING.** MergeSamFiles then writes in a second
thread. If a record is out of order, that thread ends. Picard completes the
output with the records before it if the first thread has read all input by then,
and otherwise leaves what was written, often an empty file. By the code
this depends on the speed of the two. For one small input Picard completed the
file in 14 of 18 runs, for another it left an empty file in all 18. RuPicard
completes the file if at most 1000 records follow the bad one. The exit status is 1 in
every case.

If the reader encounters damage late in the input, either program can leave any prefix of
the preceding records, possibly ending in a partial BGZF block. For example, with 25,000 good
records followed by an invalid POS, 22,638 records were readable from Picard's output and
23,712 from RuPicard's. Both reported the same error and exited with status 1. Discard the
output of a failed merge even if some records can be read.

**One of several outputs fails.** With more than one thread RuPicard compresses CRAM containers and
the blocks of BAM files in the pool. It notices a failed write later, for CRAM up to two containers
per thread later. A command that writes several files side by side, for example SplitSamByLibrary,
goes on with the others until then. These can hold more complete containers than Picard's, and what
is left varies from run to run. In a test with 28 CRAM files, one of them on a full device, Picard
left 5 to 24 containers in the others, depending on which one it was, and RuPicard 27 with eight
threads. The exit status and the error are the same. Lines about progress can come in addition, also
with one output: MergeSamFiles can print "Finished reading inputs." before the error. Do not use any
of these files.

**A failing index of a block copy.** GatherBamFiles, ReplaceSamHeader and
AddCommentsToBam copy compressed blocks and build the index (CREATE_INDEX) in a
second thread, fed through a pipe. If the data cannot be indexed, for example
because it is not sorted by coordinate, only that thread ends. Picard then
exits with 0 and leaves a broken index, or with 1 and "Read end dead", depending
on how much follows the failing record and on what the two threads had buffered
at that moment. RuPicard decides by the number of bytes that nobody reads any
more. In 59 configurations the exit status agreed in 49, among them all in which
the order broke at the start of a further input file. If it breaks within an
input file and up to about 262 KiB of that file follow, the status can differ in
either direction. Picard's was the same in three repetitions of each. If both
fail, the length of what is left of the output can differ, too; Picard's was
steady in 18 runs of three such cases.

If the copy itself succeeds, all records are in the output, but the index is empty,
incomplete or missing, as in Picard. RuPicard then warns once, names the index file
and says how to make an index. One such input is a valid BAM file whose first
compressed block has an additional field in its header: HTSJDK does not recognize
it as BAM and the index file stays empty. In a test both
programs copied such files of up to 111 KB and ended with 0. With 154 and 185 KB Picard ended with 1 and
"Read end dead", RuPicard still with 0. With 277 KB both ended with 1. Near the limit Picard can end with
0 in one run and with 1 in the next. A second such file in one GatherBamFiles command fails in both.
If the blocks of such a file hold only 1 to 3 bytes, the two differ. Picard ended with 1 in 26 of 27 runs with three such
files of 240 to 370 KB, on one, two and four processors, and RuPicard always with 0. Each file by
itself was copied completely by both. But when a further input followed in the same GatherBamFiles
command, Picard's output lacked it: it had 40 of 646 records, in 24 of 24 runs. RuPicard copies all
inputs and warns that the index is unusable.
BuildBamIndex refuses the output as well, in both programs, until it is written anew,
for example with `samtools view -b`.

Commands that sort can also write equal records in another order on another number
of CPUs, for example SortVcf with several records at one position. A run of at most 8,192
records always keeps the order of equal ones. In Picard we have seen another order only on three
or more CPUs and with more than 16,384 records in one run. RuPicard gives the order that Picard
gives on the same CPUs, so confine both to the same number, for example with
`taskset` or the same container limit. `RUPICARD_THREADS` has no effect on the order.

## Memory that follows the heap

In these cases RuPicard holds as many entries as Picard would with the same heap,
because the result depends on that number. `RUPICARD_WORK_MEMORY` has no effect on
them. A smaller `RUPICARD_MAX_HEAP` lowers the memory, but can change the result, as a
smaller `-Xmx` does in Picard.

| Command | Case | CPUs |
| --- | --- | --- |
| EstimateLibraryComplexity | Every input. The order of pairs that start with the same bases decides which of them form a group | 3 or more |
| MarkDuplicates | Input in queryname order in which one read name has several pairs | 3 or more |
| MarkDuplicates | Input in queryname order with TAG_DUPLICATE_SET_MEMBERS, for the list of representative reads | 3 or more |
| MarkDuplicates | Two x or y values in read names, or two positions, that differ by 2^31 or more | Any |
| MarkDuplicates | Barcodes together with FLOW_USE_END_IN_UNPAIRED_READS | Any |

EstimateLibraryComplexity takes about 385 bytes for each pair that it holds, with reads
of 101 bases. For 172 million reads and the default MAX_RECORDS_IN_RAM we measured:

| Heap | Pairs held | RuPicard | Picard |
| --- | --- | --- | --- |
| 4 GiB, 4 CPUs | 4.6 million | 1.9 GB | 3.8 GB |
| 16 GiB, 16 CPUs | 18.2 million | 7.1 GB | 11.7 GB |
| 30 GiB (default), 16 CPUs | 34.2 million | 13.3 GB | 23.4 GB |

The metrics files were equal. On two CPUs and with 4 GiB RuPicard used 0.6 GB. A
MAX_RECORDS_IN_RAM that is given is used as it is on any number of CPUs.

In all other commands that sort, the number of records held follows from
MAX_RECORDS_IN_RAM or a constant, as in Picard, and depends neither on the heap nor on
`RUPICARD_WORK_MEMORY` ([list](EQUIVALENCES.md#eqp-sort-users-users-of-sorting-collections)).

## Positions 2^31 or more apart

Many of Picard's comparisons subtract two positions. If these are 2^31 or more apart, which
needs a negative one and so a damaged file, the subtraction overflows. Three records can then
each come before the next in a circle, and the result depends on the steps of the sort. Picard
writes some order, or fails with "Comparison method violates its general contract!". On three or
more processors, with more than 8,192 records in memory, it may also never end.

RuPicard repeats Java's steps wherever Picard sorts with a `SortingCollection`, for example in
SortSam, SortVcf, SortGff and the MarkDuplicates commands
([list](EQUIVALENCES.md#eqp-sort-users-users-of-sorting-collections)). It also does so for the files of
GatherVcfs with REORDER_INPUT_BY_FIRST_VARIANT and for the SNPs of haplotype maps. It gives the
same order or the same failure, and the failure where Picard does not end. LiftoverVcf and
MergeBamAlignment read the reference at each position, so a negative one ends them with the same
exception as in Picard. Interval lists with a start below 1 are refused, as in Picard.

RuPicard also repeats Java's steps for intervals that do not come from an interval list: those that
a command makes from a haplotype map, for example ExtractFingerprint, and the sites of
CollectIndependentReplicateMetrics. With sites 2^31 or more apart, Picard may not find one of them
again in its own map. Both programs then end with a NullPointerException.

With such positions in a haplotype map, a fingerprint may not find a haplotype that it has, and a
merge of fingerprints may count a haplotype twice. RuPicard repeats this, too. If several
fingerprints of one sample are merged, for example by CrosscheckFingerprints, the results can still
differ:

- Picard's order of merging depends on [identity hashes](#order-taken-from-identity-hashes). It
  changes the LODs, and with the same input one run may succeed and the next one end with a
  NullPointerException. RuPicard always uses one of these orders.
- If Java's `HashSet` holds a haplotype twice, RuPicard's model of it can have another order, and
  then LODs can differ. This was so in 2 of 16 such cases, in one of them with other LODs: 59.4
  instead of 62.8.

## Angles of genotyping arrays

GtcToVcf turns intensities into polar coordinates and back. Sine, cosine, tangent and
arc tangent come from the C library of the machine here and from the JVM in Picard. In
double precision the results differ in the last bit for up to 5% of the arguments. Each
result is printed with three decimals. With scales from 500 to 10,000 in the
normalization of the GTC file, all printed values of 6 million SNPs and 6 million
clusters were those of Picard. With a scale as small as 1e-9, as a damaged file can have
it, the last digits of NORMY and R differ: a NORMY of 130765.086 here is 130765.094 in
Picard, with exit status 0 on both sides. NORMX is calculated in the same way. Java allows
an error of one unit in the last place for these functions, so Picard's own digits can
change there with the JDK or the processor
([details](EQUIVALENCES.md#eqp-array-angles-angles-of-intensities)).

## The sign of a zero in fingerprint metrics

CalculateFingerprintMetrics can print 0 where Picard prints -0, or the reverse, in the columns
CROSS_ENTROPY_LOD, HET_CROSS_ENTROPY_LOD and HOM_CROSS_ENTROPY_LOD. This was seen in two inputs
whose reads say nothing about the genotypes. The value is then a sum of about 1e-17, and its sign
depends on the last bit of a power. `Math.pow(10, 299.7947271348676)` for example is one unit in
the last place above the correctly rounded result, which RuPicard uses. Java allows that error.
All other columns were the same.

## Setup of the Picard side

- **Compression.** By default Picard uses Intel's deflater. At levels 1 and 2
  its bytes vary between runs, so compare decompressed content. Picard unpacks
  the library into its temporary directory. If that fails (no AVX, a
  directory mounted noexec, a file size limit below 703,576 bytes), it warns
  and uses the JDK's deflater. `USE_JDK_DEFLATER=true` selects that one directly.
  RuPicard can compress ordinary gzip in 256 KiB pieces. The extra block
  boundaries can increase file size, especially for highly repetitive text.
- **What a failed command leaves of a compressed file.** For BGZF both hold back up to 128 KiB of
  compressed blocks and lose them at a failure. As the blocks differ in length, one or
  the other file can have more of them. With `COMPRESSION_LEVEL=0` both are the same.
  For an ordinary gzip file with one writer, a failed write leaves a prefix,
  and the space needed and the phase reporting the failure (buffered write or
  close) can differ. On an input error the full pieces remain, the same with any
  number of threads. So even at level 0 a FASTQ file can have just its gzip header
  if fewer than 512 KiB reached the compressor. A failed ExtractIlluminaBarcodes tile leaves
  an unfinished gzip member without a trailer. Its compressed size and the length of the
  readable prefix can differ from Picard's.
- **bzip2 in CRAM.** The blocks of a CRAM file can differ in their bytes where bzip2
  is involved, by default in the blocks of some tags. HTSJDK uses the encoder of Apache
  Commons Compress and RuPicard libbz2, and what they make of the same data differs
  by a few bytes. Both sides try the same methods in the same order
  and keep the smallest result, so that now and then this decides whether a block is
  written with bzip2, gzip or rANS. In 51 blocks of one file each side's block was exactly
  what its encoder makes of the common content, with 10 bytes less to 7 bytes more in
  RuPicard. The records are the same, so compare CRAM files after decoding.
  A damaged bzip2 block ends a command with the same exception and exit status, but the text of its cause can
  differ: libbz2 only says that the data are invalid, where Commons Compress tells "BZip2 CRC error" from
  "Stream corrupted" and others. That was so in 5 of 1,969 damaged files.
  A damaged gzip or read-name block can also state a size near the size of the heap. Then Picard can end with
  an OutOfMemoryError where RuPicard still reads the block and reports the damage, because a JVM needs more room
  than the arrays themselves. The exit status then differs only for ValidateSamFile: 1 in Picard, the number of
  errors in RuPicard.
- **Regular expressions.** READ_NAME_REGEX, and `matches`, `replaceAll` and `replaceFirst`
  in a script filter, follow the rules of `java.util.regex`, also in odd cases: classes with an incomplete intersection, such as `[a&&]`, `[a&&&b]` or
  `[a&&[b]&c]`, mean something else than their form suggests, or make Java fail. The rules
  and what was compared are in the
  [document of the module](https://github.com/BioCode-Commons/RuHTSJDK/blob/main/java-behavior/docs/regex.md).
  RuPicard has limits of its own, where Picard can accept the same expression. RuPicard
  then ends with exit status 1 and `UnsupportedOperationException: This regular expression
  is beyond the limits of the native engine:`, followed by the reason. A script filter ends
  with `This is beyond the limits of matches, replaceAll and replaceFirst:` and the reason,
  which a `catch` in the script can't hide.

  | Limit | Reason in the message | Picard |
  | --- | --- | --- |
  | More than 240 groups inside of each other | `group depth exceeds 240` | Accepted 1,000 and refused 3,000 with `PatternSyntaxException: Stack overflow during pattern compilation`. This depends on `-Xss`. |
  | More than 220 classes inside of each other, as in `[[[a]]]` | `class depth exceeds 220` | The same, but it accepted 3,000 and refused 10,000 |
  | A search of more than 20 million steps, plus 500 for each character of the text, as for `.*.*.*.*.*.*.*:(\d+)` and a long name without a match | `search work limit` | Goes on searching, which can take hours |
  | More than 16,376 ways to go back, or 32 for each character of a text above 512 characters | `match history exceeds space limit` | Ended with `StackOverflowError` in the case that we tried. It can go on in others. |
  | A result that has half of a character above U+FFFF, such as an emoji | `replacement divides a surrogate pair` or `a returned span divides a surrogate pair` | Continues with the half character |
- **JavaScript's own regular expressions in a script filter.** `/a+b/`, `new RegExp` and what
  `match`, `search`, `replace` and `split` make of them follow Picard's script engine, which
  differs from ECMAScript in some corners. An expression runs only if all its parts are of kinds
  that were compared with Picard. Where the answer isn't known for sure, or the engine
  of RuPicard can't give it, FilterSamReads and FilterVcf end with exit status 1 and
  `The regular expression /.../, with <reason>, is not available to script filters in this
  implementation.` when the script uses the expression. A `catch` can't hide this refusal.
  Most often it concerns
  repeated parts inside of each other with a group or a count that can match in several ways, as
  in `/(?:(\d+[MID]?)+,)+/`, and repeated parts that have a group and can match the empty text, as
  in `/(a?){2}/`. The full list, and how to write such an expression so that it runs, is in the
  [documentation of the scripts](https://github.com/BioCode-Commons/RuHTSJDK/blob/main/docs/SCRIPTS.md).
  - A count after an anchor, another condition or a quantifier, just before a capturing or
    noncapturing group, can stop the filter even when the script never tries a match. For
    example, Picard accepts `/a${2}(b)/`. RuPicard refuses it when reading the literal or
    constructing the expression. In `/a${2}(?=b)/` the lookahead is a condition. Both
    programs treat this literal as a syntax error.
  - For a very large count such as `/x{99999999999}/`, Picard raises a syntax error when
    it reads the expression. RuPicard allows the script to create it and stops the filter
    when it tries a match. A script that catches the syntax error or never tries the match
    can therefore select different records.
- **Damaged sizes.** A few wrong bytes make a BGZF member claim up to 2 GiB. Picard
  allocates that before it notices the damage, and ends with `OutOfMemoryError` if
  its heap is too small. RuPicard does the same for the heap that it models. For a
  BAM file the limits agree to about 10 MiB. The stated lengths of a BAM or BCF record
  and of an array tag have the same limit. With `USE_JDK_INFLATER=true` such a member is accepted, and in
  SAM text or in a VCF file with a tabix index the missing bytes become one long
  line, of which Picard keeps several copies. RuPicard then stops if the line takes
  more than 30% of the heap. With heaps from 40 MiB to 3 GiB, Picard stopped at 15 to
  30% for SAM text and at 10 to 25% for VCF. In between, Picard ends with
  `OutOfMemoryError`, while RuPicard reads the line, which is an error in VCF and can
  be harmless in SAM text. Copies of the line can take 1.6 times the modelled heap
  here.
- **Damaged counts.** For the number of contigs in a BAM header, and the number of chunks of a bin
  in a `.bai` file, Picard makes a list of the stated size. If damage makes that number huge, it can end
  with `OutOfMemoryError`. RuPicard takes memory only for the entries that are there, and names
  the damage. Another wrong number of chunks ends with `IllegalArgumentException` on both sides, with
  another text.
- **Long skips.** A read can skip a part of the reference with `N` in its CIGAR. CollectSamErrorMetrics
  then keeps an entry for each skipped position in Picard. For a skip of 30 million bases it ended with
  `OutOfMemoryError` at 3 GB of heap. RuPicard stores nothing for skipped positions and completes. A
  deletion (`D`) of 268 million bases ends both programs with this error. CollectWgsMetrics and
  CollectRawWgsMetrics are slow with such a read in Picard. With one skip of 268 million bases they mostly
  had not ended after 200 seconds. RuPicard took less than one minute.
  With long skips, CollectOxoGMetrics and commands that take fingerprints from reads can also
  exhaust the heap in Picard. For positions without bases, RuPicard uses the sparse representation described in
  `EQH-LOCUS-PAGES` in RuHTSJDK’s docs/EQUIVALENCES.md.
- **Large metrics arrays.** CollectRnaSeqMetrics checks the length of each alignment block even
  when no gene overlaps the read. It checks transcript coverage when a read needs it.
  CollectHsMetrics and CollectTargetedPcrMetrics check each target separately. CollectQualityYieldMetricsFlow
  checks the number of rows and space for the flow matrix. Several arrays can each fit in the configured
  heap and still exhaust it together. In that case Picard can fail with `OutOfMemoryError` while RuPicard
  writes metrics. For example, this happened with a 300-million-base target and a 2 GiB heap.
- **Memory.** EstimateLibraryComplexity prints a limit that it derives from the
  JVM's heap. MarkDuplicates derives the length of its sorted runs from it. These
  numbers can change the result in the cases [above](#memory-that-follows-the-heap).
  If two x or y values in read names, or two positions, differ by 2^31 or more,
  Picard's comparison overflows and is no longer transitive, and which of several tied
  reads is marked depends on the heap and on the number of processors
  ([details](EQUIVALENCES.md#eqp-read-ends-sorter-read-ends-sorter)). RuPicard assumes the
  default heap of the same process. Set `-Xmx` and `RUPICARD_MAX_HEAP` to the same
  value if it differs. With the same heap the results were equal for heaps from
  512 MiB to 8 GiB, also the failures "Comparison method violates its general
  contract!".
- **Environment.** These change what Picard prints or does: `IN_GATKLITE_DOCKER`
  (text of the message about a missing R, also in RuPicard), `-Dpicard.*`
  properties (parser and defaults), `USE_LIBRARY_PATH` (source of Intel's
  library), variables read by log4j 2, `GOOGLE_APPLICATION_CREDENTIALS` and
  `CLOUDSDK_CONFIG` (read before any command starts), `LOCPATH` and `LANGUAGE`.
- **Locale.** Picard writes the numbers of metrics files with the decimal separator of
  the JVM's default locale, for example `290,757282` under `de_DE`, and groups the digits
  in progress lines as this locale does, for example `1.000.000 records`. Other log lines can
  have its decimal separator, for example `33,56%`. RuPicard always
  writes a point and groups with commas. Compare with `LC_ALL=C.UTF-8` or an English locale.
- **Log lines.** Not all of them can be compared as they are, also between two runs of Picard:
  the times, the sizes of the JVM's memory (`freeMemory`, "Will retain up to ... data points
  before spilling to disk"), a random seed that Picard draws, and with several threads the
  position in a progress line. Below an exception Picard prints the frames of its stack, RuPicard only
  the exception and its causes. If closing a file fails as well, Picard adds a section `Suppressed:`
  for this second exception, RuPicard does not.
  After a job of a thread pool has failed, the JVM itself can add a line
  `Exception: picard.PicardException thrown from the UncaughtExceptionHandler in thread ...`,
  which RuPicard does not print.
- **Errors of scripts.** If a script of FilterVcf or FilterSamReads fails, the exit status and the
  exceptions around the error are those of Picard. The text of the error is the same for a `throw`,
  for a call of something that is no function and for a name that is not defined, except in these cases:
  - Nashorn has an exception of its own below the `ScriptException`, for example
    `Caused by: <eval>:1:0 x` after `throw 'x'`, and a `ParserException` after a syntax error.
    RuPicard leaves out this line.
  - A syntax error has a text of RuPicard's own with the line.
  - Other errors of the engine have the words of RuPicard's engine. For `null.x` Picard prints
    `TypeError: Cannot get property "x" of null in <eval> at line number 1`, RuPicard `TypeError: cannot
    convert 'null' or 'undefined' to object in <eval> at line number 1 or later`. The same goes for the
    methods of JavaScript, for example `new Array(-1)`, `1 in 2`, `JSON.parse('{')` or `decodeURI('%')`.
  - `is not a function` names what was called if this is a name, a constant, an array, a member, an element, a call, or
    an operator with two such operands. For others, for example `(-a)()`, RuPicard prints `not a callable
    function`. For a variable that is null, Picard prints `null`, RuPicard the name.
  - RuPicard names a place only if it is certain. It isn't if a name that is not defined stands in several
    lines, if a line has several `throw` and one more in a comment or a text, and in a text for `eval`.
  - For a method of HTSJDK with wrong arguments, Picard prints the class, the type of the result and the
    name of the method, RuPicard only its class and name.
  - A thrown `Date` or `RegExp` is `[Date 1970-01-01T00:00:00.000Z]` or `[RegExp /a/g]` in Picard, in
    RuPicard its text in JavaScript. If a script changes `message` or `name` of an `Error`, Picard prints
    the old ones. If it catches an error of the engine and throws it again, the text is that of RuPicard's
    engine.
- **Damaged XML.** For a `RunInfo.xml` that is no complete XML document, the message has other words,
  for an empty file for example `the document does not have a root node`, where Picard prints
  `Premature end of file.`. The class and the exit status are the same.
- **Wrong class in a metrics file.** If a metrics file names a class of Java that is no header, no
  metric or no key, for example `## java.lang.String`, RuPicard reports that the class does not exist,
  Picard what it cannot do with it, for example `Could not get field with name TOTAL_READS from class
  java.lang.String`. For a wrong value of a field that a metric inherits, the cause names the class of
  the metric, in Picard the class that declares the field. Picard accepts an empty histogram for
  any class it can load. RuPicard recognizes the classes supported by `FormatUtil`, the metrics
  classes and their enums, and a limited set of other classes. For an unrecognized class it
  exits with status 1. For example, it reports that it cannot load `picard.sam.SortSam`.
  For the array class `[I` it reports `begin -1, end 2, length 2`.
- **Damaged size in a GTC file or an index.** Picard reserves memory for the number of elements that
  a GTC file, a BAI, CSI or `.tbi` file names. Whether it ends with an `OutOfMemoryError` depends on the
  size of the heap. RuPicard reads on, as Picard does with a large enough heap. For a GTC file it
  reports the end of the file, with the same exit status. A command that needs only a part of an index,
  such as ViewSam with an INTERVAL_LIST, can succeed with a wrong number of references. With 100
  million of them Picard failed with 1 GiB of heap and succeeded with 12 GiB.
- **Time zone.** Picard prints dates in the default time zone of the JVM, from `TZ`
  or `/etc/localtime`: run dates of read groups, also those it only reads and
  writes again, the start line of metrics files, log lines and the recorded
  command line. RuPicard follows the same rules and has a table of Java's own zones, so
  the zone data of the system don't matter. After the year 2100 Asia/Gaza and Asia/Hebron
  differ on some days. For a path or a POSIX rule in
  `TZ`, Java takes the offset of the present day for every date.
  If `/etc/localtime` is a copy and several zones have the same content, RuPicard takes
  the first in the alphabet that is no link, Java the first in its directory.
- **Unknown commands.** The order of the names under "Did you mean one of these?"
  depends on the JVM's options. RuPicard lists them alphabetically.
- **Character set.** Under `LC_ALL=C` or `LANG=C` Java 17 reads argument files,
  options files, `.list` files, the scripts of FilterVcf and FilterSamReads, and VCF text as ASCII
  and replaces every other byte. It also writes `?` for a character that is not ASCII, such as the
  `∞` of an infinite number. RuPicard reads and writes UTF-8 always. This can change the exit
  status: a header line `##INFOé<...>`, a position in full-width or Arabic digits, or a script that
  starts with a byte order mark is accepted under UTF-8, and Picard fails on it under `LC_ALL=C`.
  Descriptions, names of samples and what a script prints get other bytes in the output.
  Picard also can't open a file whose name is not ASCII, RuPicard can.
  An exception that quotes such a text, for example `For input string: "????"`, has the characters in RuPicard.
  Compare under a UTF-8 locale.
- **File size limit.** With `ulimit -f` Picard reports "File too large" and exits
  with 1. RuPicard is ended by the signal SIGXFSZ (exit status 153) without a message.
- **Closed standard output.** After `>&-` one of the JVM's own files gets the number of the standard
  output. ViewSam then exits with 1, and with `OUTPUT=/dev/stdout` Picard fails, or overwrites that
  file if it may. In RuPicard `/dev/null` takes this place before the work starts. It exits
  with 0, and the data are lost. If the standard output is open but refuses writes, the exit status is that of Picard,
  except at the file size limit (above).
- **Working directory.** A `.hotspotrc` file there makes the JVM print a warning.

## Log lines

RuPicard does not print these lines of Picard:

- The lines of `NativeLibraryLoader`, `IntelDeflaterFactory` and `IntelInflaterFactory` about
  Intel's compression library, which RuPicard does not use. Most logs of Picard begin with one.
- The two warnings of `SortingCollection` about the memory per file. They depend on the free
  heap of the JVM.
- With `VERBOSITY=DEBUG`, the lines of `DeleteOnExitPathHook` about temporary files that the
  command has already deleted.

With `VERBOSITY=DEBUG` the line `Using deflater: ...` names the class that compresses. In RuPicard
this is `LibdeflateDeflater`, where Picard has `IntelDeflater`.

With `VERBOSITY=DEBUG` and more than 1,000 duplicates at one place, a line `About to compare to keeper:`
follows. For SimpleMarkDuplicatesWithMateCigar, UmiAwareMarkDuplicatesWithMateCigar and
EstimateLibraryComplexity Picard prints the name of a class and a number that changes from run to run.
RuPicard leaves out the number, and the name in the first two. In MarkDuplicates and
MarkDuplicatesWithMateCigar the line is the same.

## Extra warnings about incomplete input

Picard reads some cut or damaged files up to the damage and exits with 0,
without any message. RuPicard gives the same files and the same exit status. On
purpose it also logs one line on stderr that names the input
(`WARNING ... InputWarnings`), because data are probably missing:

- A gzip or BGZF file read as a stream (VCF, FASTQ, SAM, interval lists and
  others) ends inside the header of a compressed block, or has other data behind
  one, or reading fails there.
  There is an exception for BedToIntervalList. If a BGZF `.bed.gz` file has a `.tbi` index
  beside it and stray bytes follow the final empty block, Picard can fail with exit status 1.
  RuPicard warns, writes the intervals it read and exits with 0. Check the input before
  using that output.
- A BAM file has no empty block at its end, ends inside the length of a record,
  or goes on behind an empty block, as after `cat a.bam b.bam`.
- The compressed block behind the header of a BAM file is cut, or a damaged length in it points
  behind the end of the file. Picard drops the error and finds no reads. Most other damage in
  this block stops both programs. A wrong checksum is noticed only by ValidateSamFile, and
  GatherBamFiles copies the block without looking into it.
- A file with some content is taken for SAM text, and neither a header line nor a
  record is found in it.
- A sequence of a FASTA file ends before the length that its index states. Picard then
  goes on with zeros or with bytes left over from an earlier read of the same query, for
  example with a wrong M5 in CreateSequenceDictionary, and RuPicard returns the same bytes.
- An index does not fit its FASTA file, and this shows: line ends or the start of a header are
  among the bases that it names, or bytes are skipped as a line end that are none. Picard goes on
  with these bases. An index can be wrong without that, for example if a stated length ends
  inside of the sequence. This is not noticed.
- A gzip block of a CRAM 2.1 file holds fewer bytes than it declares. Picard goes on with zeros
  behind these bytes, and records can then have wrong values, such as other qualities. The
  first bytes behind the data, up to about 40, can be other than zero, because the
  decompressor leaves them there. RuPicard mostly has the same ones, but not always, and only in
  them can the two programs differ. Of 2,669 damaged CRAM files, 52 gave other records for this
  reason, for example other qualities. In CRAM 3 the checksum of the block is wrong if a file
  was damaged like this, and both programs stop. If a block holds nothing at all but declares
  some bytes, Picard never ends, and RuPicard stops with an error.
- A FASTA file has CR LF line ends, see [below](#fasta-files-with-cr-lf-line-ends).
- An index of a BAM or VCF file (`.bai`, `.csi`, `.tbi`) is cut or damaged. RuPicard reads such an index as
  Picard does, with the same records and the same exit status. The warning comes if the damage shows, for
  example an impossible number of entries. A wrong offset in an otherwise intact index is not noticed.
- CollectHiSeqXPfFailMetrics cannot read a tile to its end because of an error of Java, for example if a file
  of base calls claims more data than an array can hold. The rest of the tile is missing in the metrics.
  Damage that causes an ordinary exception ends both programs with 4.
- Without an index, a sequence is shorter than the dictionary states, or has other
  characters than white space behind that length on its last line.

A cut at any other place fails in Picard, and here too, with one exception: if a compressed text file, such
as a `.vcf.gz`, ends exactly between two blocks, both programs end with 0 and the records behind the cut
are missing. RuPicard does not notice this. ValidateSamFile reports a missing last block of a BAM file
itself, so there is no extra line.

RevertSam gives two more warnings. The first: with `SANITIZE`, a CRAM file as input, and a SAMPLE_ALIAS or
LIBRARY_NAME that changes the read group, Picard does not convert old Illumina qualities to standard ones,
except for records that were in a temporary file. RuPicard writes the same. Revert a BAM or SAM copy instead.
The second: with `SANITIZE`, `KEEP_FIRST_DUPLICATE` and qualities that
are not standard, a record with both pair flags 0x40 and 0x80 beside another one of the
same name is written twice. Picard converts its qualities at each of the two, so the
second record has wrong ones, and in CRAM output usually both. RuPicard writes the same.

## FASTA files with CR LF line ends

Picard reads such a file through its index with wrong bases, although file and index are
valid. HTSJDK reads 131,072 bytes at a time. If one of these reads ends in the middle of a
line end or right in front of it, the bases behind it are shifted by one position, and
line ends are taken for bases. RuPicard returns the same bases and logs one warning for
the file. Convert the line ends to LF and make the index again to get right results.

For a whole contig, the number of bases per line decides where this first happens:

| Bases per line | 50, 70, 126 | 60 | 61 | 72 | 80 | 100 | 120 | 131 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| First wrong base | never | 1,902,661 | 7,487,751 | 510,121 | 3,196,881 | 6,425,101 | 4,641,241 | 16,654,031 |

A shorter window can be affected too, from about 126,000 bases on, depending on the column
in which it starts.

Affected are commands that read whole contigs or long windows through the index. With a
contig of 2.5 million bases and 60 per line, Picard gave other results than for LF in
CreateSequenceDictionary (M5), NormalizeFasta with TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE,
ExtractSequences with a long interval and CollectGcBiasMetrics. It also gave them in commands
with CRAM output, for example SortSam and ReorderSam, whose reads then come back wrong with the right
reference. NonNFastaSize and ScatterIntervalsByNs read the wrong bases as well, but their results were
those for LF. Right were NormalizeFasta without that option, SetNmMdAndUqTags,
CollectAlignmentSummaryMetrics, CollectWgsMetrics, CollectOxoGMetrics,
CollectSequencingArtifactMetrics and CollectRrbsMetrics, which read the file in order or
without an index.

## Picard fails, RuPicard succeeds

- LiftoverVcf with BCF output, a target on the reverse strand and alleles that
  equal their own reverse complements, such as `AT` and `GC` or `NN` and `N`:
  Picard stops with "BUG: Couldn't find allele offset for allele". Its BCF writer
  recognizes the first two alleles only if the genotypes hold the same objects as
  the variant, and the liftover leaves copies there. With VCF output both agree.
- A file name with a space, `\`, `"`, `[`, `]`, `^`, `{`, `}`, `|`, `<`, `>`, a backquote or a
  single `%`, or with a colon behind text that is no name of a scheme (`1:b.sam`, `a_b:c.sam`,
  `:b.sam`). Some commands of Picard take the name for a URI and stop with "Illegal character
  in path", "Illegal character in scheme name", "Expected scheme name" or "Malformed escape
  pair". Seen in CheckFingerprint, CrosscheckFingerprints,
  CrosscheckReadGroupFingerprints, CalculateFingerprintMetrics, ExtractFingerprint,
  IdentifyContaminant, SortGff, MergeSamFiles, AddOATag, CollectSamErrorMetrics and
  MakeVcfSampleNameMap. RuPicard accepts these names in all commands, by intention. A name that
  begins like that of a scheme, such as `ab:c.sam`, is refused by both. Where a URI is written, as
  in a Tribble index, the name is percent-encoded as Picard does it for the names that it accepts.
  The names in an argument file with the ending `.list` or `.args` count as arguments. MergeVcfs, GatherVcfs,
  CombineGenotypingArrayVcfs and GatherBamFiles also read lists of files with other endings, for
  example `files.txt`. The lines of such a list are URIs in both programs, and both refuse such a name there.
- A Tribble index (`.idx`) that names its VCF or BCF file by a path with such a character, for
  example `/data/my samples/x.vcf`. Picard takes this path for a URI and stops when it loads the
  index, although it uses the path for nothing else. Seen in VcfFormatConverter, and to be
  expected in each command that needs the index. Picard 3.5.0 percent-encodes the path when it
  writes an index, so this concerns only indexes of other origin. RuPicard reads them.
- An option that makes Picard reserve memory at once, with a value for which the heap is too small, for example
  1,000,000,000 with 2 GB. Picard stops with `OutOfMemoryError`, and for 2,147,483,647 it does so with every heap
  ("Requested array size exceeds VM limit"). RuPicard takes memory only for what it holds. Such options are
  MAX_RECORDS_IN_RAM in many commands that sort, for example SortSam, SortVcf, RevertSam, MergeSamFiles and
  LiftoverVcf, but not in MarkDuplicates and SamToFastq, nRecordsInMemory of SortGff,
  MAX_READS_IN_RAM_PER_TILE and MAX_RECORDS_IN_RAM of IlluminaBasecallsToFastq and IlluminaBasecallsToSam,
  NUM_ADAPTERS_TO_KEEP of MarkIlluminaAdapters and SORTING_COLLECTION_SIZE_RATIO of MarkDuplicates.
- COVERAGE_CAP of CollectWgsMetrics, CollectRawWgsMetrics and CollectWgsMetricsWithNonZeroCoverage. Both
  programs stop with `OutOfMemoryError` if the heap cannot hold the counts, but RuPicard needs less. With 2 GB
  CollectWgsMetrics worked up to 7,000,000 in Picard and up to 8,500,000 in RuPicard.
- FifoBuffer with an IO_SIZE that is larger than the heap. Picard mostly ends with 0 and an output that is
  empty or cut, in 2 of 30 runs it ended with 1. RuPicard writes everything.
- Several inputs, a CRAM file among them, that define the same `@RG` or `@PG` id differently. This is
  common: `samtools view` writes its command line, with the name of the file, into an `@PG` line. Picard
  stops with a `NullPointerException` at the first record of the CRAM file with such an id. This holds for
  the commands that merge their inputs: MergeSamFiles, FixMateInformation, MergeBamAlignment, MarkDuplicates,
  MarkDuplicatesWithMateCigar, SimpleMarkDuplicatesWithMateCigar and UmiAwareMarkDuplicatesWithMateCigar.
  RuPicard writes the records that both programs write for the same data as BAM, up to the
  [order of records that compare as equal](#order-of-merged-records).
- SplitSamByLibrary with many libraries and CRAM files. Picard keeps a CRAM writer for each library, and
  each needs much memory: with 64 libraries it ended with `OutOfMemoryError` at `-Xmx1g`, and for one
  small input also at `-Xmx3g`. With enough heap it writes the same records as RuPicard.
- A limit on the number of threads or processes, such as that of a container, which refuses the JVM
  a thread. Picard fails with "unable to create native thread". CollectHiSeqXPfFailMetrics then logs
  "Parent thread encountered problem submitting extractors to thread pool ..." and ends with 2.
  RuPicard goes on with the threads that it has: with only one allowed, this command and SortSam
  ended with 0 and the usual results.
- A damaged CRAM file whose blocks declare almost as much data as the heap can hold. RuPicard reads
  a slice if its blocks together fit into the heap. In Picard several large ones can end in an
  `OutOfMemoryError` before that, with a heap of 1 GiB for example three blocks of 300 MiB.
- SplitVcfs with a compressed SNP_OUTPUT, an INDEL_OUTPUT of another format (`SNP_OUTPUT=s.vcf.gz`
  with `INDEL_OUTPUT=i.vcf` or `i.bcf`) and an index, which is the default. Picard gives the index
  of the first file to the second one, too. As soon as one SNP or indel is written, it ends with 1
  and "Feature start position 1512 >= feature end position 1449" (the numbers depend on the input)
  or "sequenceNames.size() != indices.length", and what is left of the files is incomplete or has no
  index. Without any SNP or indel it ends with 0 and writes an empty `i.vcf.tbi` or `i.bcf.tbi`.
  RuPicard gives each file its own index and writes both. With the other combinations, and with
  `CREATE_INDEX=false`, both programs succeed and agree.

**ReorderSam with a CSI index.** If the BAM file has a CSI index (`.csi`), Picard often loses reads or
fails, also when the index is correct. RuPicard writes all reads. Its output is the same as with a BAI
index, and as that of Picard where Picard works. Two defects of HTSJDK come together:

- **Picard ends with 0, and reads are missing.** For a whole sequence HTSJDK looks up a wrong entry of
  the index, and leaves out the reads before the place that it names. With an index made by
  `samtools index -c` for sequences of 3, 1 and 0.1 million bases, Picard wrote 39,931 of 82,000 reads.
  With such an index, sequences of up to 131,072 bases are not affected.
- **Picard ends with 1.** It says "Premature EOF" or "Index -1 out of bounds", most often when all
  reads are already in the output. HTSJDK takes the place of the unmapped reads from the last entry of
  the index. samtools does not sort the entries, and the last one can be that with the counts of a
  sequence, which names no place in the file. This was so with 14 of 27 indexes of small files.

With a BAI index Picard has neither defect. An output that Picard made with a CSI index should
be made again.

If the CSI index is damaged or belongs to another file, records would be missing. RuPicard then ends
with 1 and says so. Make the index anew in this case. To be sure, RuPicard reads the file a second
time and counts the records, which makes the command 6 to 8 % slower. With a BAI index this does not
happen, but BAI cannot hold sequences longer than 2^29 bases (537 million). There is one exception: with an index that has
no entries at all, both programs end with 0 and leave out the reads that have a position. RuPicard
gives a warning. With a damaged BAI index, too, both can lose records and end with 0. RuPicard gives
a warning if fewer records come out than the index states.

A correct index does not help if the BAM file has an empty compressed block between two reads.
HTSJDK takes such a block for the end. Picard loses reads and ends with 0, with either index. RuPicard
ends with 1 with a CSI index. With a BAI index it ends with 0 as Picard does, and gives a warning.
Write the file anew in this case, for example with `samtools view -b`, and then the index.

**By chance: CalculateFingerprintMetrics with a BAM and a VCF file of one sample and CALCULATE_BY
SAMPLE.** The two files give two kinds of HaplotypeProbabilities. With one BAM read group and
a gVCF containing PL values, Picard sometimes failed when merging them and sometimes succeeded.
RuPicard succeeded in every run of that example. With several BAM read groups and a VCF containing
only GT, both programs failed in a separate test.

## Picard does not end

- SortVcf with a record on a contig that the header lacks. Both programs fail with the same
  `NullPointerException`. But if more than 8,192 records are in memory and Java has three or more
  processors, Picard writes no message and waits for ever: its comparator fails in a thread of
  `Arrays.parallelSort`. With 8,192 records, or on two processors, it fails at once. RuPicard always
  fails at once.
- GatherBamFiles with CREATE_INDEX, if the first input is refused before anything is copied, for example
  because the file is cut off or has bytes behind its last block. Picard prints "does not have a valid
  GZIP block at the end of the file" and then waits for ever: the thread of the index waits for data.
  RuPicard ends with 1. It prints the same error and in front of it a line about the thread
  "BamIndexingThread" with "Pipe broken". The output is empty in both.
- SimpleMarkDuplicatesWithMateCigar, UmiAwareMarkDuplicatesWithMateCigar and
  CollectUmiPrevalenceMetrics with a pair whose MC tag is missing. Both programs end with 1 and
  "Mate CIGAR (Tag MC) not found". But if more than 8,192 records are in one run of the sort, the
  first part of the run has no such pair, and Java has three or more processors, Picard waits for
  ever, for the same reason. RuPicard always ends with 1. It names the record that Picard names on
  one or two processors, or the next one, if several such records follow each other.
- FixMateInformation with a read name that cannot be decoded. With such a name in record 999,999 and
  VALIDATION_STRINGENCY SILENT, Picard ended with a `StringIndexOutOfBoundsException` on two
  processors. On four it had not ended after ten minutes. RuPicard ends with this exception on any
  number.
- SamToFastq and SamToFastqWithTags, if a compressed FASTQ file cannot be written completely, for
  example on a full disk, or into a pipe whose reader has gone. Picard computes without an end and
  writes no message. RuPicard ends with 1 and `Error in writing fastq file ...`, the message that
  Picard has for a file that is not compressed.
- An input that is also the output of the command, for MergePedIntoVcf: see
  [Refused](#refused).
- CollectGcBiasMetrics with a SCAN_WINDOW_SIZE of 0 or less, CollectInsertSizeMetrics with a HISTOGRAM_WIDTH of 0
  or less, and CollectWgsMetricsWithNonZeroCoverage with a COVERAGE_CAP of 0 or less, or one that is too large.
  Both programs print the same error, but in Picard another thread goes on. RuPicard ends with 1.
- Commands that draw a chart, if the script of R fails, for example because R lacks a package or the disk is
  full. Picard prints `R script ... failed with return code ...` and then does not end. Seen in
  CollectInsertSizeMetrics, QualityScoreDistribution, MeanQualityByCycle, CollectBaseDistributionByCycle,
  CollectRnaSeqMetrics, CollectWgsMetricsWithNonZeroCoverage and CollectMultipleMetrics. The files with the
  metrics are complete by then. RuPicard writes the same files, prints the same error and ends with 1.
  CollectGcBiasMetrics and CollectRrbsMetrics ignore the failure in both programs: they end with 0, and the
  chart is missing.
- BaitDesigner with BAIT_OFFSET=0 and the strategy Simple, or CenteredConstrained for a target longer than
  a bait. The start of the bait does not move, and Picard collects baits until its heap is full, which
  can take long with a large one. RuPicard ends at once with the same `OutOfMemoryError`.

## RuPicard fails, Picard succeeds

- ExtractSequences on a full disk, if at most the last 128 KB of the text are missing. Picard drops
  the error when it closes the file, and ends with 0 and a file that is cut or empty. With an
  OUTPUT on `/dev/full` this happened up to 131,032 bytes. From 134,192 bytes on Picard failed too.
  RuPicard ends with 1 at every size.
- SamToFastq on a full disk, if only the last part of a compressed FASTQ file is missing, and SamToFastq and
  SamToFastqWithTags if the MD5 file (`CREATE_MD5_FILE=true`) cannot be written. Picard asks for errors before
  it closes the file and drops those of closing. It ends with 0, and the FASTQ file is cut, or the `.md5` file is
  empty or missing. RuPicard ends with 1. Errors before that are reported by both.
- AddOrReplaceReadGroups with an http URL as INPUT. RuPicard ends with exit status 1 and
  `Provider "http" not found`. ViewSam and the MarkDuplicates commands read such a URL in both
  programs.
- A CSI index with compressed blocks that hold more than 64 KiB, which no known writer makes. Most
  queries stop here with "blockOffset ... too large". Picard answers many of them and stops at the others.

## VERBOSITY null

With `VERBOSITY=null` Picard fails at the first message that the command or a
library logs, even a debug message. Whether there is one depends on the command and on
the input. In a test with one input for each command, 44 of the 121 commands succeeded with the
whole output, for example CalculateReadGroupChecksum and UpdateVcfSequenceDictionary, and others
failed after an output was created. RuPicard always fails before the work begins.

## Other arguments that are null

If the command needs an argument whose value is null, both fail with the same
message. Picard sometimes fails late and leaves an output that is empty or holds only
a header, for example DownsampleSam with `STRATEGY=null`. RuPicard leaves the same file. This
was compared for arguments of all 121 commands, one at a time.

## Input and output are the same file

Picard empties OUTPUT when it opens it. If the file is also an input, the result depends on
whether Picard still has to read that input. RuPicard goes by this point in Picard's program:

- **Picard opens OUTPUT before its last read of the input.** RuPicard stops with
  `java.lang.IllegalArgumentException: Input and output cannot be the same file.` and exit
  status 1, and the input stays as it is. This difference is on purpose.
- **Picard has read the input to the end before.** The command works in Picard, and RuPicard
  gives the same result. It then logs one warning that names the file, which Picard does not
  have, see [below](#the-warnings).

The size of the file plays no part in this. Picard gets through with a small file if the whole
file is in its read buffer when OUTPUT is opened: SortSam with 23 lines and MarkDuplicates with
298 records write the right result. RuPicard refuses these too.

### Refused

Picard has such a test in two commands only: NormalizeFasta, with the same message, and
FilterSamReads, which compares the texts of the two paths ("INPUT file and OUTPUT file must
differ!"). In RuPicard the commands of this table refuse. What Picard does depends on the input: on its
size, and on the places where its compressed blocks end. The table shows what we have seen with inputs
of 0.2 to 10 MB:

| Seen in Picard | Commands |
| --- | --- |
| **Exit status 0 and a wrong file**, at least with some inputs | AddCommentsToBam, BamToBfq (250 of 60,000 reads), CheckDuplicateMarking, CombineGenotypingArrayVcfs, ExtractSequences, FastqToSam (a later file of a run), FilterSamReads (its text file beside OUTPUT), FixMateInformation, FixVcfHeader, GatherBamFiles, LiftoverVcf, MakeSitesOnlyVcf, MarkDuplicates, MarkDuplicatesWithMateCigar, MergeBamAlignment (ALIGNED_BAM: 320 of 60,000 reads are mapped), MergeSamFiles (its index), MergeVcfs, NormalizeFasta (another spelling of the path), RenameSampleInVcf, ReplaceSamHeader (109 KB instead of 14.7 MB), SamToFastq (the file of the second reads with OUTPUT_PER_RG), SimpleMarkDuplicatesWithMateCigar, SplitSamByLibrary (`unknown.bam`), SplitSamByNumberOfReads, SplitVcfs, UpdateVcfSequenceDictionary, VcfFormatConverter, VcfToIntervalList |
| Exit status 1, and the file is empty, cut or deleted | AddOATag, AddOrReplaceReadGroups, BuildBamIndex, CleanSam, DownsampleSam, FilterSamReads (another spelling of the path; if OUTPUT is a link, only the link is deleted), FilterVcf, GatherVcfs, GenotypeConcordance, IntervalListToBed, MarkIlluminaAdapters, PositionBasedDownsampleSam, ReorderSam, RevertOriginalBaseQualitiesAndAddMateCigar, RevertSam, SamFormatConverter, SamToFastqWithTags, SetNmAndUqTags, SetNmMdAndUqTags, SortSam, UmiAwareMarkDuplicatesWithMateCigar, VcfToAdpc |
| Exit status 3 or 255, with errors that the file does not have or an empty file | ValidateSamFile |
| Does not end, because it reads its own output | MergePedIntoVcf (more than 2 GB after 300 seconds). A small file (14 KB) gave the right result |

For example, BAM files written by samtools have blocks that end with whole reads. With such a file of 60,000
reads FixMateInformation and MarkDuplicates ended with exit status 0 and 438 reads, SplitSamByNumberOfReads
with 20,148. With other files the same commands ended with 1.

The commands refuse for INPUT, and in these cases for something else or under a condition:

- BamToBfq: for each BFQ file, when its chunk begins. The files of the chunks before are left then;
- CheckDuplicateMarking: if the input is in queryname order;
- ExtractSequences: for the reference;
- FastqToSam: also for FASTQ2, and with USE_SEQUENTIAL_FASTQS=true for the later files of both runs;
- FilterSamReads: with WRITE_READS_FILES=true also for INPUT, READ_LIST_FILE, INTERVAL_LIST and
  JAVASCRIPT_FILE, if one of them is `<base name of INPUT>.reads` beside OUTPUT. Picard writes
  this file first and then takes its own text for the list;
- FixMateInformation: with ASSUME_SORTED=true, or if all input is in queryname order. Otherwise it
  sorts the input before it opens OUTPUT;
- GenotypeConcordance: for TRUTH_VCF and CALL_VCF, if they are the VCF file that it writes;
- IntervalListToBed: with SORT=false;
- LiftoverVcf: also for the reference, both for OUTPUT and for REJECT;
- MergeBamAlignment: for all its BAM files, unless SORT_ORDER is coordinate;
- MergePedIntoVcf: only for ORIGINAL_VCF;
- RevertOriginalBaseQualitiesAndAddMateCigar: unless it finds nothing to change. Then neither
  program writes OUTPUT;
- RevertSam: with OUTPUT_BY_READGROUP=true for each file that it writes, also with OUTPUT_MAP;
- SamToFastq and SamToFastqWithTags: for each file that they write. With OUTPUT_PER_RG=true the
  file of the second reads is tested at the first pair, because Picard does not write it without
  one. The empty file of the first reads is left then;
- SplitSamByLibrary: for each file that it will write, before it opens the first. Only
  `unknown.bam`, for reads without a library, is tested when it is due, and the files before it
  are left then;
- SplitSamByNumberOfReads: for each file that it will write, before it opens the first. If the
  input has the name of a part, it is read once more to see whether that part is reached. If the
  directory cannot be listed, a part is tested when it is due, and those before it are left then.
  With CREATE_MD5_FILE=true it also refuses an input with the name of the MD5 file of a part, such
  as `x_0001.bam.md5`, if another part follows. Picard replaces it when the part is complete,
  although it still reads it: 10,000 of 40,000 reads and exit status 1 in one test, and with another
  file exit status 0 and an output without the rest. If the directory cannot be listed, the name is
  tested when the MD5 file is due; the parts before it are left then, and this part without its end;
- SplitVcfs: for SNP_OUTPUT and INDEL_OUTPUT, before it opens either;
- ValidateSamFile: also for the reference;
- VcfToAdpc: for VCF, if it is OUTPUT.

The index counts as well. With CREATE_INDEX=true Picard empties `x.bai` when it opens `x.bam` in
coordinate order, and `x.cram.bai` when it opens `x.cram` in any order. AddCommentsToBam, and
ReplaceSamHeader for a BAM file, copy compressed blocks and write `x.bam.bai` instead. RuPicard
refuses if that file is an input that Picard still has to read, also if it is a link to the input.

### Allowed

This works, with the warning, for:

- the input of AccumulateQualityYieldMetrics, BedToIntervalList, CalculateReadGroupChecksum,
  CollectQualityYieldMetrics, CollectQualityYieldMetricsSNVQ, CollectVariantCallingMetrics,
  ConvertHaplotypeDatabaseToVcf, FindMendelianViolations, IntervalListToBed (SORT=true),
  IntervalListTools, LiftOverHaplotypeMap, LiftOverIntervalList (OUTPUT and REJECT),
  MakeVcfSampleNameMap, NonNFastaSize, ScatterIntervalsByNs, SortGff, SortVcf, of
  MergeBamAlignment in coordinate order, of FixMateInformation if it sorts first, and of
  CheckDuplicateMarking in any order but queryname;
- a second input: CHAIN of LiftOverHaplotypeMap, LiftOverIntervalList and LiftoverVcf, HEADER of
  FixVcfHeader and ReplaceSamHeader, INTERVAL_LIST of ExtractSequences, INTERVALS of
  GenotypeConcordance and NonNFastaSize, TRIOS of FindMendelianViolations, the three tables of
  MergePedIntoVcf, READ_LIST_FILE, INTERVAL_LIST and JAVASCRIPT_FILE of FilterSamReads,
  REFERENCE_SEQUENCE of BamToBfq, SEQUENCE_DICTIONARY of BedToIntervalList, LiftOverHaplotypeMap,
  ReorderSam and UpdateVcfSequenceDictionary;
- a metrics or text file over an input that is read by then: METRICS_FILE of DownsampleSam and
  MarkDuplicates, the metrics of GenotypeConcordance, SAMPLES_FILE and NUM_MARKERS_FILE of
  VcfToAdpc, and `<base name of OUTPUT>.reads`, the second text file of FilterSamReads;
- an input with the name of the MD5 file, `x.bam.md5` for OUTPUT=x.bam. Picard writes it at the end.
  For SplitSamByNumberOfReads this holds for the last part only;
- the metrics commands, such as CollectAlignmentSummaryMetrics, CollectWgsMetrics and
  EstimateLibraryComplexity. MeanQualityByCycle, for example, replaces a BAM file by its table.

FixMateInformation without OUTPUT replaces INPUT too, but that is its purpose, and it says nothing.

### The test

RuPicard makes the test before it opens OUTPUT. It compares the device and the inode of OUTPUT with
those of each input, that is, the files that the command opens for these arguments and not the texts. A symbolic link, a hard link,
another spelling of the path, a slash at its end and a `file:` URI are therefore recognized. Only
an OUTPUT that is a regular file is compared: a device or a pipe loses nothing.

A text that begins with `file:` is compared in both of its readings, as a URI and as the name of a
file below a directory `file:`. If there is such a directory, SortSam, SamFormatConverter,
FixMateInformation, FilterVcf and MakeSitesOnlyVcf refuse `I=file:/d/x.bam O=/d/x.bam`, although
they read another file, and Picard works. Otherwise the commands that read the URI would lose
their input.

### The warnings

If a command has replaced an input or written two outputs over each other, one of these texts names
the file:

- `The output replaces an input, the file ...`: the command itself knows that Picard has read the
  input by then. This text comes before the command writes OUTPUT, so it can also come if the
  command fails before that and the input is still there.
- `Two arguments name the same file, and the command has replaced it: ...`: the file existed before.
  Which of the two arguments is an input is not known.
- `Two outputs have the same name and overwrite each other: ...`: see the next section.
- `A file named in the arguments has changed while the command ran: ...`: one argument names the
  file, and the command has made the same name itself, for example from a prefix. This is noticed
  for arguments whose name ends with INPUT, and for files with the name of another argument and
  `.md5`, `.bai`, `.idx` or `.tbi` behind it, or `.bai` or `.reads` instead of its extension.
- `The command has deleted a file named twice or an input: ...`: the same, but the file is gone.

The last three come at the end, if the command itself has logged nothing. RuPicard notes the device,
the inode and the time of change of the files before the work and compares them after it. An argument that Picard declares as text counts only if its name ends with INPUT or
OUTPUT. There is no warning for a name inside of a list or a map file, and for an input whose
argument has another name, such as VCF or UNMAPPED_BAM, if the command makes the name of the output.
A change by another program at the same time gives the last text as well.

## One output file named twice

If two outputs of a command are one file, one overwrites the other, and in Picard nothing tells of
it: the exit status is 0, but for the last item of the list. The names can differ, because links and
other spellings of a path lead to one file as well. RuPicard logs the warning `Two outputs have the
same name and overwrite each other: ...`. Only if two arguments name a file that existed before, it
logs `Two arguments name the same file, and the command has replaced it: ...`, because it cannot
tell whether one of them is an input.

RuPicard writes such outputs in the order of a single thread, so the file is the same in every run
and with every number of threads. If it is not compressed, it is Picard's, with two exceptions:
IlluminaBasecallsToFastq, see below, and SamToFastq and SamToFastqWithTags, where the end of the file
[can change](#order-taken-from-identity-hashes) with the options of the JVM. Examples:

- SamToFastq with OUTPUT_PER_RG=true and two read groups with one PU, or with FASTQ =
  SECOND_END_FASTQ, and SplitSamByLibrary with two libraries that get one name in a file name, such
  as `a b` and `a_b`, and RevertSam with an OUTPUT_MAP that names one file for two read groups. Two
  writers with separate positions write to the same file, and half of the data is lost. These
  commands compare the names that they make, so they always log the first text.
- SplitVcfs with SNP_OUTPUT = INDEL_OUTPUT, and LiftoverVcf with OUTPUT = REJECT.
- IlluminaBasecallsToSam and IlluminaBasecallsToFastq with one output for two barcodes. With several
  processors, Picard's files differ from run to run, and RuPicard's is one that Picard can write,
  too. With NUM_PROCESSORS=1 the SAM file is Picard's. The FASTQ file can be another one: Picard
  queues its records, and the order in which the pool of the JVM closes the writers decides what
  remains. RuPicard writes one barcode after the other here, which takes longer.
- ExtractIlluminaBarcodes, if the file of a tile is a link to that of another one. The last tile
  remains, and one thread does the work.
- MarkDuplicates with OUTPUT = METRICS_FILE. The metrics replace all reads.
- SamToFastqWithTags names a file after each SEQUENCE_TAG_GROUP. If one group is given twice, both
  writers write the same text, and nothing is lost unless their qualities or separators differ.
- A compressed VCF whose writer is closed first, but has written less than the other one. HTSJDK
  misses the block that ends a file and stops with `Unable to close index for ...`, exit status 1.
  So does RuPicard.

With two writers, what remains depends on the size of the pieces in which each of them writes, and
for compressed files on the length of the compressed blocks. No such file can be used, unless the
texts are the same, so RuPicard does not reproduce the compressed ones of Picard. SamToFastq with two
read groups of one PU for example writes the shorter compressed stream over the longer one in both
programs. The bytes behind the shorter one have no meaning, and they differ. With
COMPRESSION_LEVEL=0 the lengths of BGZF blocks are equal, and what is said about files that are not
compressed holds for them, too.

## Forms of arguments that need their own cases

- `null` is a value for Barclay: it clears an argument, and in a list it drops
  every value before it.
- A `.list` or `.args` value of a list argument is expanded. MergeVcfs, GatherVcfs
  and CombineGenotypingArrayVcfs also treat an INPUT without a VCF or BCF
  ending as a list of files.
- COMPRESSION_LEVEL accepts forms such as `05` and `+5`. Values outside 0 to 9 are
  an error in every command, also in one that writes no compressed file.
- A VCF output without one of the endings `.vcf`, `.vcf.gz`, `.vcf.bgz`, `.bcf`
  takes its format from the file behind a link or device, or is refused.
- CRAM is recognized by its first four bytes, whatever the name of the file.
- DownsampleSam and RevertSam ask for the file system of a REFERENCE_SEQUENCE with another scheme.
  For `gs://b/x.fa` Picard's cloud provider refuses the name of the bucket, RuPicard has no such
  provider and says so. Both end with 1.
- MarkDuplicates, SimpleMarkDuplicatesWithMateCigar and
  UmiAwareMarkDuplicatesWithMateCigar accept the FLOW arguments.
  MarkDuplicatesWithMateCigar refuses them.
- BamIndexStats needs a BAM file with an index beside it. If INPUT is the index, both programs warn, take it
  for a BAM file and fail.
- SplitSamByLibrary, CreateBafRegressMetricsFile, IntervalListTools and other
  commands choose names of output files themselves. One of them can be an input.
- SplitSamByLibrary and SplitSamByNumberOfReads with an empty OUTPUT (`--OUTPUT ""`), BaitDesigner with
  an empty OUTPUT_DIRECTORY, ExtractIlluminaBarcodes with an empty OUTPUT_DIR and FindMendelianViolations with
  an empty VCF_DIR put their files into the root directory if the user may write there, for example as
  root in a container. Both programs do.
- ViewSam: with the legacy syntax both filters default to All. With the new syntax
  a missing filter is an error of the parser.
- Picard opens `/dev/stdin`, `/dev/fd/N`, pipes and paths through `/proc` like any other path.
  Programs that open an input twice cannot read it from a pipe:
  - All commands that read the records of a VCF file open it once for the header and once for the
    records. From `/dev/stdin` or `<(command)` the second opening gets only what the first one has
    left. If that is nothing, the output has no records, and the exit status is 0 in both programs.
    Otherwise the second opening begins in the middle of a line. Some commands then fail. Others
    end with exit status 0 in both programs, and records are missing or the first one is cut: its
    contig can be `0` instead of `c0`. How much the first opening has left depends on the speed of the
    writer, so the output and the exit status can differ between two runs of either program. RuPicard logs one
    warning. Do not use such output; save the input in a regular file first.
  - IntervalListTools, CollectHsMetrics, CollectWgsMetrics and similar commands open their interval
    lists twice. Both programs fail if the second opening gives nothing.
  - With a named pipe the second opening of Picard waits for another writer, for ever if there is none. RuPicard
    mostly opens the pipe again before the first writer has closed it. Then it finds nothing and ends with 0, a
    warning and an output without records. For a `.vcf.gz` file it ends with "Illegal seek" and exit status 1.
  - A gzip header of about 130,000 bytes or more from a pipe that delivers small pieces can be
    refused with "Could not reset stream". Picard reads it or not, depending on the timing.
  - Without the extension `.gz`, compressed VCF, BED and interval list files are read as text, and
    both programs fail.
  - BedToIntervalList and IntervalListToBed open their input once here, but twice in Picard. RuPicard
    reads a pipe completely where Picard fails, waits for ever or loses the first lines.
  - GatherBamFiles refuses a pipe on both sides, as it cannot test how the file ends.
