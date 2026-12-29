# Equivalences

RuPicard follows the structure of Picard's code, so most methods can be compared line by line. Where
it leaves that structure, for speed or for memory, this file says why the result is the same. The
statements are meant to serve a formal proof later. [VERIFICATION.md](VERIFICATION.md) is the guide to that.

Statements about RuHTSJDK are in the file of the same name in that library, at the revision that
`crates/core/Cargo.toml` pins.

## Form of an entry

An entry has an identifier that never changes, `EQP-` and a name. Those of the library begin with
`EQH-`. A comment `// Equivalence: ID` stands before each Rust item that the entry is about. Inside a
function, `// See ID` can mark the place. The parts are always the same, in this order:

- **Java.** The files, below `src/main/java` of Picard or in HTSJDK, with `Class.method:FIRST-LAST`,
  `Class#field:LINE` or `Class`. Or `None` with the reason.
- **Rust.** The files with the items that differ from the structure of these methods.
- **Compared with.** The other side of the equality: Java, or a path of this program that follows Java.
  Then `Processors:` and `Stringency:`, for which the claim holds, and `Heap:` if it matters.
- **Claim.** What is equal, for which inputs, and which state the claim is about.
- **Premises.** What must hold for the claim, numbered. Each says in brackets how it is ensured:

  | Note | Meaning |
  | --- | --- |
  | `branch: ITEM` | The item tests it and otherwise takes the ordinary path |
  | `error: ITEM` | The item returns an error otherwise |
  | `assert: ITEM` | The item checks it in debug builds only |
  | `type: ITEM` | The type excludes anything else |
  | `code: ITEM` | It follows from the code of the item |
  | `java: PATH: Class.method:FIRST-LAST` | It follows from the Java source |
  | `entry: ID` | Another entry claims it |
  | `model: MODULE` | The package `java-behavior` models it, with its evidence in its documents |
  | `test: NAME` | It rests on this test |
  | `observed: TEXT` | It rests on runs of Java |
  | `assumed: TEXT` | Nothing ensures it, and the limits say what happens otherwise |

- **Argument.** Why the claim follows.
- **Limits.** Where the equality ends, and what differs there.
- **Tests.** Tests of this repository that run both forms, or `None`.
- **Evidence.** Comparisons outside the repository. This part can be missing.

`scripts/vt equivalences check` compares this file with the code: identifiers on both sides, items,
lines of the Java methods, tests, and the entries and items that premises name. If a change makes a
premise false, change the code or the entry in the same commit.

"Java" means Picard 3.5.0 with HTSJDK 5.0.0 on Temurin 17. "Output" means the written files, standard
output, standard error and the exit status.

## Memory and sorting

### EQP-RUN-LENGTH Run length

**Java.**
- `picard/sam/markduplicates/MarkDuplicates.java`: `MarkDuplicates.buildSortedReadEndLists:475-641`,
  `MarkDuplicates.sortIndicesForDuplicates:719-745`
- `picard/sam/markduplicates/EstimateLibraryComplexity.java`: `EstimateLibraryComplexity.doWork:436-611`
- `picard/util/SequenceDictionaryUtils.java`: `SequenceDictionaryUtils.makeSortingCollection:184-196`

**Rust.**
- `crates/core/src/helpers/work_memory.rs`: `run_length`, `run_length_for_ties`, `RunLength`

**Compared with.** Java. Processors: the same number on both sides. Stringency: any. Heap: the same on both sides.

**Claim.** The output is that of Picard, and the same for every `RUPICARD_WORK_MEMORY`, although a collection may
hold fewer entries than Picard's formula allows for the heap.

**Premises.**

1. The comparator is a total preorder on the entries that were added. [code: compare_members, PairedReadComparator::compare] [entry: EQP-READ-ENDS-SORTER]
2. `decode(encode(entry))` equals `entry` in every field that is used afterwards. [code: SpillMember, PairedReadCodec::encode, PairedReadCodec::decode] [entry: EQP-READ-ENDS-SORTER]
3. A run is a stretch of consecutive additions, and the merge prefers the earlier run. [entry: EQH-SORTED-RUNS]
4. Entries that compare equal are equal, or the collection uses `run_length_for_ties`, or it sorts its runs stably
   and the order of equal entries does not reach the output. [code: MarkDuplicates::sortIndicesForDuplicates, RunLength::for_ties]
   [entry: EQP-READ-ENDS-SORTER]

| Collection | Premise 1 | Premise 2 | Premise 4 |
| --- | --- | --- | --- |
| Duplicate indexes | Compares longs | A long is written in full | Equal longs are equal |
| Representative reads | Compares an int with `Integer.compare` | All three fields are written | In coordinate order each record belongs to one pair and each pair to one set, so no two entries are equal. In queryname order all pairs of a read name share an index, but can belong to different sets, and the first entry gives DI and DS: `run_length_for_ties` |
| Sequence names. No command sorts them: only `encodeDictionary` makes this collection, and nothing calls it, in Picard only a test | Compares strings by UTF-16 unit | Modified UTF-8 keeps every unit | Equal strings are equal |
| Pairs of EstimateLibraryComplexity | Subtracts bytes, which cannot overflow an int | The fields that are not written are `quality_ok`, which is true for every pair that is added, `library_id`, which nobody reads, and the hashes, which are computed after the sort. Both reads have at least MIN_IDENTICAL_BASES bases, so none is empty | Only the first MIN_IDENTICAL_BASES bases are compared, and the first pair of a group becomes the centre of a cluster: `run_length_for_ties` |
| Read ends of MarkDuplicates | Not always, see EQP-READ-ENDS-SORTER | See there | See there |

**Argument.** On one or two processors a run is sorted stably. A merge that prefers the earlier run on ties then
gives the stable sort of all additions, wherever the runs end. That sort is unique. On three or more processors
the order of equal entries within a run is another one (EQH-EQUAL-RECORDS), and it depends on the length of the
run. The merge still yields a sorted sequence of the same entries. If equal entries are equal, there is only one.
Otherwise the run length is Picard's, so the runs are those of Picard, and so is their order.

Picard's own number remains the source of all that can be observed: the default of `MAX_RECORDS_IN_RAM` in the
metrics header of EstimateLibraryComplexity, and the error "maxRecordsInRam must be > 0". `run_length` is the
formula for the working memory, but at least 65,536 entries, and at most Picard's number. So it is positive exactly
if that number is. A `MAX_RECORDS_IN_RAM` that the user gives is used as it is.

**Limits.**

- On three or more processors EstimateLibraryComplexity holds as many pairs as Picard, and MarkDuplicates with
  TAG_DUPLICATE_SET_MEMBERS in queryname order as many entries for representative reads. `RUPICARD_WORK_MEMORY` has
  no effect there.
- The result depends on the heap, as in Picard. Set `RUPICARD_MAX_HEAP` to the `-Xmx` of the run to compare with.
- `encodeDictionary` could not write a sequence name above 65,535 bytes to a temporary file, as in Java. Such a name
  cannot arrive there: the FASTA reader refuses it first.
- The number and size of temporary files differ from Java's. A full temporary directory is noticed at another
  record. The run length doubles after every 256 files because all runs of a collection are open during the merge.

**Tests.** `length_doubles_after_256_files_up_to_the_limit`, `length_follows_the_formula_for_the_working_memory`,
`spilled_names_preserve_utf16_order`

**Evidence.** EstimateLibraryComplexity and MarkDuplicates against Picard with the same heap on 1, 2, 3, 4, 8 and 16
processors and with working memories of 16 MiB up to the heap, with inputs in which the order of equal entries
changes the output, and EstimateLibraryComplexity with 173 million reads.

### EQP-READ-ENDS-SORTER Read ends sorter

**Java.**
- `picard/sam/markduplicates/MarkDuplicates.java`: `MarkDuplicates#pairSort:223`, `MarkDuplicates#fragSort:224`,
  `MarkDuplicates.buildSortedReadEndLists:475-641`, `ReadEndsMDComparator.compare:997-1052`
- `picard/sam/markduplicates/util/ReadEndsForMarkDuplicatesCodec.java`: `ReadEndsForMarkDuplicatesCodec.encode:63-87`,
  `ReadEndsForMarkDuplicatesCodec.decode:89-123`
- `picard/sam/markduplicates/util/ReadEndsForMarkDuplicatesWithBarcodesCodec.java`:
  `ReadEndsForMarkDuplicatesWithBarcodesCodec.encode:42-57`, `ReadEndsForMarkDuplicatesWithBarcodesCodec.decode:59-72`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/mark_duplicates.rs`: `EndSorter`, `EndSorter::follow_ties`,
  `EndSorter::restart`, `SpillEnds`, `compare_ends`

**Compared with.** Java. Processors: the same number on both sides. Stringency: any. Heap: the same on both sides.

**Claim.** (a) While the comparison does not overflow, the duplicate marks, tags and metrics are those of Picard, for every
`RUPICARD_WORK_MEMORY`. (b) An `EndSorter` yields the sequence of Java's `SortingCollection` for the same
additions and the same run length `N`, in every field but `duplicateSetSize`, also after an overflow. Without an overflow this
holds on one or two processors; on three or more, equal entries can have another order that (a) covers. `N` is Picard's formula
for the heap.

**Premises.**

1. Entries are added with non-decreasing input index, the larger one of `read1IndexInFile` and `read2IndexInFile`. A
   fragment is added when its record is read, a pair when its second record is read. The index is the number of the
   record, or in queryname order that of the first record of the same name. [error: EndSorter::add]
   [code: MarkDuplicates::buildSortedReadEndLists]
2. `SpillEnds` gives back every field of an entry. It does not write the coordinate and index of read 2 for a
   fragment, but there they have their default of -1. Only FLOW_USE_END_IN_UNPAIRED_READS sets them, and with it they
   are written. The exception is `SpillEnds::loses_mates`, see the argument. [code: SpillEnds::encode, SpillEnds::decode]
3. `compare_ends` equals `ReadEndsMDComparator.compare` for two entries of the same kind. One collection holds one
   kind. [code: compare_ends, ReadEndsMDComparator::compare_positions]
4. `SortingCollection::withJava17RunSort` sorts a run as `Arrays.parallelSort` does and merges the runs as `TreeSet` does,
   also if the comparison is not transitive. [entry: EQH-EQUAL-RECORDS] [entry: EQH-SORTED-RUNS] [model: parallel_sort]
   [model: sorted_collections]
5. A run is a stretch of consecutive additions, and the merge prefers the earlier run. [entry: EQH-SORTED-RUNS]
6. Equal entries of a run have Java's order on three or more processors. [entry: EQH-EQUAL-RECORDS]

**Argument.**

- *No overflow.* The comparator subtracts ints. `bounds` holds the range of each of the six subtracted fields. While
  no range exceeds `i32::MAX`, no difference wraps, the comparator is a total preorder, and EQP-RUN-LENGTH applies.
- *Equal entries.* They agree in library, positions, orientation, location, barcodes and both input indexes. In coordinate order no
  two entries of a collection have the same index. In queryname order equal entries belong to one read name. For fragments their
  order does not matter: a group is formed by fields in which they agree, and marks are made by index. For pairs it does on three
  or more processors: the first of the best pairs is the keeper, and the search for optical duplicates depends on the read group
  of the keeper, so DT can go to other reads. When the second pair with the same index is added there, `follow_ties` moves all pairs
  to a collection with the run length `N` and Java's order of equal records.
- *Overflow.* Otherwise the comparison need not be transitive, and the result depends on where the runs end. The first
  entry that extends a range too far, and all later ones, go to a new collection, which `restart` creates with
  `withJava17RunSort`. It ends a run at `N` entries, sorts it with the model of Java's sort and merges the runs through a
  tree, as Java does. The sort can find the contradiction and fail, here as in Java. The earlier entries must reach it first,
  in the order of their addition. `replay` sorts them by input index and by their number among the entries with that index.
  By premise 1 this is the order of addition. `duplicate_set_size` carries the number. Java writes that field to its files too,
  but MarkDuplicates never sets or reads it.
- *Files that Java misreads.* With barcodes and FLOW_USE_END_IN_UNPAIRED_READS, Java writes read 2 of every entry but
  does not expect it when it reads the file. Premise 2 fails, and the result depends on whether Java spills.
  That collection then takes all entries from the start, with the same codecs as Java.

**Limits.**

- After an overflow the result depends on `N`, in Java and here. Set `RUPICARD_MAX_HEAP` to the `-Xmx` of the run to
  compare with. It does not depend on `RUPICARD_WORK_MEMORY`.
- If the comparison is not transitive, Java's parallel sort may never end. With one input full of contradictions this was so in all
  6 runs on 3, 4 and 8 processors, which used 5 to 7 seconds of CPU time in 25 minutes. Here the sort then ends with an order or
  with "Comparison method violates its general contract!".
- After an overflow a collection holds up to `N` entries, as in Java.

**Tests.** `length_of_runs_does_not_change_the_order_of_read_ends`, `a_long_run_is_written_in_the_order_of_one_sort`,
`equal_pairs_have_the_order_of_picards_runs`. The last two need three or more processors to fail if the order is wrong.

**Evidence.** 32,000 equal pairs of one read name in as many read groups against Picard on 1 to 16 processors: DT differs from
three on. 87,510 runs of `EndSorter` against the Java classes, with barcodes, equal input indexes and overflows before,
between and after the runs. MarkDuplicates against Picard in coordinate and in queryname order, with barcodes, two heap
sizes, runs that spill in Picard, on 1 to 16 processors and with four working memories, which never changed the output. 180
random inputs, 121 of them with an overflow, on 1, 2, 3, 4, 8 and 16 processors: the same output or the same failure as Picard.

### EQP-SORT-USERS Users of sorting collections

**Java.**
- `htsjdk/samtools/SAMFileWriterImpl.java`: `SAMFileWriterImpl`
- `htsjdk/samtools/DuplicateSetIterator.java`: `DuplicateSetIterator`
- `picard/annotation/SortGff.java`: `SortGff.doWork:119-197`
- `picard/arrays/GtcToVcf.java`: `GtcToVcf.doWork:174-224`
- `picard/illumina/SortedBasecallsConverter.java`: `SortedBasecallsConverter`
- `picard/sam/AbstractAlignmentMerger.java`: `AbstractAlignmentMerger.mergeAlignment:374-601`
- `picard/sam/FixMateInformation.java`: `FixMateInformation.doWork:131-282`
- `picard/sam/RevertOriginalBaseQualitiesAndAddMateCigar.java`: `RevertOriginalBaseQualitiesAndAddMateCigar.doWork:68-131`
- `picard/sam/RevertSam.java`: `RevertSamSorter.<init>:760-778`
- `picard/sam/SamAlignmentMerger.java`: `SamAlignmentMerger.getQuerynameSortedAlignedRecords:207-281`
- `picard/sam/markduplicates/CheckDuplicateMarking.java`: `CheckDuplicateMarking.doWork:77-98`
- `picard/sam/markduplicates/EstimateLibraryComplexity.java`: `EstimateLibraryComplexity.doWork:436-611`
- `picard/sam/markduplicates/MarkDuplicates.java`: `MarkDuplicates.buildSortedReadEndLists:475-641`,
  `MarkDuplicates.sortIndicesForDuplicates:719-745`
- `picard/sam/util/SamComparison.java`: `SamComparison`
- `picard/util/IntervalListToBed.java`: `IntervalListToBed.doWork:75-88`
- `picard/util/SequenceDictionaryUtils.java`: `SequenceDictionaryUtils.makeSortingCollection:184-196`
- `picard/vcf/LiftoverVcf.java`: `LiftoverVcf.doWork:304-515`
- `picard/vcf/SortVcf.java`: `SortVcf`

**Rust.**
- `crates/core/src/helpers/hts_records3.rs`: `QuerySorter::configured`
- `crates/core/src/picard/analysis/collect_umi_prevalence_metrics.rs`: `CollectUmiPrevalenceMetrics::doWork`
- `crates/core/src/picard/analysis/replicates/collect_independent_replicate_metrics.rs`: `Collector::collect`
- `crates/core/src/picard/annotation/sort_gff.rs`: `SortGff::doWork`
- `crates/core/src/picard/arrays/gtc_to_vcf.rs`: `GtcToVcf::doWork`
- `crates/core/src/picard/illumina/sorted_basecalls_converter.rs`: `TileProcessor::createSortingCollection`
- `crates/core/src/picard/sam/markduplicates/estimate_library_complexity.rs`: `EstimateLibraryComplexity::doWork`
- `crates/core/src/picard/sam/markduplicates/mark_duplicates.rs`: `EndSorter::new`, `MarkDuplicates::sortIndicesForDuplicates`
- `crates/core/src/picard/sam/markduplicates/simple_mark_duplicates_with_mate_cigar.rs`:
  `SimpleMarkDuplicatesWithMateCigar::run`, `SimpleMarkDuplicatesWithMateCigar::getDuplicateSetIterator`
- `crates/core/src/picard/sam/revert_sam.rs`: `RevertSamSorter::new`
- `crates/core/src/picard/sam/sam_alignment_merger.rs`: `SamAlignmentMerger::newWithStrategy`
- `crates/core/src/picard/sam/util/sam_comparison.rs`: `Duplicates::new`, `Duplicates::sets`
- `crates/core/src/picard/util/interval_list_to_bed.rs`: `IntervalListToBed::getSortedIntervals`
- `crates/core/src/picard/util/sequence_dictionary_utils.rs`: `SequenceDictionaryUtils::makeSortingCollection`
- `crates/core/src/picard/vcf/sort_vcf.rs`: `Sorter::new`, also for LiftoverVcf, `SortVcf::sortInputs`

**Compared with.** Java. Processors: the same number on both sides. Stringency: any. Heap: the same on both sides.

**Claim.** This is every place in Picard and HTSJDK that sorts with `SortingCollection` or `SortingLongCollection`. There is no other
parallel sort: the parallel streams of `AdapterMarker` and `UnsortedBasecallsConverter` do not sort. Entries that compare equal have
the order of Picard, or their order does not reach the output. No output depends on `RUPICARD_WORK_MEMORY` or `RUPICARD_THREADS`.

**Premises.**

1. The merge prefers the earlier run. [entry: EQH-SORTED-RUNS]
2. The order of equal entries in a run is a function of the entries and of the number of processors. [entry: EQH-EQUAL-RECORDS]
3. Only `run_length`, `run_length_for_ties` and `RunLength` give a run another length than Picard. [entry: EQP-RUN-LENGTH]
4. A comparator that subtracts two positions keeps its contract for all entries whose positions are not negative, because the
   difference of two such ints does not overflow. [java: picard/annotation/SortGff.java: SortGff.FeatureComparator.compare:109-116]
   [java: htsjdk/variant/variantcontext/VariantContextComparator.java: VariantContextComparator.compare:83-90]
5. `withJava17RunSort` and `newFallible` repeat the sort and the merge of Java for any comparator. `withJava17RunSortIf` and
   `withJava17KeySortIf` do so for each run with an entry for which their test is true, and for the merge after such a run.
   [entry: EQH-EQUAL-RECORDS] [entry: EQH-SORTED-RUNS]

| Collection | Commands | Equal entries can differ in | Run length | Result |
| --- | --- | --- | --- | --- |
| `SAMFileWriterImpl.alignmentSorter`, coordinate | All that write a BAM, SAM or CRAM file in an order that the input does not have | CIGAR, bases, qualities, tags | MAX_RECORDS_IN_RAM | Picard's |
| The same, queryname | The same | Position, CIGAR, mate, bases, qualities, tags. HI is compared | MAX_RECORDS_IN_RAM | Picard's |
| The same, duplicate | SortSam | All but library, position, orientation, score, name and number in the pair | MAX_RECORDS_IN_RAM | Picard's |
| Mates by query name | FixMateInformation, RevertOriginalBaseQualitiesAndAddMateCigar, RevertSam with SANITIZE, CheckDuplicateMarking | As for queryname | MAX_RECORDS_IN_RAM | Picard's |
| Alignments by query name | MergeBamAlignment, if they are not in this order | As for queryname | 500,000 | Picard's |
| Merged records by coordinate | MergeBamAlignment | As for coordinate | MAX_RECORDS_IN_RAM | Picard's |
| `DuplicateSetIterator` | SimpleMarkDuplicatesWithMateCigar, UmiAwareMarkDuplicatesWithMateCigar, CollectUmiPrevalenceMetrics, CollectIndependentReplicateMetrics | As for duplicate | MAX_RECORDS_IN_RAM | Picard's |
| `SamComparison` | CompareSAMs with LENIENT_DUP | As for duplicate | MAX_RECORDS_IN_RAM | Picard's |
| Variants | SortVcf, LiftoverVcf, GtcToVcf | Everything but contig and start | MAX_RECORDS_IN_RAM | Picard's |
| Features | SortGff | Everything but contig and start | `nRecordsInMemory` | Picard's |
| Intervals | IntervalListToBed | Nothing that is written: contig, start, end, strand and name are compared | 500,000 | One order only |
| Clusters by read name | IlluminaBasecallsToFastq and IlluminaBasecallsToSam with SORT | Everything but the read name, if two clusters have the same rounded location | MAX_RECORDS_IN_RAM / NUM_PROCESSORS / number of barcodes, at least 1 | Picard's |
| Read pairs | EstimateLibraryComplexity | Everything behind the first MIN_IDENTICAL_BASES bases | Picard's on three or more processors or if MAX_RECORDS_IN_RAM is given, otherwise the working memory | Picard's, see EQP-RUN-LENGTH |
| Read ends, pairs | MarkDuplicates | Read group, score, orientation for optical duplicates, in queryname order | Picard's on three or more processors once a read name has two pairs, otherwise the working memory | Picard's, see EQP-READ-ENDS-SORTER |
| Read ends, fragments | MarkDuplicates | Read group, score, in queryname order | Working memory | The order does not reach the output |
| Representative reads | MarkDuplicates with TAG_DUPLICATE_SET_MEMBERS | Set, in queryname order | Picard's on three or more processors in queryname order, otherwise the working memory | Picard's |
| Duplicate and optical indexes | MarkDuplicates | Nothing: a long | Working memory | One order only |
| Sequence names | None | Nothing: a string | Working memory | One order only |

**Argument.** On one or two processors the sort of a run is stable, and with the merge of premise 1 the run length has no influence.
On three or more, by 2 the runs decide. If the run length is Picard's formula for the same arguments and heap, the runs are the same.
By 3 the last seven rows are the only ones that need an argument of their own, in the entries that they name.

For SortVcf the header comparator has already checked that the contig lines have distinct names and indices.
Each index is nonnegative. A key contains that index and a nonnegative start, so by 4 its order and equality
are those of the comparator. Premise 2 applies to keys as well. A negative start or an unknown contig
returns no key, leaving the entire run to the original comparator, including its errors. Merges still use that comparator.

All this is for a comparator that does not contradict itself. One that subtracts two positions 2^31 or more apart can do so, and
then only the steps of Java give the order of Java. The BAM writer, the mates and alignments by query name, `DuplicateSetIterator`
and `SamComparison` always take these steps by 5, unless keys without such a contradiction sort the run (EQH-EQUAL-RECORDS). The
collections of variants, features and merged records test for a start below 0. By 4 that finds every run whose comparisons can
contradict each other. The read ends of MarkDuplicates watch the range of their fields, see EQP-READ-ENDS-SORTER. An interval has
no start below 1, and the remaining rows compare names, bases or the numbers of reads.

**Limits.** Those of the entries above. The comparator for duplicates throws if a pair lacks its MC tag. On three or more processors
Picard then may not end, see [Picard does not end](KNOWN-CONDITIONS.md#picard-does-not-end). If several files are merged, the order
in which the records reach the sort can vary in Picard itself, see [KNOWN-CONDITIONS.md](KNOWN-CONDITIONS.md). The comparator for
query names is not a preorder if some paired records are marked as neither the first nor the second read, or as both. Sorts without
a `SortingCollection` are not a subject of this entry.

**Tests.** `equal_intervals_give_the_same_line`, for the row of the intervals. `sort_keys_follow_header_order_and_keep_ties_across_spills`
covers SortVcf, including the first comparison of a missing contig. The comparison of the other rows needs Java.

**Evidence.** Against Picard on 1, 2, 3, 4, 8 and 16 processors, most with 100,003 records of few keys in one run and in runs of 20,000
to 40,000: every row but the clusters, for which only the formula of the run length was compared, and the sequence names.
With half of the positions negative, 162 files of 12 to 9,000 entries on 8 processors, in one run and in runs of 17, for SortVcf,
SortGff, SortSam by coordinate and as duplicate, SimpleMarkDuplicatesWithMateCigar and UmiAwareMarkDuplicatesWithMateCigar: 144 had
the same order and 6 the same failure. In 12 of 9,000 entries Picard had not ended after 90 seconds, and RuPicard failed.
Without MC tags, 7 files of 8,000 to 20,002 records with SimpleMarkDuplicatesWithMateCigar, 4 of them also with
UmiAwareMarkDuplicatesWithMateCigar and CollectUmiPrevalenceMetrics: the same record was named in all 27 runs on one or two
processors and in 6 on four. In the other 9 on four, Picard had not ended after 60 seconds, and RuPicard failed.

## MarkDuplicates

### EQP-PAIRED-FRAGMENTS Fragments of pairs only

**Java.**
- `picard/sam/markduplicates/MarkDuplicates.java`: `MarkDuplicates.generateDuplicateIndexes:746-804`,
  `MarkDuplicates.markDuplicateFragments:961-984`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/mark_duplicates.rs`: `EndSorter::prune_paired_fragments`

**Compared with.** The same method without this call. Processors: any. Stringency: any.

**Claim.** `generateDuplicateIndexes` makes the same calls of `addIndexAsDuplicate` in the same order with and without
this call.

**Premises.**

1. There are no barcodes and no flow mode. Then the loop that ends in `markDuplicateFragments` is the only reader of the
   fragments. [branch: MarkDuplicates::generateDuplicateIndexes]
2. No overflow has occurred, so the order is total up to equal entries. [branch: EndSorter::prune_paired_fragments]
   [entry: EQP-READ-ENDS-SORTER]
3. Nothing has been spilled. The filter runs before the entries are sorted and keeps their order.
   [entry: EQH-SORTED-RUNS]

**Argument.**

- A group is what `areComparableForDuplicates` joins without read 2. It has one coordinate of read 1, so it falls into
  one slot and is kept or dropped whole.
- A slot is dropped only if it holds no unpaired end. In a group of paired ends only, `markDuplicateFragments` marks
  nothing.
- The slot of the first end is kept, so no fragments remain only if there were none. In that case Java passes the last
  group of pairs to `markDuplicateFragments`.

**Limits.** None beyond the premises. Whether it runs depends on the run length, but by the claim that has no effect.

**Tests.** `short_cuts_of_the_first_pass_change_nothing`

### EQP-COMPACT-READ-ENDS Compact read ends

**Java.**
- `picard/sam/markduplicates/MarkDuplicates.java`: `MarkDuplicates.buildSortedReadEndLists:475-641`,
  `MarkDuplicates.buildReadEnds:660-713`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/mark_duplicates.rs`: `MarkDuplicates::buildSortedReadEndLists`,
  `MarkDuplicates::finish_pair`

**Compared with.** The arm of the same loop for a full record, which follows Java. Processors: any. Stringency: SILENT.

**Claim.** For a record in compact form, one pass of the loop leaves the same state as for the full record. The state is
`fragments`, `pairs`, `disk`, the program groups in `pg_ids_seen` and `programs`, `library_id_generator`,
`optical_duplicate_finder.parser` with its flag for the one warning, the progress logger, and `index`. An error is the
same and appears at the same record.

**Premises.**

1. Coordinate order, SUM_OF_BASE_QUALITIES, no barcodes, no flow mode. [branch: MarkDuplicates::buildSortedReadEndLists]
2. The compact form has the values of the record. [entry: EQH-READ-END-PROJECTION]
3. Compact records come only under SILENT [entry: EQH-READ-END-PROJECTION], and only from one local BAM file without an
   assumed order. [branch: AbstractMarkDuplicatesCommandLineProgram::open_first_pass]

**Argument.** Line by line for a record that has a compact form:

- The value of PG, or null without the tag, is added to the program groups unless it was the last one added or is known
  already. The full arm reads it from such a record with the same `scalar_ids`.
- The record is mapped and primary, so it is neither skipped nor the end of the loop. `previous` and `duplicate_index`
  are used in queryname order only.
- `buildReadEnds`: the index is that of the record. The CIGAR has no clipping, so the coordinate is POS on the forward
  strand and POS + length - 1 on the reverse strand. The score is the sum of the qualities. The mate is mapped, so
  read 2 gets the reference of the mate, which is the same. Library, location and number of the read group come from the
  same functions with the same arguments.
- The read group exists, so `getReadGroup` is not null. The key of the pair is its id followed by the read name.
- The map is asked for the reference of the record. A pair is completed by `finish_pair` in both arms. Otherwise the end
  is stored under the reference of the mate, which is the same.
- A compact record cannot fail to decode. The parser of the read name can fail, with the same name.
- The progress logger counts one record in both arms. It gets the reference name, the alignment start and the read name,
  which are those of the record by 2. The read name is only handed over for a record that prints a line, see EQP-PROGRESS.

**Limits.** The claim is about two arms of this program and the ordinary reader of RuHTSJDK, see EQP-PACKED-SCAN.

**Tests.** `short_cuts_of_the_first_pass_change_nothing`

### EQP-TAGS-IN-PLACE Tags written in place

**Java.**
- `picard/sam/markduplicates/MarkDuplicates.java`: `MarkDuplicates.doWork:256-451`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/mark_duplicates.rs`: `MarkDuplicates::doWork`

**Compared with.** Java. Processors: any. Stringency: SILENT, else the ordinary calls are made.

**Claim.** For every output record, the bytes that are written are those after Java's calls `setAttribute("DT", null)`,
`setAttribute("DT", type)` if a type is set, and `setAttribute("PG", chained id)`. The metrics are the same.

**Premises.**

1. `direct_tags` holds: CLEAR_DT, a chained id for records without PG (`new_pg`), BAM output, coordinate order, no
   barcodes, no flow mode and no TAG_DUPLICATE_SET_MEMBERS. So Java sets no other tag. [branch: MarkDuplicates::doWork]
2. The library either inserts all tags as Java's calls would, or refuses and changes nothing. [entry: EQH-TAG-EDITS]
3. The flags are written from the field of the record. [entry: EQH-RECORD-OUTPUT]

**Argument.**

- *Refused.* The record is unchanged, and the ordinary calls follow.
- *Accepted.* DT is absent, so clearing it changes nothing. PG is absent, so the chained id is the one for null. The
  order of the calls for DT and PG does not matter, because the list is ordered by the key.
- The duplicate flag may be set after the edit. By premise 3 it is still written.
- With TAGGING_POLICY=DontTag, the default, `try_stage_bam_program` inserts the program before the duplicate flag and the
  metrics are known. Nothing reads PG in between. A record that is then left out is dropped.
- The metrics need the library. It comes from the RG that the same walk over the tags has found, through
  `library_for_group`, as in the ordinary path.

**Limits.** None beyond the premises.

**Tests.** `short_cuts_of_the_first_pass_change_nothing`

### EQP-ELC-KEYS Keys for the pairs of EstimateLibraryComplexity

**Java.**
- `picard/sam/markduplicates/EstimateLibraryComplexity.java`: `PairedReadComparator.compare:385-399`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/estimate_library_complexity.rs`: `PairedReadComparator::key`,
  `EstimateLibraryComplexity::doWork`

**Compared with.** `PairedReadComparator::compare`, which follows Java. Processors: any. Stringency: any.

**Claim.** The collection has the order that it has with the comparator, including the order of pairs that compare equal. Its
temporary files have the bytes that the codec writes, for every number of threads.

**Premises.**

1. If `key` gives numbers for two pairs, they compare like the pairs. [test: keys_compare_like_the_comparator]
2. `sort_runs_by_key` sorts a run by the keys as the collection sorts it with a comparator that compares alike, and by the
   comparator if a pair of the run has no key. [entry: EQH-EQUAL-RECORDS]
3. Every pair in the collection has at least MIN_IDENTICAL_BASES bases in both reads. [code: EstimateLibraryComplexity::passesQualityCheck]
4. What the codec writes for a pair, and whether it fails, depends only on the pair. [code: PairCodec::encode]
5. If the pool encodes the pairs with such a function, the file has the bytes of the codec. A failure is the one of the codec.
   [entry: EQH-SPILL-POOL]

**Argument.** Java compares the first MIN_IDENTICAL_BASES bytes of the first read one by one, then those of the second, as signed
numbers, and the first difference decides. The key has a digit for each of these bytes, the first byte in the highest place. With
at most 5 bases a digit has 6 bits, and only bytes from 64 to 127 have one, in their order. With at most 16 it has 2 bits, and only
A, C, G and T have one, again in their order. The digits take 60 and 64 bits at most, so none is lost. Numbers of the same count of
digits compare like the digits from the highest on. The merge of the runs uses the comparator.

`encode_in_pool` gets a function that calls the codec for one pair and always returns true, which is right by 4.

**Limits.** None. A run with another byte, N in upper case with more than 5 bases for example, or a value above 16, takes
the comparator.

**Tests.** `keys_compare_like_the_comparator`

**Evidence.** Two files of 60,000 pairs, one with N and other bytes among the first bases, runs of 10,000 pairs, 5, 8 and 20
identical bases, one and eight processors: the metrics of Picard. The same message as Picard when a temporary file cannot grow.

### EQP-ELC-HASHES Reads by hash in one table

**Java.**
- `picard/sam/markduplicates/ElcHashBasedDuplicatesFinder.java`: `ElcHashBasedDuplicatesFinder.getSimilarReads:93-105`,
  `ElcHashBasedDuplicatesFinder.populateDupCandidates:111-127`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/elc_hash_based_duplicates_finder.rs`: `ReadsByHash`

**Compared with.** A map from each hash to the list of its reads, with a set for the reads that a search has found. Processors: any.
Stringency: any.

**Claim.** `getSimilarReads` finds the reads that Java finds, each once, in the order in which the loop over the hashes of the
pattern meets them for the first time.

**Premises.**

1. Every read of `slots` is an index of `rows`, and no read is in it twice. [code: EstimateLibraryComplexity::splitByLibrary]
2. A search is made only for reads of `slots`, so each of its hashes has a list. [code: ElcHashBasedDuplicatesFinder::searchDuplicates]

**Argument.** Java appends each read to the list of each of its hashes, in the order of the reads and, within a read, of its hashes.
`populateDupCandidates` makes the same steps backwards and puts each entry before those that its list has, so the chain of a hash
has the order of Java's list. The second entry of a chain is missing exactly if the list has one element. `seen` has for each
read the number of the last search that found it, and each search has a number of its own above 0, so a read is new in a search
exactly if the numbers differ.

**Limits.** Java's set is a `HashSet` of objects without `hashCode`, so the order in which Java looks at the reads can vary between
runs, and with it the number of optical duplicates, see [KNOWN-CONDITIONS.md](KNOWN-CONDITIONS.md). The order here is one of
those that Java can have.

**Tests.** `candidates_come_in_the_order_of_picards_lists`

## Reading and changing records

### EQP-PACKED-SCAN Packed scan

**Java.**
- `picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java`:
  `AbstractMarkDuplicatesCommandLineProgram.openInputs:237-268`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/util/abstract_mark_duplicates_command_line_program.rs`:
  `AbstractMarkDuplicatesCommandLineProgram::open_first_pass`

**Compared with.** The ordinary reader of RuHTSJDK. Processors: any. Stringency: any.

**Claim.** After `prepare_packed_bam_scan`, in the first pass of MarkDuplicates, the reader returns the same records as without this
call, or their compact read ends, and the same first error at the same call of `next`. It writes the same messages in the same order.

**Premises.**

1. Under STRICT and LENIENT both readers validate a record completely, with all errors and messages, before they decode the
   rest of it. The call changes nothing in the validation. [entry: EQH-DEFERRED-FIELDS]
2. The reader is used for one pass from the first record. Nobody queries it or asks for a file position.
   [code: AbstractMarkDuplicatesCommandLineProgram::open_inputs]
3. The input is a local file that does not change. [assumed: another program could write to it]
4. A field that stays packed cannot fail later. [entry: EQH-DEFERRED-FIELDS]
5. A compact read end has the values of the record. [entry: EQH-READ-END-PROJECTION]

**Argument.** The first pass decodes eagerly: an ordinary reader decodes all fields of record `k + 1` before it returns record `k`. The
packed scan leaves the fields as they are if by 4 none of them can fail, and otherwise decodes them at the same point. So a damaged
field gives its error at the same call, and the first use of a field cannot fail.

**Limits.** Where the ordinary reader of RuHTSJDK differs from HTSJDK, the packed scan differs in the same way.

**Tests.** `short_cuts_of_the_first_pass_change_nothing`

**Evidence.** Damaged input with 1, 2, 4, 8 and 16 processors.

### EQP-WRITE-RECORDS Output of a loop over records

**Java.**
- `picard/sam/CleanSam.java`: `CleanSam.doWork:70-103`
- `picard/sam/markduplicates/MarkDuplicates.java`: `MarkDuplicates.doWork:256-451`
- `picard/sam/markduplicates/MarkDuplicatesWithMateCigar.java`: `MarkDuplicatesWithMateCigar.doWork:118-194`

**Rust.**
- `crates/core/src/helpers/hts_records.rs`: `AlignmentIo::write_records`, `OnInputError`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** `write_records` leaves the files and returns the error of a Java loop that calls `addAlignment` for each
record and then `close`. `OnInputError` says what Java does if the loop ends with an exception: MarkDuplicates uses
try-with-resources, so the writer is closed. The other two leave the writer open, and the bytes in its buffers
are lost.

**Premises.**

1. The writer can notice the failure of an earlier write late, but `settle` returns it. [entry: EQH-BGZF-POOL]
2. A writer that is dropped does not write its buffer. [code: PendingBam] [test: a_failed_command_leaves_a_closed_or_an_abandoned_file]

**Argument.** `settle` comes before an error of the loop is returned: in Java the write fails first, so its exception ends
the loop. After an error the writer is closed or dropped as in Java. The error of the loop is returned even if closing
fails too, as with try-with-resources, where the second one is only added as suppressed.

**Limits.** Those of EQH-BGZF-POOL.

**Tests.** `a_failed_command_leaves_a_closed_or_an_abandoned_file`

### EQP-CLEAR-ATTRIBUTES Attributes to clear

**Java.**
- `picard/sam/RevertSam.java`: `RevertSam.revertSamRecord:406-472`

**Rust.**
- `crates/core/src/picard/sam/revert_sam.rs`: `RevertSam::revertSamRecord`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** The record is the same after the loop over ATTRIBUTE_TO_CLEAR with binary tags as after Java's loop, and so is
what is written for it.

**Premises.**

1. Every name in ATTRIBUTE_TO_CLEAR is a valid tag. Otherwise there is no list, and the loop runs and fails as in Java.
   [branch: RevertSam::revertSamRecord]
2. Removing an absent tag from a record whose tags are decoded changes nothing.
   [java: htsjdk/samtools/SAMRecord.java: SAMRecord.setAttribute:1596-1616]

**Argument.** The first removal is always made. It decodes the tags and gives up the encoded form, whether or not the tag is
present. After that, by premise 2, the other removals matter only if one of the tags is present. In that case all are made,
in the order of the list.

**Limits.** None.

**Tests.** `tags_are_cleared_like_by_the_loop_over_their_names`

**Evidence.** RevertSam with and without tags to clear against Picard.

### EQP-EAGER-SCALARS Checked tags in the mate CIGAR commands

**Java.**
- `picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java`: `AbstractMarkDuplicatesCommandLineProgram.openInputs:237-268`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/util/abstract_mark_duplicates_command_line_program.rs`: `AbstractMarkDuplicatesCommandLineProgram::openInputs`

**Compared with.** Ordinary eager BAM reading. Processors: any. Stringency: any.

**Claim.** The three duplicate markers with mate CIGAR receive the same records in the same order, with errors
and warnings at the same read, when the reader keeps checked scalar tags together.

**Premises.**

1. The method opts in only where the caller asks for eager decoding, as the three commands do. MarkDuplicates opens its first pass
   with `open_first_pass` and does not decode the second one eagerly.
   [code: AbstractMarkDuplicatesCommandLineProgram::openInputs, AbstractMarkDuplicatesCommandLineProgram::open_first_pass]
2. The eager check preserves field values and the point of failure. [entry: EQH-EAGER-SCALARS]

**Argument.** The choice affects only the representation of scalar fields. The input order, lookahead,
merge translation, keys, comparisons and record ordinals do not depend on the addresses of tag nodes.
Spilling and final emission both see the eager record without its original variable block.

**Limits.** No statement about the identity of internal tag nodes.

**Tests.** None of its own. The records are compared by `kept_scalar_tags_are_those_of_the_list` in RuHTSJDK.

**Evidence.** 1,200 random commands of the three markers against Picard with 1, 2, 4 and 8 processors, one in eight with a damaged
file: tags of all types in any order, integers wider than they need, more than 16 tags, a key twice, a long CIGAR in the tag CG. All
results and messages were equal. With the tags left in the order of the file 90 of 228 commands differed.

### EQP-MATE-SINGLETON Singletons in the mate CIGAR queue

**Java.**
- `picard/sam/markduplicates/util/MarkQueue.java`: `MarkQueue.add:256-370`
- `picard/sam/markduplicates/MarkDuplicatesWithMateCigarIterator.java`: `MarkDuplicatesWithMateCigarIterator.tryPollingTheToMarkQueue:572-607`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/util/mark_queue.rs`: `MarkQueue::add`
- `crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar_iterator.rs`: `MarkDuplicatesWithMateCigarIterator::tryPollingTheToMarkQueue`

**Compared with.** Creating a location set at insertion. Processors: any. Stringency: any.

**Claim.** In the private queue of the iterator, a paired mapped end with a mapped mate can
stand for its own singleton until a collision or removal, preserving duplicate flags, output
order, optical duplicate counts and messages.

**Premises.**

1. Only this iterator opts in. No caller changes the location or observes the set between
   insertion and the next comparison. [code: MarkQueue::new, MarkDuplicatesWithMateCigarIterator::new]
2. The first insertion into an empty set for a real end reads only its coordinates, group and
   library, which cannot fail for these ends. [code: PhysicalLocationForMateCigarSet::add, ReadEnds::getReadGroup, ReadEnds::getLibraryId]
3. On a list of length one the finder returns a false flag before logging or comparisons.
   [code: OpticalDuplicateFinder::findOpticalDuplicates]

**Argument.** Both queues insert the same handle under the same key. On the first collision the
deferred set gets that same handle and a snapshot of the same coordinates before any comparison,
replacement or insertion of a second handle. From then on both queues have the same members in the
same order. Without a collision, polling still does the same ordinal updates and first-end test.
For a first end, one member and zero optical duplicates increment exactly the two size-one bins.
For any other end the set would have been discarded.

**Limits.** The private representation is valid only until the iterator releases or expands the end.
Queues constructed for other users still expose a live set.

**Tests.** `an_end_without_a_set_stands_for_a_set_of_itself`

**Evidence.** 600 random commands of MarkDuplicatesWithMateCigar against Picard with 1, 2, 4 and 8 processors, with few places and few
tiles, so that many ends meet. All results and messages were equal. They differ if a singleton is not counted (64 of 113 commands) or
if the first end is missing in the set that is made later (33).

### EQP-NAME-WARNING Single-field read names after a warning

**Java.**
- `picard/sam/util/ReadNameParser.java`: `ReadNameParser.readLocationInformation:83-133`

**Rust.**
- `crates/core/src/picard/sam/util/read_name_parser.rs`: `ReadNameParser::readLocationInformation`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** Once the default parser has warned, rejecting a name without a colon preserves the result,
target coordinates, successful-name cache and messages.

**Premises.**

1. The parser uses the default scan, has already warned and the name has no colon.
   [branch: ReadNameParser::readLocationInformation]
2. Only five or seven fields can update the target. A successful scan overwrites all three scratch values.
   [code: ReadNameParser::last_fields, ReadNameParser::readLocationInformation]

**Argument.** There is at most one field. Parsing it either fails with a caught number error or returns
too few fields. Both paths return false with no further warning. The cache lookup still precedes this
test and the cache changes only on success.

**Limits.** The private scratch array can differ after a failure. No successful scan reads those old values.

**Tests.** `only_successful_reads_replace_the_cached_target_coordinates`

### EQP-MATE-CIGAR Mate CIGAR inside the reference

**Java.**
- `picard/sam/AbstractAlignmentMerger.java`: `AbstractAlignmentMerger.createNewCigarIfMapsOffEndOfReference:988-1009`,
  `AbstractAlignmentMerger.createNewCigarsIfMapsOffEndOfReference:1017-1044`

**Rust.**
- `crates/core/src/picard/sam/abstract_alignment_merger.rs`: `AbstractAlignmentMerger::createNewCigarsIfMapsOffEndOfReference`

**Compared with.** The rest of the method, which is Java's. Processors: any. Stringency: SILENT for the shortcut, otherwise the
rest of the method runs.

**Claim.** If the method returns early, the rest would have changed nothing and could not have failed. CleanSam, MergeBamAlignment
and RevertOriginalBaseQualitiesAndAddMateCigar use it.

**Premises.**

1. The record is paired and its mate is mapped. [branch: AbstractAlignmentMerger::createNewCigarsIfMapsOffEndOfReference]
2. `pending_mate_match_length` returns `n` only if the tags are still encoded, MC is the first of them, a string `nM` with `n > 0`,
   and `scalar_ids` accepts the block: at most 16 complete tags with different keys, no array, no CG.
   [entry: EQH-READ-END-PROJECTION] [test: the_shortcut_for_a_mate_cigar_agrees_with_the_method]
3. The reference of the mate is in the header, and start + `n` - 1 is not beyond its end, in 32-bit arithmetic.
   [branch: AbstractAlignmentMerger::createNewCigarsIfMapsOffEndOfReference]

**Argument.** `hasMateCigar` is true by 1 and 2, and the mate CIGAR is `nM`, whose reference length is `n`. So the alignment end of
the mate is start + `n` - 1. By 3 the overhang is not positive, and Java returns no new CIGAR. With SILENT, `getMateCigar` does not
validate. By 2 the tags can be decoded without an error, and the tag MC keeps its text.

**Limits.** After the early return the tags are still encoded. The output of a record does not depend on that (EQH-RECORD-OUTPUT).

**Tests.** `the_shortcut_for_a_mate_cigar_agrees_with_the_method`

### EQP-MATE-PAIRS Mate information of ordinary pairs

**Java.**
- `htsjdk/samtools/SamPairUtil.java`: `SetMateInfoIterator.advance:484-551`, `SamPairUtil.setMateInfo:239-313`
- `picard/sam/FixMateInformation.java`: `FixMateInformation.doWork:131-282`

**Rust.**
- `crates/core/src/helpers/hts_records3.rs`: `fix_mates_for_output`, `MateSpill`
- `crates/core/src/helpers/hts_records.rs`: `AlignmentIo::mate_sort_writer`

**Compared with.** `SetMateInfoIterator` and the ordinary codec and writer, which are Java's. Processors: any. Stringency: SILENT
for the shortcut, otherwise the ordinary path runs.

**Claim.** `fix_mates_for_output` with `packed` emits the records that it emits without it, in the same order and with the same
encoded form, returns the same count, and fails at the same record. The runs of the sort and the output of `mate_sort_writer` have
the same bytes as with the ordinary writer.

**Premises.**

1. The shortcut takes a group of exactly two records with one name. Both are paired, neither is secondary or supplementary, one is
   only first and the other only second of the pair. [branch: fix_mates_for_output]
2. `setMateInfoForBamOutputWithBuffer` leaves both records in the state of `setMateInfo`. [entry: EQH-MATE-TAGS]
3. A record comes back from a packed run as from the ordinary codec, with its fields still encoded. [entry: EQH-SORTED-RUNS]
4. The order of the records in a run is that of the comparator. [entry: EQH-SORT-KEYS]
5. `packed` is set only for one regular BAM file as input, SILENT, and a BAM file as output that does not exist yet.
   [code: FixMateInformation::doWork]

**Argument.** `advance` collects the records with the name of the first one. For a group as in 1 it finds one first and one second
primary record, calls `setMateInfo` for them and adds two to the count if it writes mate CIGARs. There is no supplementary record to
update. Then it hands out the records in the order of the input. The shortcut does the same. The group is read completely, with the
record behind it, before any record is emitted, in both forms.

**Limits.** None.

**Tests.** `ordinary_pairs_get_the_mate_information_of_the_iterator`

### EQP-FASTQ-MATES The first unmatched mate

**Java.**
- `picard/sam/SamToFastq.java`: `SamToFastq.handleRecord:298-335`

**Rust.**
- `crates/core/src/picard/sam/sam_to_fastq.rs`: `PendingMates`, `SamToFastq::handleRecord`

**Compared with.** The map of unmatched reads in `handleRecord`. Processors: any. Stringency: any.

**Claim.** The same records pair in the same order and the same number of unmatched records remain at the end.

**Premises.**

1. Each insertion follows an unsuccessful removal by the same name. The name has already passed the
   checked getter and the stored read keeps that name. [code: SamToFastq::handleRecord]
2. Both locations use the same key, including the empty string for an absent name. [code: PendingMates]

**Argument.** Initially both locations are empty. On a miss the record occupies the free slot or enters
the map. By 1 the two sets of names remain disjoint. By 2 a hit removes exactly the record with that
key from their union. Its size is the sum of the two sizes. Neither the order of the map nor the choice
of location reaches a writer.

**Limits.** The slot is private to the pairing loop. No assumption about input order is needed.

**Tests.** `pending_mates_match_the_name_map`

### EQP-ASCII-FASTQ FASTQ records from bytes

**Java.**
- `picard/sam/SamToFastq.java`: `SamToFastq.writeRecord:363-415`
- `htsjdk/samtools/fastq/FastqEncoder.java`: `FastqEncoder.write:63-81`

**Rust.**
- `crates/core/src/picard/sam/sam_to_fastq.rs`: `Writer::write_ascii`, `Scratch::format_ascii`

**Compared with.** The rest of `writeRecord`, which is Java's. Processors: any. Stringency: any.

**Claim.** If `write_ascii` returns true, it has written the bytes that the rest of `writeRecord` writes. If it returns false or an
error, it has written nothing, and an error is the first one of the rest.

**Premises.**

1. No clipping attribute is set. [code: SamToFastq::writeRecord]
2. The bases are ASCII and not empty, there are as many qualities as bases, and no quality is above 93. The number of bases to trim
   lies between 0 and the length, and the maximum is not negative. [branch: Scratch::format_ascii]
3. `reverseComplementInPlace` maps each base alone, so the part of the reversed sequence is the reversed part.
   [java: htsjdk/samtools/util/SequenceUtil.java: SequenceUtil.reverseComplement:924-926]

**Argument.** With 1 and 2 the strings of Java hold one character for each base and each quality + 33. Java reverses, cuts off
`basesToTrim` at the start, then the end behind the quality trim point, at least one base being kept, and then the end behind the
maximum. Each step keeps an interval of the read. `write_ascii` computes the lengths in the same order and copies the last interval.
On the negative strand an interval from `start` in reading direction is the interval that ends at length - `start` in the stored
one. The trim point is looked for in the qualities in reading direction, without those cut off at the start. If nothing is left
after the start, the length stays 0, as in Java, where the point 1 is not below 0. The quality header is empty.

**Limits.** A failed write is noted and reported when the file is closed, as `write` does.

**Tests.** `bytes_and_strings_give_the_same_fastq_record`

### EQP-BAM-PROJECTION Ordered BAM projections

**Java.**
- `picard/sam/util/SamComparison.java`: `SamComparison.compareAlignmentsAndCatalogDuplicateMarkingDifferences:158-184`, `SamComparison.compareCoordinateSortedAlignments:186-275`
- `picard/analysis/CollectJumpingLibraryMetrics.java`: `CollectJumpingLibraryMetrics.doWork:109-224`, `CollectJumpingLibraryMetrics.getOutieMode:230-263`
- `picard/sam/SamToFastq.java`: `SamToFastq.doWork:195-239`

**Rust.**
- `crates/core/src/helpers/bam_projection.rs`: `Scan`, `Scan::fill`, `Scan::next`
- `crates/core/src/picard/sam/util/sam_comparison.rs`: `Alignment`, `Primary::advance`, `SamComparison::compareCoordinateSortedAlignments`
- `crates/core/src/picard/analysis/collect_jumping_library_metrics.rs`: `Observation`, `CollectJumpingLibraryMetrics::observe`, `CollectJumpingLibraryMetrics::getOutieMode`

**Compared with.** The ordinary iterators and their sequential consumers. Processors: any. Stringency: any.

**Claim.** The caller sees each required field and failure at the same position in the input.
The same pairs contribute to comparison metrics and to both passes of the jumping library calculation.

**Premises.**

1. Only a regular synchronous BAM under STRICT or SILENT can give a batch. Its successor is read
   before exposing its last row. [entry: EQH-BAM-METRIC-BATCH]
2. A projection uses read-only fields and returns its result, including errors, without printing.
   Complete frames produce no warnings under these policies. [code: Scan::fill]
3. A name can be needed only later, or never. A record with no readable name and one needed for
   duplicate sorting retain their complete representation. [code: Primary::advance]
4. No external changes to the input during a scan. [assumed: private scan contract]

**Argument.** The first ordinary row gives a reference index to try. A miss consumes nothing and
the caller drains the preceding jobs before the next ordinary read. A job stores one projection per
visited row. The scratch space of a job is private. No result borrows it, and each
formatting call clears the buffers it uses. The ordered consumer first exhausts the successful prefix, releasing any boundary
messages before its final row or terminal reader error. A consumer error or stop discards all later
results. For comparisons each reader advances independently, so this argument applies even when
one reader runs far ahead of the other. Name, pair bits, reference name, position, mapping quality,
unmapped and duplicate flags determine the ordinary comparisons. An equal key removed from a
singleton position group leaves an empty group. Any further rights at that position go into the
same saved map, in order. All other groups use the original insertion and replacement rules.
Only the caller constructs and shares comparison keys. Equal UTF-8 names necessarily compare
equal as UTF-16, so only the pair bits are left to order. Unequal names keep the UTF-16 comparison.
For jumping libraries a row gives a stop, a skip, a category or a pair with size and duplicate bit.
The mode pass tests the terminal unmapped condition before the mate flag, and stops at its count
of RF pairs. The final pass tests the mate flag first and applies the original size threshold.
All increments, including histogram updates, run on the caller in input order.

**Limits.** At most eight queued batches per scan plus the one in use, with at most 512 frames per
batch and their projections. The unmatched maps can still grow with input. Diagnostic times can
change. No guarantee for a concurrently modified file.

**Tests.** `a_scan_gives_the_rows_and_the_error_of_the_iterator`, also with damaged files,
`bam_batches_and_sam_text_compare_equal`, `singletons_give_the_result_of_the_general_way`,
`bam_batches_and_sam_text_give_the_same_metrics`, `a_read_is_judged_in_the_order_of_picard` and
`batches_and_pieces_give_the_same_text`. They count the rows taken in batches.

### EQP-FASTQ-PIPELINE Ordered FASTQ formatting and output

**Java.**
- `picard/sam/SamToFastq.java`: `SamToFastq.doWork:195-239`, `SamToFastq.handleRecord:298-335`, `SamToFastq.writeRecord:363-415`
- `picard/sam/SamToFastqWithTags.java`: `SamToFastqWithTags.writeTagRecords:178-201`

**Rust.**
- `crates/core/src/picard/sam/sam_to_fastq.rs`: `Options::project`, `SamToFastq::convert`

**Compared with.** Sequential SamToFastq and SamToFastqWithTags. Processors: any. Stringency: STRICT or SILENT.

**Claim.** The pending mates, stream choices, byte sequence, field boundaries and order of
writer calls are the same, including the prefix issued on an error.

**Premises.**

1. The reader releases results in order. [entry: EQP-BAM-PROJECTION]
2. The conversion uses the same unclipped ASCII calculation. [entry: EQP-ASCII-FASTQ]
3. Each paired name has at most one pending row. [entry: EQP-FASTQ-MATES]
4. Tag projection is limited to a single sequence tag with the default quality string.
   [branch: SamToFastq::doWork]
5. The input and output paths remain stable. [assumed: no concurrent file changes]

**Argument.** Filtering and group lookup precede the name and the mate decision. The caller
takes or inserts one pending row by name, checking the same flag combinations on a hit. The
second arrival still determines the destination. An ordinary first end can become the second
only when the next read has both bits set. In that case either the trims and limits agree and
only the suffix changes, or the original record was retained. An exceptional row uses the
ordinary conversion at its turn. The tag value or its first error waits for the additional
writer call, after both main records for a pair. A discarded unmatched row therefore cannot
raise a conversion or tag error. Progress still follows that row's successful processing.

The caller uses the same nine fields for a main read. For a single ASCII sequence tag
of at most 128 bytes with default quality, the quality string is exactly one tilde per
byte. When the entire record fits the remaining buffer the same nine fields append the
same bytes without reaching the sink. Otherwise the tag goes through FastqEncoder.
A matched mate's storage can be reused after both main and tag calls have consumed
its bytes. It is cleared before storing the next unmatched read.
The caller writes these fields directly to each buffered writer in row order.
On an input error it drains submitted pieces and abandons the current buffers.

**Limits.** Clipping and other tag combinations use the original conversion
path. The compressed representation can differ. See EQP-FASTQ-PIECES.

**Tests.** `bytes_and_strings_give_the_same_fastq_record`, `pending_mates_match_the_name_map`,
`a_file_that_cannot_be_opened_names_the_cause`. External comparisons inject failures and
short writes at successive sink calls.

### EQP-FASTQ-PIECES Selecting ordinary gzip output for independent compression

**Java.**
- `picard/sam/SamToFastq.java`: `SamToFastq.doWork:195-239`
- `picard/reference/NormalizeFasta.java`: `NormalizeFasta.doWork:59-104`
- `picard/reference/ExtractSequences.java`: `ExtractSequences.doWork:89-131`
- `picard/util/IntervalListToBed.java`: `IntervalListToBed.doWork:75-88`

**Rust.**
- `crates/core/src/picard/sam/sam_to_fastq.rs`: `Writer::prepare_close`, `Factory::close`

**Compared with.** Ordinary gzip at the chosen level. Processors: any. Stringency: any.

**Claim.** Decoded bytes, the bytes passed to the digest and the order of
opening and closing outputs are unchanged.

**Premises.**

1. File names and identities remain stable. [assumed: no concurrent file changes]
2. No two planned FASTQ destinations share a file, including a possible
   second file per read group. [branch: SamToFastq::doWork]
3. A queue emits one member per successfully closed file. [entry: EQH-GZIP-OUTPUT]

**Argument.** Planning records only names. The caller still opens second
files at the first pair. It drains submitted pieces before opening another
file, issuing a plain write or leaving the read loop. Each digest sees the
uncompressed bytes accepted at its writer. Ahead of close, the caller passes
the final buffer to jobs owning bytes alone. At most two newly completed
full pieces precede the suffix. Flush emits these full pieces in the buffered
write phase. The caller emits the suffix and closes its digest in the original
order and stops on the first reported failure. A small file is one such job.
Bulk FASTA, BED and interval list writers each supply one stream to the same
encoder and keep their original text formatting.

**Limits.** At most twice the thread count of suffixes await close. Devices
and shared FASTQ paths use the continuous encoder. Compressed sizes and the
phase in which a disk fills can differ. A failed gzip write can leave a prefix.

**Tests.** `a_file_that_cannot_be_opened_names_the_cause`, `batches_and_pieces_give_the_same_text`,
`the_first_failure_in_the_order_of_closing_counts`. External checks
compare decoded output and inject short and failed writes in each layout.

### EQP-FLOW-BATCHES Additive flow yield counters

**Java.**
- `picard/analysis/CollectQualityYieldMetricsFlow.java`: `CollectQualityYieldMetricsFlow$QualityYieldMetricsCollectorFlow.acceptRecord:155-220`
- `picard/analysis/SinglePassSamProgram.java`: `SinglePassSamProgram.makeItSo:98-182`

**Rust.**
- `crates/core/src/picard/analysis/collect_quality_yield_metrics_flow.rs`: `FlowJobs`, `FlowJobs::submit`

**Compared with.** SinglePassSamProgram with a single sequential collector. Processors: any. Stringency: STRICT or SILENT.

**Claim.** Ordered batches give the same first failure, warning order and integer totals before
the final division and calculation of derived fields.

**Premises.**

1. Only regular SAM inputs without the optional histogram use these jobs. A BAM file has those of EQP-METRIC-BATCHES.
   [branch: CollectQualityYieldMetricsFlow::run]
2. A record that cannot be packed is passed to the sequential collector after preceding work.
   [entry: EQH-PACKED-RECORDS] [branch: FlowJobs::accept]
3. All records of a command use one immutable header and the same flow options.
   [code: FlowJobs::submit]

**Argument.** Each local collector applies the original per-record probability calculations,
including the order of the additions within one flow. Its six integer counters use wrapping
addition, which is associative modulo 2 to the power 64. No job divides the equivalent yield.
The caller merges in submission order, then runs the original finish once. Intermediate means
and fractions do not enter any sum. A reader message causes preceding jobs to drain first.
A failure releases warnings through that record and prevents later results from being applied.
Completion checks preceding collector failures before the driver returns a reader error.

**Limits.** At most six jobs plus a pending batch of at most 128 records, cut also after 8192
bases. Class limits above 32 stay serial, as do flow orders longer than eight bytes unless
they repeat a four-byte cycle exactly. The cycle test bounds the gap between occurrences
of a base and does not shorten the order used for calculation or invalid-base errors.
Very long tags can still take substantial space. The cycle
histograms, LENIENT inputs and other formats use the sequential collector.

**Tests.** `batches_give_the_metrics_and_the_error_of_a_single_collector`.

### EQP-BFQ-GZIP Compression of the BFQ files in the pool

**Java.**
- `picard/fastq/SamToBfqWriter.java`: `SamToBfqWriter.writeBfqFiles:135-162`, `SamToBfqWriter.initializeNextBfqFiles:266-284`,
  `SamToBfqWriter.writeFastqRecord:292-322`

**Rust.**
- `crates/core/src/helpers/bfq_gzip.rs`: `Lanes`
- `crates/core/src/picard/fastq/sam_to_bfq_writer.rs`: `SamToBfqWriter::settle`

**Compared with.** The same program with one thread, where each call of a codec compresses its bytes and writes what comes out of
the encoder. Processors: any. Stringency: any.

**Claim.** After the command both files of every chunk have the same bytes, and the output is the same. This holds for a success, for a
failure at a record and for a failure to write a file. In the last two cases the files are incomplete, with the same bytes.

**Premises.**

1. The encoder of a file gets the bytes of the same calls in the same order, each call with its own length. Only one job at a time has
   it. [code: Lanes]
2. The calling thread writes to the files, in the order of the calls over both files. For each call these are the bytes that the
   encoder let out in it. [code: Lanes]
3. A file is opened, finished or left only when no call is open. [code: Lanes, SamToBfqWriter::settle]
4. Reading and encoding a record do not depend on the files. [code: SamToBfqWriter::writeFastqRecord] None of them is the input.
   [error: SamToBfqWriter::initializeNextBfqFiles]

**Argument.** By 1 the bytes that come out in a call are the same, and by 2 they reach the files in the same order. So the writes to
the files are those of a single thread, one after the other. The first of them that fails is the same. After it nothing is written,
and its error replaces one that a later record has caused, which a single thread would not have reached. By 3 the calls before a failure at a
record are in the files when the command ends.

**Limits.** After a failed write, up to two batches of records are read that a single thread does not read. With LENIENT stringency
these can print warnings.

**Tests.** `the_pool_leaves_the_files_of_a_single_thread`

**Evidence.** The identity cases of BamToBfq, among them those with damaged and unpaired records.

### EQP-BFQ-BYTES Bases and scores without their texts

**Java.**
- `picard/fastq/SamToBfqWriter.java`: `SamToBfqWriter.writeFastqRecord:292-322`, `SamToBfqWriter.encodeSeqsAndQuals:324-374`

**Rust.**
- `crates/core/src/picard/fastq/sam_to_bfq_writer.rs`: `SamToBfqWriter::writeFastqRecord`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** The bytes written for a record are the same, and so are its error and what is written before it.

**Premises.**

1. `pending_bam_bases_and_qualities` gives the bases and scores of the getters, or nothing. [test: a_record_gives_the_bytes_of_its_texts]
2. The text of the bases has one character for each byte. An empty array has the text `*`.
   [java: htsjdk/samtools/SAMRecord.java: SAMRecord.getReadString:238-244]
3. The text of the scores fails for one above 93 and otherwise has the score plus 33 as its character.
   [java: htsjdk/samtools/SAMUtils.java: SAMUtils.phredToFastq:343-349]

**Argument.** By 3 Java's subtraction of 33 gives the score again, and `*` has the score 9. A score above 93 ends in the error of
the getter, which is asked for the text then, before the tag is read. The name with its suffix is made without a change of the
record, as nothing reads the record after it.

**Limits.** None known.

**Tests.** `scores_are_packed_including_no_calls`, `a_record_gives_the_bytes_of_its_texts`

### EQP-READ-ONLY Records that a command only reads

**Java.**
- `picard/analysis/SinglePassSamProgram.java`: `SinglePassSamProgram.makeItSo:98-182`
- `picard/fastq/SamToBfqWriter.java`: `SamToBfqWriter.writeBfqFiles:135-162`, `SamToBfqWriter.countWritableRecords:385-429`

**Rust.**
- `crates/core/src/picard/analysis/single_pass_sam_program.rs`: `SinglePassSamProgram::makeItSo`
- `crates/core/src/picard/fastq/sam_to_bfq_writer.rs`: `SamToBfqWriter::countWritableRecords`, `SamToBfqWriter::writeBfqFiles`

**Compared with.** The ordinary iterator of the reader. Processors: any. Stringency: any.

**Claim.** The command gets equal records, and the same messages and errors at the same calls.

**Premises.**

1. The iterator reads to the end unless `makeItSo` stops after reaching STOP_AFTER or, when `!all_records`, after the first
   record with reference index `SAMRecord::NO_ALIGNMENT_REFERENCE_INDEX`. Both collectors below request unplaced reads,
   so `all_records` is true for either. No record is shared, changed or kept beyond the pass.
   [code: SamToBfqWriter::writeBfqFiles, SamToBfqWriter::countWritableRecords] [branch: SinglePassSamProgram::makeItSo]
2. Each collector that says so in `onlyReads` keeps only numbers and scores of its own.
   [code: CollectQualityYieldMetricsSNVQ::onlyReads, CollectQualityYieldMetricsFlow::onlyReads]

**Argument.** These are the conditions of EQH-PACKED-VALIDATION, which has the claim for every call of the iterator. A pass that
stops early makes fewer calls, and the same ones in both cases. A single other collector in the pass makes it use the ordinary
iterator.

**Limits.** None beyond those of that entry.

**Tests.** None. The library compares the two iterators.

## Metrics

### EQP-COLLECTOR-THREADS Collectors on threads

**Java.**
- `picard/analysis/SinglePassSamProgram.java`: `SinglePassSamProgram.makeItSo:98-182`
- `picard/analysis/CollectMultipleMetrics.java`: `CollectMultipleMetrics.doWork:717-768`

**Rust.**
- `crates/core/src/helpers/collector_threads.rs`: `CollectorThreads`, `Reports`, `Share`, `accept`
- `crates/core/src/picard/analysis/single_pass_sam_program.rs`: `SinglePassSamProgram::makeItSoFrom`,
  `SinglePassSamProgram::makeItSo`, `SameThread`

**Compared with.** `SameThread`, which calls the collectors one after the other as Java does. Processors: any.
Stringency: STRICT and SILENT. Under LENIENT the caller counts alone. The same serial path also handles a single
unstratified counter without a mate lookup, where handing off the observations costs more than counting them.

**Claim.** For every number of threads, the files, standard output, standard error and the result with `CollectorThreads`
are those with `SameThread` and the same collectors.

`SinglePassSamProgram::makeItSo` has the body of Java's method. It drives the collectors through the trait `Collectors`.
`CollectorThreads` gives them to other threads, while the calling thread reads. Each of these threads makes, sets up,
runs and finishes some of the collectors. What Java's `makeInstance` returns is made in two steps: `Child` until the
last parser has run, then `Settings`, from which `Settings::collector` makes the collector on its thread.

**Premises.**

1. A collector shares no mutable state with another collector or with the reader. Each is made from its own `Settings`.
   The statics that they reach (transitions, adapters, orientations) are only read. The process-wide state is constant
   during a run: the verbosity, the environment, and the directory for R scripts, which `ScriptDirectory::set` gives to
   each thread. In Java the GC bias collector changes the case of the reference that all of them read. Here it changes
   its own copy, with one thread too. The others don't see the difference: the alignment summary compares with
   `basesEqual`, and the artifacts use an upper-case copy. [type: CollectorSource] [code: ScriptDirectory::set]
2. A collector gets records that are equal to those of the reader, and the result of a getter does not depend on which collector asks
   first, or whether another one has asked before. [entry: EQH-PACKED-RECORDS] [type: Batch] [branch: CollectorThreads::check]
3. The reader has two effects that can be seen: it can fail, and it can print. What it prints on the calling thread waits until
   `batch` or `complete`. No other thread prints for it. Under LENIENT it also prints the errors of the validation, and one thread is
   used. [entry: EQH-HELD-MESSAGES] [code: CollectorThreads::complete] [branch: SinglePassSamProgram::makeItSoFrom]
4. A collector creates no file in `acceptRead`, and it prints there only through `Log` and if `printsInAcceptRead` says so.
   [entry: EQH-HELD-MESSAGES] [test: only_the_gc_bias_collector_prints_while_it_reads]

For premise 2:

- Most batches are *packed*: a thread makes its own record from the copied contents. `push` refuses a record with any other state.
- The others are *shared*: records that `push` refuses, for example with a tag that is not ASCII, and damaged ones. A shared record does
  not change, except that a getter may store what it has decoded.
- For damaged tags and CIGARs HTSJDK throws an exception once and then goes on. Under STRICT the reader has decoded the tags of every
  record or found that they can be decoded (EQH-PACKED-TAGS), and it has decoded the CIGAR of every record with bases
  (`SAMRecord::validateFields`). For the other records, and for all under SILENT, `check` looks at both. If one is damaged, the batch
  gets the record as it was before, is shared, and goes to one collector after the other. So the records of a packed batch are not
  damaged.
- `getCigar` takes a long CIGAR out of the tag CG. A thread that has a record of its own may ask for CG before or after that. No
  collector reads CG.
- The tags of a packed record count as read if the reader has read them, but not if only another collector has. Those of a shared
  record count as read, because `check` has read them. Only `isUnsignedArrayAttribute` and the methods that change a record tell the
  difference. No collector calls one of them.

For premise 3, these are all the prints of the reader that this pass can reach, found by a search for `eprintln!`, `print!`, `stderr`,
`stdout` and `Log` in RuHTSJDK and in the code that the calling thread runs:

- Held, since they go through `Log`: the warnings about the end of BGZF, gzip and BAM input; of the CRAM decoder those about obsolete
  data series, slices outside the reference, too few reference bases, experimental encodings and records without a position; the
  messages of `ReferenceSource` and `EnaRefService`.
- Before `setup`, so on both sides before all others: index files older than the input, the warnings about the header, the length of
  an HTTP resource, and the warning of `makeItSo` about the sort order.
- Only under LENIENT: "Ignoring SAM validation error" of records, CIGARs and lines of text.
- Held as well, since `makeItSo` runs on the calling thread: its progress lines.

**Argument.**

- *Order for one collector.* Batches go through a queue to its thread, and records keep their order in a batch. So each
  collector gets the calls that it gets on one thread, with equal arguments, and by 1 and 2 it reaches the same state. The collectors
  of one thread get a record in the order of the program list before the next record, as on a single thread. In particular every floating-point sum has the same terms in the same order.
- *Batches with a damaged record.* All earlier batches are finished first. Then each collector gets the whole batch before
  the next one starts, so every record is asked by the collectors in the order of the program list. After a failure at
  record `r` the later collectors get only the records before `r`. So the last failure is again the least in (record,
  position), and it is raised.
- *Steps outside the scan.* The calling thread asks for one `Make`, `Setup` or `Finish` after the other, in the order of the
  program list, and waits for the answer. So their effects have the order of one thread, and after a failure no later step
  runs.
- *Which records are read.* Both use `makeItSo`. STOP_AFTER and the end at the first read without a position are decided by
  the calling thread, from the record alone.
- *Failures while reading.* On one thread the run ends with the first failure in the order (record, position in the program
  list), where a failure of the reader or of the reference at record `r` comes before all collectors at `r` and after all at
  `r - 1`. A thread notes the first failure of its collectors: that is the one where it stops, since it calls them in this
  order. `complete` waits until every thread has seen all batches or has failed, and
  takes the least failure. The records of the calling thread are those before its own failure, so any failure of a collector
  comes first. By 3 and 4 the records that were read or passed on in excess leave no trace but messages.
- *Messages.* On one thread each message belongs to a call: the reader is about to give the record `r`, or a collector gets it. These
  calls are numbered `(r, 0)` and `(r, 1 + position)`, which is their order on one thread. The messages of the calling thread are held
  from the end of the setup, and those of a collector that prints during each `accept`. All of them are kept with their call. One
  thread prints the messages of the calls up to the first failure, with those of the failing call. `complete` prints exactly
  these, sorted by their call, before it raises the first failure and before any `finish`. The messages of one call come from one
  thread and keep their order. `batch` prints those up to the end of a batch that all threads have given back, if no thread
  has noted a failure: a thread hands over its messages and notes a failure before it gives the batch back, so none is missing and
  there is no failure before this end. A message that a reader prints when it is closed has the number of the record at which it
  found the reason. The progress line of record `r` is printed when all collectors have it, and before the reader goes on, so it
  has the number of the next record.
- *The pool of RuHTSJDK.* `parallelism::reserve` takes the threads of the collectors from the budget of the pool. This changes only which
  thread runs a job of the pool, not its result (EQH-POOL).
- *The error.* It leaves its thread as the `ThrowableRef` with its class, message and causes, or as its text if it has no
  class. `uncaught::describe` prints the same for these and for the original. A panic is raised again on the calling thread.

**Limits.**

- A collector that prints in `acceptRead` without `printsInAcceptRead` prints at once, so its lines come in any order.
  `only_the_gc_bias_collector_prints_while_it_reads` looks at standard error for three reads with all programs of
  CollectMultipleMetrics, without FLOW_MODE. It finds a line that depends on other data only if its input is extended.
- A message appears when all threads have read its batch, which is about eleven batches later. If the calling thread
  panics, it prints all that it holds, also if a collector has failed before. If the process is killed, they are lost.
- BGZF text without the last block has its warning where the reader met the end, not after everything else that it prints.
- The panic message is printed when the panic happens. If another collector fails at an earlier record, one thread would not
  have reached the panic. A panic is a bug.
- About eleven batches can be in memory, each of 4,096 records or of 524,288 bases and the read that exceeds them. CIGAR operators
  and tags are not counted. There are also the messages about their records, and one more copy of the current reference
  sequence than the reader's; two for a moment when the sequence changes.
- The time depends on where the kernel puts the threads. Packed batches go from the cache of one CPU to that of another in one piece.
  Shared ones cost far more if the CPUs have several L3 caches.
- Picard's own PARALLEL methods are not a model; Picard runs these collectors on one thread.

**Tests.** `threads_give_the_outcome_of_one_thread`, `the_reader_prints_what_it_prints_on_one_thread`,
`collectors_print_what_they_print_on_one_thread`, `messages_appear_while_the_reader_reads`,
`the_first_collector_gets_an_error_that_is_reported_once`, `only_the_gc_bias_collector_prints_while_it_reads`

**Evidence.** Runs on damaged BAM files with 1, 2, 4 and 8 processors, and 191 cases against Picard.

### EQP-MEAN-QUALITY Sums of qualities

**Java.**
- `picard/analysis/HistogramGenerator.java`: `HistogramGenerator.addRecord:65-87`, `HistogramGenerator.getMeanQualityHistogram:185-206`,
  `HistogramGenerator.isEmpty:168-170`
- `picard/analysis/QualityScoreDistribution.java`: `QualityScoreDistribution.acceptRead:127-146`

**Rust.**
- `crates/core/src/picard/analysis/histogram_generator.rs`: `HistogramGenerator::add`
- `crates/core/src/picard/analysis/quality_score_distribution.rs`: `QualityScoreDistribution::acceptRead`

**Compared with.** The general loop of each method, which is Java's. Processors: any. Stringency: any.

**Claim.** The sums and counts of qualities of both methods are those of the general loop, bit by bit. With `MEAN_ONLY` the sums of error
probabilities are not made.

**Premises.**

1. MeanQualityByCycle reads only `getMeanQualityHistogram` and `isEmpty` of its generators, and only it sets `MEAN_ONLY`.
   [code: MeanQualityByCycle::acceptRead, MeanQualityByCycle::finish]
2. The read is shorter than each array, and no byte of the qualities is above 100. [branch: HistogramGenerator::add]
3. There are no original qualities, no-calls are left out, and there are at least as many bases as qualities.
   [branch: QualityScoreDistribution::acceptRead]

**Argument.** `add`: by 2 no access of the general loop can fail, not even that to the table of error probabilities, which has 101
elements. A negative quality is a byte above 127. Each cycle occurs once for a read, so each sum gets the same terms in the same
order, whatever the direction of the loop. `getMeanQualityHistogram` and `isEmpty` do not use the probabilities.
`acceptRead`: by 3 the access to the bases cannot fail, and nothing is counted for original qualities. A quality that has no place
in the table fails at the same element, after the same updates.

**Limits.** The error probabilities of a generator that was filled with `MEAN_ONLY` are not usable.

**Tests.** `the_sums_of_whole_reads_are_those_of_the_general_loop`

### EQP-SNVQ-COUNTS Scores of a read counted in blocks

**Java.**
- `picard/analysis/CollectQualityYieldMetricsSNVQ.java`: `CollectQualityYieldMetricsSNVQ$QualityYieldMetricsCollector.acceptRecord:158-281`

**Rust.**
- `crates/core/src/picard/analysis/collect_quality_yield_metrics_snvq.rs`: `QualityYieldMetricsCollector::acceptRecord`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** A read that Java accepts changes the metrics and histograms as in Java. Any other read ends in the same exception.

**Premises.**

1. The packed bases and the scores are those of the getters, and so are the tags that are taken from the encoded form.
   [entry: EQH-COUNT-BASES] [entry: EQH-PACKED-TAGS]
2. If the read fails, its counts are not used, because the command ends without a report.
   [java: picard/analysis/SinglePassSamProgram.java: SinglePassSamProgram.makeItSo:98-182]
3. A sum of scores stays below 2^53, so that a double has it exactly. [assumed: there are fewer than 2^45 reads]

**Argument.** Java goes through the positions and there through the four bases. Each step adds 1 to counters and a score to the statistics
of the position. The steps of a read can be taken in another order, as all of these are sums of integers by 3. So the code takes the
scores of the read first and then one tag at a time, whose value counts where the base of the read is another one. The codes 1, 2,
4 and 8 stand for A, C, G and T in a BAM file, and for no other base. The thresholds are 20, 30 and 40 as in Java, and a byte counts
at most 255 scores before it is added. The mean of a position is the sum divided by the number, which Java keeps in an int.

A tag fails in Java where it is too short or has a character that is no score, and only at a position that counts. The same
conditions are collected for the whole read. If one of them holds, `check` goes through the read in the order of Java and returns the
first failure.

**Limits.** If premise 3 is false, a mean can differ in its last digits.

**Tests.** `histograms_and_cycle_means_match_series_stats`, `a_mean_divides_by_a_count_in_an_int`, `a_tag_is_checked_only_where_it_counts`

### EQP-FLOW-SCORES Scores of flows from rows of the matrix

**Java.**
- `picard/analysis/CollectQualityYieldMetricsFlow.java`: `CollectQualityYieldMetricsFlow$QualityYieldMetricsCollectorFlow.computeErrorProb:251-275`,
  `CollectQualityYieldMetricsFlow$QualityYieldMetricsCollectorFlow.getFlowQualities:222-242`

**Rust.**
- `crates/core/src/picard/analysis/collect_quality_yield_metrics_flow.rs`: `Scores`
- `crates/core/src/picard/flow/flow_based_read.rs`: `FlowBasedRead::add_probabilities`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** The scores of the flows of a read and the warnings are the same.

**Premises.**

1. The score depends only on the bits of the probability. [code: Scores]
2. A probability with a warning is not kept. [branch: Scores]

**Argument.** Java adds the probabilities of one flow from the length 0 on, then those of the next flow. `add_probabilities` adds
those of the length 0 for all flows, then those of the length 1. Each sum gets the same terms in the same order. Only the called length is divided
by the sum, because Java uses no other quotient. By 1 a probability that had a score before has it again. Its slot is chosen by a hash,
and the whole bits are compared. By 2 each flow that has a warning in Java comes to it.

**Limits.** None known.

**Tests.** `scores_that_are_kept_are_those_of_the_formula`

### EQP-INSERT-WIDTHS Widths of the insert size distribution

**Java.**
- `picard/analysis/directed/InsertSizeMetricsCollector.java`: `PerUnitInsertSizeMetricsCollector.addMetricsToFile:126-199`

**Rust.**
- `crates/core/src/picard/analysis/directed/insert_size_metrics_collector.rs`: `Stats::measure`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** The eleven widths are those of Java, although the loop ends as soon as the last one is set.

**Premises.** None. The argument uses only the code of both loops.

**Argument.** A width is set at the first step whose fraction reaches its limit, and only while it is 0. The last limit, 0.99, is the
largest. So in the step that sets the last width, the fraction reaches every limit, and each width that is still 0 is set as well.
The value is `(int) (high - low) + 1`. `high` is never below `low`, so it is not 0, not even where the addition wraps. So no later step
of Java's loop changes a width. Median, mode, deviation, minimum and maximum do not depend on the loop.

**Limits.** The fraction can be NaN or above 1 only if the total does not belong to the histogram, which the caller excludes. For NaN
both loops run to the end.

**Tests.** `leaving_the_loop_early_keeps_all_widths`

### EQP-BORROWED-LEVELS Records passed to the levels without a copy

**Java.**
- `picard/metrics/MultiLevelCollector.java`: `MultiLevelCollector.acceptRecord:311-317`, `Distributor.acceptRecord:147-165`

**Rust.**
- `crates/core/src/picard/metrics/multi_level_collector.rs`: `MultiLevelCollector::accept_borrowed`, `MultiLevelCollector::accept_group`

**Compared with.** `MultiLevelCollector::acceptRecord`, which follows Java. Processors: any. Stringency: any.

**Claim.** `accept_borrowed(record, feed)` has the effect of `acceptRecord(record, reference)`. The collectors of alignment
summary, insert sizes, GC bias and RNA-seq metrics use it.

**Premises.**

1. `feed` does for each unit what its `acceptRecord` does with the argument of `makeArg`. `makeArg` is called before, where it
   can fail (insert sizes); elsewhere it only wraps its arguments. [code: AlignmentSummaryMetricsCollector::acceptRecord]
2. The units neither keep the record nor change it. [type: MultiLevelCollector::accept_borrowed]

**Argument.** Both visit the same levels in the same order, ask for the read group for each, find or make the same unit and
stop at the first error. A copy of the record that nobody changes or keeps cannot be told from the record.

**Limits.** CollectHsMetrics and its relatives clip the record. They use `acceptRecord`.

**Tests.** `a_borrowed_record_reaches_the_same_collectors`

**Evidence.** The collectors with all combinations of levels against Picard.

### EQP-ALIGNMENT-QUALITY Alignment quality in runs

**Java.**
- `picard/analysis/AlignmentSummaryMetricsCollector.java`: `IndividualAlignmentSummaryMetricsCollector.collectQualityData:397-475`

**Rust.**
- `crates/core/src/picard/analysis/alignment_summary_metrics_collector.rs`: `matching_run`,
  `IndividualAlignmentSummaryMetricsCollector::collectQualityData`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** `QualityCounts` has the same content as after Java's loop over the bases, also if the read fails. This holds for the
runs of 16 bases, and for a whole alignment block if there is no reference.

**Premises.**

1. For runs, bisulfite mode is off, and there is a reference. [branch: IndividualAlignmentSummaryMetricsCollector::collectQualityData]
2. `basesEqual(b, b)` holds for every byte below 127. [entry: EQH-BASE-MASKS]
3. For a block without a reference, the start of the block and its end lie in the read, the block has no negative length, its
   end on the reference fits into an int, and all qualities exist if they are read.
   [branch: IndividualAlignmentSummaryMetricsCollector::collectQualityData]

**Argument.** `matching_run` accepts 16 bases only if none of the accesses of the loop fails, every base equals the reference
byte and none is a no-call. Then no base is a mismatch, a conversion or a bad cycle. The loop only adds one for each base to
the aligned counts and one for each quality of at least 20, which are integers. The end of the contig cannot fall into the
run. All other bases go through the loop.

Without a reference no base is a mismatch or a conversion, and Java's limit for the position is the largest int. By 3 the loop
makes one step for each base of the block without a failure. The sums are those of the loop, and the no-calls are visited in
the same order for the cycles.

**Limits.** None.

**Tests.** `runs_of_equal_bases_count_like_single_ones`

**Evidence.** Commands without a reference against Picard.

### EQP-WGS-COUNTS Bases of CollectWgsMetrics counted read by read

**Java.**
- `picard/analysis/CollectWgsMetrics.java`: `WgsMetricsCollector.addInfo:410-446`, `CollectWgsMetrics.getLocusIterator:380-389`

**Rust.**
- `crates/core/src/helpers/wgs_read_counter.rs`: `WgsReadCounter`, `ActiveRead::is_named_at`
- `crates/core/src/picard/analysis/collect_wgs_metrics.rs`: `WgsMetricsCollector::addInfo`

**Compared with.** Java's loop over the reads of a position. Processors: any. Stringency: any.

**Claim.** For every directly counted position that the processor hands to `addInfo`, the call changes the three histograms and the three counters of
excluded bases exactly as Java's `addInfo` does, or throws the same exception. CollectWgsMetrics, CollectRawWgsMetrics and
CollectWgsMetricsWithNonZeroCoverage use it without USE_FAST_ALGORITHM.

**Premises.**

1. The iterator calls the counter for a base exactly where Java's adds this base to the list of its position, in the same order, and
   `size` is the length of the list. [entry: EQH-LOCUS-COUNTER]
2. The quality cutoff of the iterator is 0, so it does not look at a quality. [code: CollectWgsMetrics::getLocusIterator]
3. Java's loop reads and writes, besides its counters, only state of its own position: `unfilteredDepth`, `pileupSize` and the set
   of names. [java: picard/analysis/CollectWgsMetrics.java: WgsMetricsCollector.addInfo:410-446]
4. The alignment blocks of a read are in ascending order and do not overlap on the reference, so a read has at most one aligned base
   at a position. If blocks begin at the same position, only the last of them has bases.
   [java: htsjdk/samtools/SAMUtils.java: SAMUtils.getAlignmentBlocks:705-745]
5. The counter and the collectors have the same MINIMUM_BASE_QUALITY and COVERAGE_CAP, and nothing changes them during the run.
   [code: CollectWgsMetrics::getLocusIterator, CollectWgsMetrics::run_policy, CollectWgsMetricsWithNonZeroCoverage::doWork]
6. While the accumulator is not empty, no position from `first` on has been returned since it was last empty. If it is empty, the
   counter gets no `first` and forgets all reads. [entry: EQH-LOCUS-COUNTER]
7. When the counter borrows packed bases, each score has a corresponding BAM code.
   [entry: EQH-COUNT-BASES]

**Argument.** By 1 and 3 the steps of Java's loop for different positions are independent, so doing them read by read instead of
position by position keeps the order within each position. For one position, by induction over its reads:

- `qualities` holds the qualities that Java has added to the base quality histogram. Its length is `unfilteredDepth`.
- `pileup` is `pileupSize`, and `overlaps` is the number of names found in the set. Every other base has been excluded for its
  quality or because it is a no-call, so Java's third counter is `size` less these two.
- A name is in Java's set exactly if an earlier read of this name has a base here that is above quality 2, reaches the minimum and
  is not a no-call. `is_named_at` tests this for the earlier reads of the name, and by 4 its binary search finds the block of the
  position. `enter` keeps all reads that can still be asked about: by 6 a read that ends before `first` is never needed again, and
  none is after the accumulator was empty, which it is between two sequences. A hash only selects candidates. Names are compared
  as strings, and two missing names are equal, as in a Java set.
- The first base without a quality, or without a base where Java looks at it, sets `failure` with Java's exception. `missing` takes it
  from the getter that Java calls, so a damaged record has the exception of its decoding. Later reads of
  the position are not counted.

For each name, the earlier list followed by the latest read is the same sequence as a single vector.
On entry, expired predecessors are removed and the previous latest joins the tail if it still reaches
`first`. Thus the reverse scan sees exactly the earlier reads in the same order. The cleanup tests
the union of the two parts.

The score check bounds the packed lookup. Even offsets select the high nibble and odd offsets select
the low nibble. Of the sixteen decoded bases only N (code 15) is a no-call. Missing data still takes
the ordinary getters, and the quality is examined before any missing base can cause an error.

`addInfo` enters the qualities first and throws `failure` afterwards. A quality of 127 has no place in the histogram. If it comes
before the missing value, its exception wins, as in Java. If it comes after, it was not counted. The counts are not used for a
position with a no-call in the reference, for one outside the intervals or for one after STOP_AFTER, because `addInfo` is not
reached or returns at once.

**Limits.** After an exception the counters differ from Java's. No file is written then. Positions have to stay below 2^31 - 1. After
a deep region the counter can keep as many finished reads as it had names there, until the accumulator is next empty. That costs
memory only.

**Tests.** `counts_equal_the_loop_of_picard`, `clean_up_keeps_the_reads_which_reach_first`,
`a_damaged_record_fails_like_its_getters`

**Evidence.** 16,784 random commands and 1,081 aimed ones against Picard, with 1, 2, 4 and 8 processors: positions that come again
in input that is not sorted, more than 1,024 names at once, missing qualities and bases, caps, intervals and STOP_AFTER. In six of
them Picard ran out of memory with a heap of 2 GB. All other results were equal. Many of the random commands end with an error or
count nothing because of their options. At least 3,289 count bases. For the packed bases, 1,200 more: '=' and N, odd lengths, missing
qualities, all stringencies, damaged files. All results were equal. With the nibbles of a byte exchanged 51 of 238 differed, and 54 with '='
taken for a no-call.

### EQP-OXO-COUNTS Bases of CollectOxoGMetrics counted read by read

**Java.**
- `picard/analysis/CollectOxoGMetrics.java`: `Calculator.computeAlleleFraction:463-508`, `CollectOxoGMetrics.doWork:231-350`

**Rust.**
- `crates/core/src/helpers/oxo_read_counter.rs`: `OxoReadCounter::count`, `OxoReadCounter::read`
- `crates/core/src/picard/analysis/collect_oxo_g_metrics.rs`: `Calculator::computeAlleleFraction`

**Compared with.** Java's loop over the reads of a position. Processors: any. Stringency: any.

**Claim.** For every position and every calculator, `computeAlleleFraction` returns the four counts of Java's method, or throws the
same exception.

**Premises.**

1. The iterator calls the counter for a base exactly where Java's adds this base to the list of its position, in the same order.
   [entry: EQH-LOCUS-COUNTER]
2. The counter and the calculators have the same MINIMUM_QUALITY_SCORE and USE_OQ, and `library_index` is the place of the
   calculator's library in the list that the counter has. No library is in the list twice. [code: CollectOxoGMetrics::doWork]
3. Java's loop changes nothing but its four counts. [java: picard/analysis/CollectOxoGMetrics.java: Calculator.computeAlleleFraction:463-508]
4. The reference base of a position that reaches a calculator is C or G. [code: CollectOxoGMetrics::doWork]
5. The counter does not use up an error that a record reports only once. It gives a record with such an error to the calculators,
   base by base. [branch: OxoReadCounter::read]

**Argument.** Take one base for which the counter gets the quality, the base, the read group and the number in the pair. Java skips
it if its quality is below the minimum or its library is another one, and so does the counter, by its return and by the entry
of the library. Otherwise Java compares the base with the reference base and with the alternative, A for C and T for G, and then
the base as the instrument read it, which is the complement on the negative strand, with a letter that depends on the number in
the pair. The table has all four bases by `strand != second of pair`:

| Reference | Base | Oxidated if | Control if |
| --- | --- | --- | --- |
| C | C or A | the strand is negative and the read is the first, or neither | otherwise |
| G | G or T | the strand is positive and the read is the first, or neither | otherwise |

So for C the class 1 is oxidated and for G the class 0. Any other base counts nowhere, in Java as here. By 3 the order of the
bases is without influence as long as none throws an exception. A base for which one of the values is missing or cannot be read is
kept in `others`, and `computeAlleleFraction` treats these in their order as Java does. By 5 it still meets the error of a damaged
tag there. The other bases cannot throw, so the first exception is Java's.

**Limits.** The counts wrap at 2^31, as in Java.

**Tests.** `counts_equal_the_loop_of_picard`

### EQP-ARTIFACT-CONTEXTS Contexts of sequencing artifacts

**Java.**
- `picard/analysis/artifacts/ContextAccumulator.java`: `ContextAccumulator.countRecord:44-49`
- `picard/analysis/artifacts/CollectSequencingArtifactMetrics.java`: `CollectSequencingArtifactMetrics.acceptRead:236-304`,
  `CollectSequencingArtifactMetrics.getRefContext:306-313`

**Rust.**
- `crates/core/src/picard/analysis/artifacts/context_accumulator.rs`: `ContextTable`, `BASE_BITS`, `code`,
  `ContextAccumulator::find`, `ContextAccumulator::count_block`, `ContextTable::visit`
- `crates/core/src/picard/analysis/artifacts/collect_sequencing_artifact_metrics.rs`:
  `CollectSequencingArtifactMetrics::acceptRead`, `CollectSequencingArtifactMetrics::count`,
  `ReferenceCache::load`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** (a) `find` gives for every string what the look-up in `artifactMap` gives. (b) For one alignment block, `count_block`
changes the counters exactly as Java's loop over the bases of the block in `acceptRead`, which cannot fail for this block.

**Premises.**

1. The map does not change after `new`. [code: ContextAccumulator::new]
2. The table exists only if all keys have one length of at most 7 and consist of A, C, G and T. [branch: ContextTable::new]
3. The length is odd. [error: ContextAccumulator::new]
4. The length is `2 * CONTEXT_SIZE + 1`, the width in `acceptRead`, because the keys are made from the same number.
   [code: ArtifactCounter::new]
5. For (b): there is a reference, no interval list and no dbSNP file. The whole block lies within the bases and the qualities of
   the read. Its positions are positive, and adding CONTEXT_SIZE to them does not leave the range of an `int`. The upper-case
   text of the contig has as many characters as the contig has bases, so that no context ends behind the text.
   [branch: CollectSequencingArtifactMetrics::count]
6. The text is that of `new String(bases).toUpperCase()` in UTF-8, with one byte for each `char`, and `?` for those beyond
   ASCII. So an index of a byte is an index of a `char`. [code: ReferenceCache::load]

**Argument.**

- (a) Two bits for each base number the 4^n strings over ACGT without collisions. Each key has its row, and the other rows are
  `ABSENT`. A string of another length or with another letter is not a key.
- (b) Java skips a base for low quality, for N, for an incomplete context, for a context with N, for a letter other than A, C,
  G, T, and if the map lacks the context. The conditions are pure, so their order does not matter. `first` and the end of
  `reference` are the bounds for complete contexts. After `enter`, `code` is the code of the context around the current base and
  `others` has a bit for each other letter in it: both hold for the first context by construction, and each step drops the
  oldest base and adds the next one. A context with other letters, `?` too, has N or is not in the map. `BASE_BITS` is made from
  `baseIndexMap`.

**Limits.** The counters are integers that wrap, as in Java. After a failure in a later block the counters are those of Java too.

**Tests.** `the_table_finds_what_the_map_finds`, `a_block_counts_what_single_bases_count`,
`whole_blocks_and_single_bases_give_the_same_files`

### EQP-GC-WINDOWS GC of sliding windows

**Java.**
- `picard/analysis/GcBiasUtils.java`: `GcBiasUtils.calculateGc:43-64`, `GcBiasUtils.calculateRefWindowsByGc:70-92`,
  `GcBiasUtils.calculateAllGcs:97-111`

**Rust.**
- `crates/core/src/picard/analysis/gc_bias_utils.rs`: `visit`, `slide`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** `slide` emits the values that `calculateGc` returns for the windows from 1 to `last - 1`, in this order, starting from a
new `CalculateGcState`.

**Premises.**

1. The width is between 1 and 100,000, and all windows lie in the sequence. [branch: visit]

**Argument.** Induction over the windows. The first call counts all bases of the window with `basesEqual`. Each later call adds the
base that enters and removes `priorBase`, which is the base before the window. For G and C the same comparison adds and removes,
so `gcCount` is the number of these bases in the window, between 0 and the width, and `percent` holds `gcCount * 100 / width`. For N
the comparisons differ. A base that enters counts only as `N`, one that leaves also as `n` or `.`. The table in
`slide` evaluates the GC test and the subsequent N test for every byte at compile time. The entering N
test still compares the byte directly.

**Limits.** None. `emit` can fail as before, after the same number of windows.

**Tests.** `sliding_windows_equal_calculate_gc_for_each_window`, `sliding_counts_match_the_single_window_steps_for_every_byte`

### EQP-TARGET-COVERAGE Coverage of targets

**Java.**
- `picard/analysis/directed/TargetMetricsCollector.java`: `PerUnitTargetMetricCollector.acceptRecord:451-665`,
  `PerUnitTargetMetricCollector.overlapsAny:668-673`, `Coverage.addBase:966-968`

**Rust.**
- `crates/core/src/picard/analysis/directed/target_metrics_collector.rs`: `PerUnitTargetMetricCollector::acceptRecord`,
  `PerUnitTargetMetricCollector::overlapsAny`, `PerUnitTargetMetricCollector::accept_bases`, `TargetRead::process`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** After each read that does not fail, all metrics, depths, histograms and read counts are those of Java's loop over the
bases. The other reads fail with the exception that Java throws.

**Premises.**

1. The targets are disjoint, because the constructor takes `uniqued()`. [code: TargetMetricsCollector::new]
2. `targets` holds the elements of `getOverlaps`, each once, in the order of their coordinates. The detector for the targets adds no
   buffer and has one range for each index, so the order of the stored ranges is that of the targets. The detector for the baits
   widens them by NEAR_DISTANCE. There the order is not used. [entry: EQH-OVERLAP-DETECTOR] [code: detector]
3. PCT_EXC_BASEQ and PCT_EXC_OFF_TARGET stay below 2^53 until `finish`. They count bases.
   [assumed: no input has 9 * 10^15 bases]

**Argument.**

- *Which target.* `overlapsAny` starts at the first target that does not end before the last position. By 1 and 2 the targets
  before it end before that position too, so they contain neither it nor a higher one. If the position is lower than the last
  one, which happens only when it wraps, the search starts at the first target. So it finds the target of every position. It
  also tells for how many positions the answer stays the same.
- *Stretches.* The bases of such a stretch differ only in the qualities. The sums over it are sums of ones, exact by premise 3, and
  integers. The depths, the capped histogram and the maximum are updated base by base in Java's order. `covered` holds the targets
  of `coveredTargets`.
- *Failures.* A stretch is taken only if all its qualities exist. Otherwise the bases are taken one by one, and `quality` fails at
  the first index that Java cannot read. An offset that has wrapped to a negative number fails in the same way.

**Limits.** If a base in a target has the quality 127, the read fails as in Java, but the summary counters already include the rest
of its stretch. The command ends then without output.

**Tests.** `stretches_of_bases_count_like_single_bases`

**Evidence.** The test does not clip overlapping reads; that code comes before the loop. 70,000 random commands, with clipping,
against Picard.

### EQP-SAM-ERRORS Sam error aggregation

**Java.**
- `picard/sam/SamErrorMetric/CollectSamErrorMetrics.java`: `CollectSamErrorMetrics.addRecordAndOffset:624-642`,
  `CollectSamErrorMetrics.processDeletionLocus:596-614`
- `picard/sam/SamErrorMetric/BaseErrorAggregation.java`: `BaseErrorAggregation.addBase:54-60`,
  `BaseErrorAggregation.getMetrics:66-78`
- `picard/sam/SamErrorMetric/ReadBaseStratification.java`: `GCContentStratifier.stratify:288-297`

**Rust.**
- `crates/core/src/picard/sam/sam_error_metric/collect_sam_error_metrics.rs`: `CollectSamErrorMetrics::addRecordAndOffset`,
  `CollectSamErrorMetrics::counts`, `CollectSamErrorMetrics::aggregate`, `CollectSamErrorMetrics::processDeletionLocus`
- `crates/core/src/picard/sam/sam_error_metric/base_error_aggregation.rs`: `BaseErrorAggregation::addBase`,
  `BaseErrorAggregation::getMetrics`
- `crates/core/src/picard/sam/sam_error_metric/read_base_stratification.rs`: `GCContentStratifier`,
  `Recent`, `flow_location`
- `crates/core/src/helpers/exceptions.rs`: `check_hash_code`

**Compared with.** Java. Processors: one. With more, EQP-SAM-ERROR-BATCHES compares with one. Stringency: any.

**Claim.** For each record and offset, the same calculators receive the same updates in the same order. The first error and all
preceding updates agree. The strata, their report order and the selected mate bases are unchanged.

**Premises.**

1. A calculator cannot change the record's mapping quality, base qualities or sequence during aggregation.
   [type: BaseErrorAggregation::addBase]
2. A GC value depends only on the read bases.
   [java: picard/sam/SamErrorMetric/ReadBaseStratification.java: GCContentStratifier.stratify:288-297]
3. The fallible operations of `SAMRecord::hashCode` are `eagerDecode` and the checked tag look-up. [entry: EQH-RECORD-HASH]
   `check_hash_code` fails when these do, with the same error. [entry: EQH-DEFERRED-FIELDS]
4. Java compares two records of the cache only after it has hashed both. The comparison then reads decoded fields and cannot fail.
   [java: htsjdk/samtools/SAMRecord.java: SAMRecord.equals:1885-1921]
5. Two different strata never compare equal, because `StratumValue` and all its parts derive `Eq`, `Ord` and `Hash`.
   [type: StratumValue]

**Argument.**

- Java looks up a deletion in a `HashMap`, which hashes the record first. `processDeletionLocus` keeps a list, so it calls
  `check_hash_code` before it searches.
- `counts` has the checks of `addRecordAndOffset` and `aggregate` its loop. A deletion is still processed before filtering. With no
  calculators there is no quality access. Otherwise the first quality check either fails, rejects the offset for every calculator,
  or passes for all of them. Deletions still bypass the base quality check.
- Java's `GCContentStratifier` caches up to 1,000 records. By 2 the bytes of the bases suffice as key. The check of the record
  still precedes every lookup. A missing sequence fails with the exception of the loader and a negative cache size with that
  of the builder. For a flow location the checked getter still runs first. The parser starts with a fresh location and its
  saved result for a name is what parsing that name gives again. Each cache has 128 slots per thread. The address only chooses
  a slot. A hit requires equal bytes, errors are never stored and inputs above 512 bytes are always recomputed.
- Each directive fixes the type of every non-null component. The sole value of ALL prints as `all`. Two bases, or a read
  ordinal followed by an integer or GC value, are stored inline. As for a boxed `Pair` with two present components, both
  components are evaluated in order even when the first is null, both must be present, comparison is lexicographic and the
  separator is a comma. Removing the forwarding wrapper around a collection leaves its inner stratifier and suffix intact.
- The maps use equality to resolve collisions. `getMetrics` sorts by stratum before emitting rows, and by 5 neither the order of the
  table nor the unstable sort can show. The mate look-up reads the candidate vector for one name in insertion order, including the
  separate vector for unnamed reads. Reading an absent name as an empty slice gives the same search result as inserting an empty
  vector. No operation visits names in table order.

**Limits.** Allocation and hash bucket placement can differ. The existing handling of ambiguous mates and the position used to
refresh the mate table are unchanged: the first mate of the input is taken, as a JVM with `-XX:hashCode=2` does up to 10 records of
one name at a place, but not beyond.

**Tests.** `strata_are_created_on_use_and_sorted_by_value`, `deletion_error_retains_partial_counter`,
`gc_differs_for_equal_hashes_and_has_whole_percent_labels`, `gc_depends_on_the_bases_and_checks_the_record_first`,
`recent_rechecks_bytes_and_does_not_cache_errors`

**Evidence.** 24,400 random commands against Picard.

### EQP-SAM-ERROR-BATCHES Loci of sam errors on threads

**Java.**
- `picard/sam/SamErrorMetric/CollectSamErrorMetrics.java`: `CollectSamErrorMetrics.processData:377-427`,
  `CollectSamErrorMetrics.addLocusBases:704-719`
- `picard/sam/SamErrorMetric/OverlappingReadsErrorCalculator.java`: `OverlappingReadsErrorCalculator.updateReadNameSet:54-61`

**Rust.**
- `crates/core/src/helpers/locus_threads.rs`: `LocusThreads`
- `crates/core/src/picard/sam/sam_error_metric/collect_sam_error_metrics.rs`: `CollectSamErrorMetrics::passLocusBases`,
  `CollectSamErrorMetrics::countLocus`
- `crates/core/src/picard/sam/sam_error_metric/base_error_aggregation.rs`: `BaseErrorAggregation::addCounts`, `SharedStrata`
- `crates/core/src/picard/sam/sam_error_metric/overlapping_reads_error_calculator.rs`: `ReadNameSets`

**Compared with.** `CollectSamErrorMetrics::addLocusBases` for one locus after the other, as with one processor. Processors: any.
Stringency: STRICT and SILENT. Under LENIENT the caller counts alone. The same serial path also handles a single
unstratified counter without a mate lookup, where handing off the observations costs more than counting them.

**Claim.** The files, standard output, standard error and the result are the same for every number of threads.

The calling thread reads the loci, decides which bases count, and collects them in batches. A batch goes to any thread of the pool,
with aggregators of the same directives that no other thread uses at that time. After the first large merge, if the directives use
identical stratifiers, later jobs can count directly in a shared table. The caller adds all remaining counts at the end.

**Premises.**

1. All that an aggregation keeps are its strata and their calculators, and all that a calculator keeps are counts. They are 64-bit
   sums that wrap. A call of `addBase` adds numbers that depend on its arguments and, for `OverlappingReadsErrorCalculator`, on the
   table `ReadNameSets`, but not on earlier counts. [type: BaseErrorAggregation] [code: BaseErrorAggregation::addBase]
2. A stratifier gives the same stratum for equal arguments, whatever it was asked before. The parser of read names keeps the last
   name that it could read, with the location that it would find again. A name that it cannot read has the default location each
   time. The number of Ns is kept with the record. The size of the position bins and the length of a long homopolymer are set before
   the first locus. [type: BoxedStratifier] [code: CollectSamErrorMetrics::getAggregatorList]
3. The calling thread alone reads loci and variants, draws random numbers, remembers deletions and looks at the qualities.
   [code: CollectSamErrorMetrics::processData, CollectSamErrorMetrics::passLocusBases]
4. The getters of a record give the same result for each caller, except that damaged tags are reported to the first one only. The
   locus iterator has decoded the CIGAR of every record that it gives. Under STRICT the reader has looked at the tags of every
   record. Under SILENT `turn_to` does so with a copy. [entry: EQH-PACKED-TAGS] [branch: LocusThreads::turn_to]
5. Aggregators print nothing. The parser of read names has no log, and the message in `getIndelElement` is for a matching base,
   which no caller has.
   [code: ReadBaseStratification::stratifyIndelLength, BaseErrorCalculator::addBase, IndelErrorCalculator::addBase]
6. The calling thread prints through `Log` while it reads. That waits. [entry: EQH-HELD-MESSAGES] [code: LocusThreads::complete]

**Argument.**

- *Selection.* The caller records the indices of the selected observations in order and the end of the slice for each locus.
  The indices address the aligned, deleted and inserted arrays in exactly the order of `observations`. Empty slices make no calls.
  A failure in the caller still passes the selected prefix to the workers.
- *Counts.* By 1 and 2 a count is a sum over the calls, and the calls are the same as on one thread. Sums that wrap don't depend on
  the order or on the grouping. Each merge of a large private table holds the lock of just one directive and drains the smaller table into the larger
  one, leaving an empty private table. The two tables can exchange places because they have the same directive. No stratifier
  or table of names is exchanged. After the last job the caller adds each total and each private remainder once. A stratum
  exists if one of the calls has it, in whatever aggregation. `getMetrics` sorts the strata.
- *Shared keys.* For two or more directives with byte-identical fields after the first colon, `parseDirective` constructs
  identical stratifiers. By 2 and 4 their calls on a worker all give the same key or all give no key, or the first one fails.
  One evaluation suffices. For a key, the same calculators run in directive order, including the mate lookup on that thread.
  The hash selects just one lock for equal keys, and the map still tests key equality. A worker holds only this lock during
  the updates and no calculator waits on the pool. A batch chooses either private or shared counting once, so jobs that overlap
  the switch cannot lose or duplicate a contribution. After the last successful job each shared row is added once to the
  individual tables, column by column, in addition to the counts made privately and by the caller.
- *The table of names.* Java has one table for all calculators. `updateReadNameSet` fills it from the locus of the call, unless the
  position is that of the last time, although the sequence can be another one. So on one thread the table is that of the locus of
  the call, except when the last call before was at another locus with the same position. Within a sequence the positions rise from
  one locus to the next, so this can happen only at the first call after a locus that does not follow the one before it (`turn_to`
  compares both). From such a locus on, and at the beginning, where the position is 0, the calling thread first waits for all
  batches. It takes over the table of the last one that has filled one, which is the table of a single thread. Then it counts itself
  until a calculator has filled the table again. The positions that follow are higher than that one, so a batch can start with
  `ReadNameSets::none`, which differs from every position. If no calculator uses the table, nobody waits.
- *Damaged records.* By 4 only a damaged record tells who asks first. The calling thread counts a locus with such a record itself,
  in the order of a single thread. No batch has the record.
- *Failures.* On one thread the first failing call ends the run. A batch ends at its first failure, and the batches are taken in
  their order. The bases that the calling thread has passed on before a failure of its own are counted first. So the failure that is
  raised is the first one in the order of the calls. The error is moved, not copied. No file has been written then, on one thread
  neither.
- *Messages.* Each has the number of loci before it. On one thread it is printed if no call at these loci fails. `complete` runs
  after the inputs are closed. It prints exactly these messages, before it raises the failure. `take` prints earlier those up to the
  end of a batch that has not failed. `countLocus` makes the progress line of a locus, the division by a PROGRESS_STEP_INTERVAL of 0
  and the warning at MAX_LOCI after it has passed the locus on. The locus is counted among those before them, so a failure at
  it, or before it, comes in their place, as in Java. The caller reads no locus behind MAX_LOCI.
- *The number of threads.* The pool has the threads that RUPICARD_THREADS and the affinity allow (EQH-POOL). With one,
  `LocusThreads::start` returns `None`.

**Limits.**

- If the only calculators with a table have no stratum for any base, for example OVERLAPPING_ERROR:READ_ORDINALITY and unpaired
  reads, the calling thread counts all alone.
- Up to twice as many batches as threads wait. A batch closes at 2,048 loci or 2,048 selected bases including the whole last
  locus, or earlier to make room. The caller charges every aligned, deleted and inserted observation, including rejected ones,
  to the open batch. On submission its charge transfers to the pending jobs until the outcome is taken, even if counting has
  finished. A batch with no selections is discarded. Before admitting a locus the caller makes room by taking the oldest
  outcomes. Thus the open batch and pending jobs contain at most 1,048,576 observations together, or one larger locus alone.
  A locus requiring the caller waits for all preceding jobs. The input iterator, the next locus being examined and the last
  installed read-name table are outside this bound. After a failure the caller can have read ahead by the queued batches.
- The private tables together retain at most 262,144 entries between batches, divided among the worker lists, the caller and the directives.
  A running job can add at most one entry per counted base per directive before the next merge. The caller checks its own tables after each
  locus it counts. A drained private map keeps its allocation only up to a capacity of twice the sum of its entry limit and
  2,048. The shared totals grow with the distinct strata. For identical stratifiers the shared rows use 1,024
  partitions. Expansion to one key per directive can temporarily hold both representations. Capacity retained after draining, variable-size keys, pending loci,
  records, name tables and the sorted output also cost memory. The entry limit does not bound resident bytes.
- If the calling thread panics, it prints all messages that it holds.
- Java hashes the reads of a locus by identity. EQP-SAM-ERRORS says which mate is taken here.

**Tests.** `threads_count_like_one_thread`, `threads_fail_like_one_thread`, `threads_fail_in_a_later_batch`,
`threads_print_like_one_thread`, `merging_keeps_each_count_once_and_empties_the_other_table`,
`sam_error_metric_threads_budget_counts_rejected_observations_and_allows_one_oversized_locus`,
`sam_error_metric_threads_share_large_keys_and_keep_the_earlier_counts`, `sam_error_metric_threads_keep_the_first_damaged_tag_failure_on_the_caller`,
`sam_error_metric_threads_count_the_selected_prefix_before_a_quality_error`

**Evidence.** The cases of the command against Picard with 1, 2, 3, 4 and 8 processors.

### EQP-TRANSCRIPTS RNA transcript intervals

**Java.**
- `picard/annotation/Gene.java`: `Transcript.assignLocusFunctionForRange:150-165`, `Transcript.addCoverageCounts:173-178`,
  `Transcript.getTranscriptCoordinate:181-193`, `Transcript.inExon:199-206`
- `picard/analysis/directed/RnaSeqMetricsCollector.java`: `PerUnitRnaSeqMetricsCollector.acceptRecord:138-303`

**Rust.**
- `crates/core/src/picard/annotation/gene.rs`: `GeneTranscript::assignLocusFunctionForRange`, `Loci::assign`,
  `GeneTranscript::in_remaining_exons`, `GeneTranscript::addCoverageCounts`, `GeneTranscript::add_exon_coverage`
- `crates/core/src/picard/analysis/directed/rna_seq_metrics_collector.rs`: `PerUnitRnaSeqMetricsCollector::accept_read`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** Each block gives the same locus functions, base counts and coverage array as the position-by-position loops in
`Gene.Transcript` and `PerUnitRnaSeqMetricsCollector`, including updates before a failure.

**Premises.**

1. Exons remain fixed during one call: only `addExon` changes them, and none of these methods calls it.
   [code: GeneTranscript::addExon]
2. For the coverage shortcut all exons are present, not empty, ordered and disjoint, their total length fits a signed 32-bit
   coordinate, and the coverage array can hold the whole transcript. [branch: GeneTranscript::add_exon_coverage]
3. Before the intergenic shortcut, the block length passes the same array check as a block that overlaps a gene.
   The check accounts for at least four bytes per entry in Picard's locus function array.
   [branch: PerUnitRnaSeqMetricsCollector::accept_read]

**Argument.**

- If the array check fails, the collector returns the error before adding any bases from that block.
  When there are no overlapping genes, every element of the initial array stays intergenic. Adding the block length to the two
  wrapping counters gives the same result as incrementing them once per base. There is no change to exon overlap or coverage.
- During locus assignment the cursor discards only exons already examined whose ends precede the current position. None can contain
  a later position. It retains the first future exon, and observes the same early returns and null checks as `inExon`. The position can
  only wrap if the limit is 2^31 - 1. The next index is then the length of the array, so the bounds error comes before the cursor is
  used again. Function precedence and the order of updates stay the same.
- In a valid exon with start `s` and preceding total length `k`, the array index for position `p` is `k + p - s`. Intersecting the
  closed exon with the half-open input range gives one contiguous slice of those indices. Each increments exactly once, with
  wrapping arithmetic. Positions outside exons have no index. The empty range does nothing.

**Limits.** Coverage still excludes the supplied end, even though the caller passes the last aligned position. If a condition of
premise 2 fails, the original loop runs before any shortcut writes, preserving partial writes and errors.
If a transcript fails the coverage size check, the collector processes reads in order and reports the error only
when a read needs that transcript's coverage. Individual array checks do not model the total live JVM heap.

**Tests.** `transcript_intervals_match_individual_positions`, `null_exons_short_circuit_and_errors_keep_partial_writes`,
`a_block_can_be_too_long_for_an_array`, `a_transcript_can_be_too_long_for_an_array`

**Evidence.** 6.3 million calls of the real class against this code, and 8,000 random commands against Picard.

## Reference sequences

### EQP-NON-N-COUNT Bases of a contig counted at once

**Java.**
- `picard/reference/NonNFastaSize.java`: `NonNFastaSize.doWork:81-125`

**Rust.**
- `crates/core/src/picard/reference/non_n_fasta_size.rs`: `NonNFastaSize::doWork`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** The count is the same, and so is the first error, with and without INTERVALS.

**Premises.**

1. Without INTERVALS the mask accepts a position if it is at most the length that the dictionary states for the contig. It
   has no lower bound, but no position below 1 is asked for. It fails only for a negative index of a contig.
   [java: htsjdk/samtools/util/WholeGenomeReferenceSequenceMask.java: WholeGenomeReferenceSequenceMask.get:45-54]
2. A position is counted if it is accepted and its base in upper case is not N.
   [java: picard/reference/NonNFastaSize.java: NonNFastaSize.doWork:81-125]
3. `nextPosition` returns the first accepted position behind the given one, or -1. For the mask without INTERVALS this holds
   because its accepted positions have no gap.
   [java: htsjdk/samtools/util/WholeGenomeReferenceSequenceMask.java: WholeGenomeReferenceSequenceMask.nextPosition:60-66]
   [java: htsjdk/samtools/util/IntervalListReferenceSequenceMask.java: IntervalListReferenceSequenceMask.nextPosition:77-81]
4. With INTERVALS the mask can fail only when it is first asked for a contig, because it then loads the intervals of that contig.
   [java: htsjdk/samtools/util/IntervalListReferenceSequenceMask.java: IntervalListReferenceSequenceMask.ensureSequenceLoaded:83-104]
5. `visit_sequence_chunks` gives the bases of `getSequence` in their order, or its error. [entry: EQH-FASTA-INDEXED]

**Argument.** Without INTERVALS and with an index the bases come in pieces, and `offset` is the number of those before the piece. By
1 the accepted ones are those up to the length in the dictionary, so each piece is cut there. A contig that the dictionary lacks has
the length 0. By 2 the count grows by the number of bases other than `N` and `n`. It is taken in blocks of 128 bases, whose number of
`N` fits into a byte. If a later piece fails, the command fails, and the count is not used. The index of the contig is the same for
all pieces. A negative one is refused only after the whole contig has been read, as Java reads the contig first.

Without INTERVALS and without an index the mask is asked for the last position of a sequence that is not empty. If it accepts that
one, it accepts all others by 1, and the bases are counted as above. In all other cases the loop
begins at position 1. A refused position does not count, and by 3 those up to the next accepted one do not count either, so the
loop goes on there. By 1 and 4 only the first question for a contig can fail, and it is asked as in Java if the sequence is not
empty. The sequences are read in the same order.

**Limits.** None known.

**Tests.** `the_bases_of_a_contig_are_counted_like_one_by_one`, `a_long_contig_is_counted_like_one_by_one`

**Evidence.** Before the pieces: 6,000 random files against Picard, with and without INTERVALS.

### EQP-N-RUNS Runs of N found in blocks

**Java.**
- `picard/util/ScatterIntervalsByNs.java`: `ScatterIntervalsByNs.segregateReference:186-254`

**Rust.**
- `crates/core/src/picard/util/scatter_intervals_by_ns.rs`: `ScatterIntervalsByNs::segregateReference`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** The intervals, the progress lines and the first error are the same.

**Premises.**

1. `visit_sequence_chunks` gives the bases of `getSequence` in their order, or its error. [entry: EQH-FASTA-INDEXED]
2. The reference has an index. [error: ScatterIntervalsByNs::doWork]
3. A base is N in upper case if and only if it is `N`, `n` or `.` before. [java: htsjdk/samtools/util/SequenceUtil.java: SequenceUtil.isNoCall:178-180]

**Argument.** By 3 the upper case that Java makes first is not needed. A run begins where a base differs from the one before it in being
N. A block of 64 bases can contain such a place only if the number of its N is not that of a block which continues the last run, so the others
are skipped. The number fits into a byte. The places are kept and used only after the whole contig has been read, so an error of a
later piece comes before the first interval of the contig, as in Java.

**Limits.** None known.

**Tests.** `a_run_ends_where_the_predicate_changes`

### EQP-DICTIONARY-AHEAD Sequences of a dictionary read ahead

**Java.**
- `picard/util/SequenceDictionaryUtils.java`: `SequenceDictionaryUtils.SamSequenceRecordsIterator`

**Rust.**
- `crates/core/src/picard/util/sequence_dictionary_utils.rs`: `Bases::hash`, `SamSequenceRecordsIterator::new`,
  `SamSequenceRecordsIterator::next_hash`, `SamSequenceRecordsIterator::advance`

**Compared with.** Java, and the same iterator with one thread. Processors: any. Stringency: any.

**Claim.** The calls of `hasNext` and `next` give the same records and the same first failure. What the caller does between two calls
happens before the same failure.

**Premises.**

1. Java reads one sequence in the constructor. Each `next` makes the record of the sequence that was read last, reads the following
   one and returns the record. So a sequence that cannot be read hides the record before it, and `hasNext` says whether there is
   another one. [java: picard/util/SequenceDictionaryUtils.java: SequenceDictionaryUtils.SamSequenceRecordsIterator.next:134-142]
2. Only the calling thread uses the file, and it asks for the sequences in the same order.
   [code: SamSequenceRecordsIterator::advance]
3. A record needs the name and the length of its sequence, and the MD5 needs the bases in upper case. The record is made first, so
   an illegal name fails before the bases are used and before the following sequence is read.
   [java: picard/util/SequenceDictionaryUtils.java: SequenceDictionaryUtils.SamSequenceRecordsIterator.makeSequenceRecord:109-127]
4. The results of the jobs come in the order of the jobs, each once, and a job gives the MD5 of its sequences in their order.
   [code: SamSequenceRecordsIterator::next_hash] [code: Bases::hash]

**Argument.** `read` holds the records of the sequences that have been read and not returned, and `end` what came behind them. By 2
these are the first answers of the file, in order. `advance` leaves with an entry in `read` or with what came behind the last one,
so after it `hasNext` answers as in 1. A failure to read stays in `end` while a sequence before it is left. The `next` that takes
the last sequence returns this failure instead of the record, as in 1. A failure to make a record stands in `read` in the place of
the record, and by 3 nothing is read behind it. By 4 each record gets the MD5 of its own bases.

**Limits.** With threads more is read than Java reads if the caller stops early for another reason than NUM_SEQUENCES, or if the
file grows meanwhile. A warning of the library about a dictionary with a wrong length then can appear for a sequence that Java has
not read. The jobs keep up to 512 MiB in memory, and one more sequence. For each sequence its bases, its name and 256 bytes
for the record and the MD5 count. A job of short sequences ends at 1 MiB, and there are two jobs for each thread. So of a file
with millions of tiny sequences about 17 MiB by this count are in memory with 8 threads.

**Tests.** `sequences_read_ahead_give_the_records_in_order`, `nothing_is_read_behind_a_sequence_without_a_record`,
`millions_of_tiny_sequences_stay_in_the_file`,
`a_sequence_that_cannot_be_read_hides_the_record_before_it`, `no_more_is_read_than_picard_reads`,
`a_buffer_is_empty_after_its_job`

### EQP-FASTA-OUTPUT Text left after a failure

**Java.**
- `picard/reference/NormalizeFasta.java`: `NormalizeFasta.doWork:59-104`
- `picard/reference/ExtractSequences.java`: `ExtractSequences.doWork:89-131`

**Rust.**
- `crates/core/src/picard/reference/normalize_fasta.rs`: `PlainText::encode_block`, `FastaWriter::write`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** The complete output is the same. If reading a sequence fails, or LINE_LENGTH is 0 and a sequence has a second base,
OUTPUT holds the same part of the text as in Java, unless it is compressed.

**Premises.**

1. Java passes on its text in blocks of 131,072 UTF-16 units, and the encoder writes its buffer of 8,192 bytes when the next
   character does not fit. If the border of a block divides a pair of units, the encoder has the character only with the next
   block. [observed: sizes of OUTPUT after failures at chosen places, names with characters of one to four bytes]
2. Nobody closes or flushes the writer after a failure. [java: picard/reference/NormalizeFasta.java: NormalizeFasta.doWork:59-104]

**Argument.** `PlainText` follows premise 1 character by character. For text in ASCII a character is one byte, so all full
buffers but the last one can be written at once. Text is added to the block without a look at its characters as long as
its bytes cannot fill it, because a character has at least as many bytes as units. After that the units are counted.
`finish` writes the rest, as `close` does in Java.

The first form of this writer came with the merge fbec325 and has no commit of its own: `git show -m fbec325` shows it.

**Limits.** With an OUTPUT that ends in .gz, the part that is left can differ, because it depends on when the compressor
gives out its data. A full device is not covered.

**Tests.** `a_failure_leaves_the_part_that_java_leaves`, `zero_width_fails_at_the_second_base`

**Evidence.** Random failing runs with output near multiples of both sizes, against Picard. Nine failing runs of ExtractSequences
against Picard, seven of them with names of four-byte characters: the sizes and the bytes are equal. 199,910 random pieces of
text, ASCII and other, against the first form: the same bytes had left after each piece.

## Variants and fingerprints

### EQP-VARIANT-SEGMENTS Segments of a variant file

**Java.**
- `picard/vcf/processor/VariantIteratorProducer.java`: `Threadsafe.<init>:124-165`, `NonUniqueVariantPredicate.apply:235-259`,
  `OverlapsPredicate.apply:264-269`
- `htsjdk/samtools/util/OverlapDetector.java`: `OverlapDetector.addLhs:68-89`, `OverlapDetector.getOverlaps:179-202`

**Rust.**
- `crates/core/src/picard/vcf/processor/variant_iterator_producer.rs`: `Regions`, `Regions::insert`, `Regions::overlapping`,
  `Threadsafe::withIntervals`, `NonUniqueVariantPredicate::apply`, `OverlapsPredicate::apply`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** Both predicates return Java's result for every variant, and `withIntervals` accepts the same segments.

**Premises.**

1. The spans in one `Regions` are disjoint. For the intervals `uniqued` ensures it, for the segments the test before each
   `insert`. [code: Threadsafe::withIntervals]
2. Two paths of variant files are equal exactly if their URIs are. [java: htsjdk/io/HtsPath.java: HtsPath.equals:235-243]

**Argument.** Disjoint spans that are ordered by their start are ordered by their end as well. So the spans that overlap a query are
those from the first one whose end is not before its start to the last one whose start is not behind its end, and both can be
found by binary search. `addLhs` leaves out an interval with start behind end, and `getOverlaps` finds nothing for such a query. So
do `insert` and `overlapping`. Java looks for the index of a segment with `indexOf`. Segments have no `equals`, so this is the
position in the list, which `Span` keeps. A variant is emitted from the first segment in this order that it overlaps.

**Limits.** If a strategy made overlapping segments, the names in the message of the exception would have another order than the
`HashSet` of Java. The strategies in Picard do not. The debug messages of the predicates are those of Java for the same calls.

**Tests.** `spans_overlap_like_in_the_detector`

### EQP-VCF-CHUNKS Workers for the chunks of a variant file

**Java.**
- `picard/vcf/processor/VariantAccumulatorExecutor.java`: `MultiThreadedChunkBased.start:87-96`,
  `MultiThreadedChunkBased.awaitCompletion:102-112`, `Worker.run:136-156`
- `picard/vcf/processor/VariantProcessor.java`: `VariantProcessor.process:94-107`

**Rust.**
- `crates/core/src/picard/vcf/processor/variant_accumulator_executor.rs`: `MultiThreadedChunkBased`,
  `MultiThreadedChunkBased::start`, `MultiThreadedChunkBased::awaitCompletion`, `Worker::run`

**Compared with.** Java, with the same number N of threads after the options are resolved. Processors: any. Stringency: any.

**Claim.** `process` builds N accumulators and merges their N results in the order in which they were built, as Java does. Each run
assigns the segments to the accumulators as some run of Java's N threads can. For CollectVariantCallingMetrics,
FindMendelianViolations and CollectArraysVariantCallingMetrics the files are the same for every such assignment, also in the order
of their rows, whatever the size of the pool.

**Premises.**

1. Nobody changes the inputs during the run. [assumed: the limits say what happens otherwise]
2. Every accumulator has the keys of all samples or trios from its setup, in the same order, even if it gets no record. With
   GVCF_INPUT there is one sample only, and an accumulator gets its key with the first record that counts for the sample.
   [code: CallingMetricAccumulator::setup, GvcfMetricAccumulator::setup, ArraysCallingMetricAccumulator::setup,
   FindMendelianViolations::buildDetector]
3. A worker has its own readers, and no other thread uses its accumulator before `awaitCompletion` returns. [code: Worker::run]
4. A worker holds `open_query` only while it takes a segment and opens the query for it. [code: Worker::run]
5. While a worker holds `open_query`, it neither submits a job to the pool nor waits for one. Submitting counts as well: if the
   queue is full, `submit` runs a queued job on the calling thread. [assumed: opening a query of a variant file uses no job today]
6. Records with the same contig and start come from one segment.
   [java: picard/vcf/processor/VariantIteratorProducer.java: NonUniqueVariantPredicate.apply:235-259]
7. Each job of the pool runs once and no call waits forever, if the second and the third premise of EQH-POOL hold.
   [entry: EQH-POOL]

**Argument.** Java's threads take the next segment under a monitor, and `open_query` has this role here. Java may start its threads
after all accumulators are built, one after the other or side by side. So a pool of any size, and a worker that runs on the
submitting thread or finds no segment left, give an assignment that Java can have. By 3 each accumulator sees the records of its
segments in Java's order.

The workers share the list of segments, so the first premise of EQH-POOL does not hold for them, and which worker gets which segment
is open. Only 7 is used of that entry. Its second and third premise hold: a worker waits for no result, and no thread that runs a
queued job holds a lock which that job needs. The locks are `open_query`, by 4 and 5, the one of the accumulator, which no other
worker takes, and the one of the errors, which is held for one operation. So every worker ends.

The results do not depend on the assignment. The merge sees N times the same keys by 2, so the order of the rows depends on N only.
With GVCF_INPUT there is at most one row, and it is there if any record counts for the sample, whichever accumulator gets it.
The counts are sums, and the ratios are computed from the merged sums. The violations of a family go into a set that is sorted by
position and keeps the first of several records with the same position. By 6 these are in one accumulator, in the order of the file.

**Limits.** Another N can change the order of the rows, in Picard as well. Memory grows with N, not with the size of the pool. Counts
that are kept as floating point numbers have to stay below 2^53. A reducer that is no sum of counts needs an argument of its own.
If workers fail, the number and the order of their messages, and the approximate line numbers in them, depend on the assignment.
The messages name a worker by the thread that it has in Java: the first has Thread[pool-2-thread-1,5,main]. If premise 5 is false, a
second worker can start on the thread of the first and wait for `open_query` forever. If the inputs change, no assignment need agree
with another.

**Tests.** `any_worker_can_take_any_segment`

**Evidence.** 64,210 random commands against Picard with 1, 2 and 8 processors, of which 26,849 asked for more threads than
processors: two differed, from a cause outside this code. The order of the rows was equal in 96 combinations of 13 to 97 samples or
trios, 1 to 16 threads and 1 to 8 processors, and with `RUPICARD_THREADS=1`. The commands include records at the borders of the
segments, files without an index, intervals, GVCF and one to three failing records.

### EQP-VCF-SUBSET Records of one sample without a copy

**Java.**
- `picard/vcf/PairedVariantSubContextIterator.java`: `PairedVariantSubContextIterator.next:63-90`
- `htsjdk/variant/variantcontext/VariantContext.java`: `VariantContext.subContextFromSamples:533-554`

**Rust.**
- `crates/core/src/picard/vcf/paired_variant_sub_context_iterator.rs`: `Peek::take`

**Compared with.** `subContextFromSample` for every record, as in Java. Processors: any. Stringency: any.

**Claim.** GenotypeConcordance gets from `take` a record with the same position, alleles, filters, quality, attributes and genotype,
or the same error.

**Premises.**

1. The record that is returned as it is has two alleles, no filter and no END, and its span is as long as the reference allele.
   [branch: Peek::take]
2. Its only genotype has the name of the sample and two alleles of the record, one of which is the alternate allele, and that is no
   no-call. [branch: Peek::take]
3. The alleles of a record are distinct, and the only reference allele is the first.
   [java: htsjdk/variant/variantcontext/VariantContext.java: VariantContext.makeAlleles:1667-1696]
4. The command reads the attributes of an input record only through `toString`, which sorts them by name.
   [code: GenotypeConcordance::normalizeAlleles, GenotypeConcordance::writeVcfTuple]

**Argument.** The subset keeps the only genotype. It keeps the alleles that a genotype has and always the reference, so by 2 and 3 it
keeps both, in their order. Everything else is copied. The builder then checks the stop position, the names of the filters and the
alleles of the genotypes. By 1 and 2 these checks pass, and so does the check for a no-call among the alleles. The next record is
read before, in both forms, and asking for the genotype decodes the genotypes where the subset would, so an error comes at the same
place.

**Limits.** The attributes keep the order of the reader. A subset passes them through one more map, which can change the order for a
caller that lists them. All other records take the ordinary path, among them homozygous reference, no-calls, haploid genotypes and
records with an alternate allele that the sample does not have. The condition "no filter" is needed for BCF files: their reader does
not check the names of the filters, but the subset does, and stops at a name with a blank. For VCF files it is stricter than
needed. So is, for all files, the condition that the alternate allele is no no-call (see the limits of EQP-VCF-SITE-ALLELES).

**Tests.** `a_record_of_one_sample_equals_its_subset`, `the_files_are_those_of_picard`

**Evidence.** 105,896 random commands of GenotypeConcordance against the ordinary path, standard error included, without a
difference: every form of a diploid genotype, haploid and triploid ones, unused alleles, END, filters, up to 18 attributes,
unequal reference alleles, with and without OUTPUT_VCF. A BCF file with a blank in the name of a filter: both programs stop, Picard in
`subContextFromSamples`.

### EQP-VCF-STATES One classification for the counts and the output

**Java.**
- `picard/vcf/GenotypeConcordance.java`: `GenotypeConcordance.doWork:323-485`, `GenotypeConcordance.classifyVariants:632-682`,
  `GenotypeConcordance.determineState:949-1009`, `GenotypeConcordance.writeVcfTuple:512-571`

**Rust.**
- `crates/core/src/picard/vcf/genotype_concordance.rs`: `Classification`, `GenotypeConcordance::doWork`,
  `GenotypeConcordance::count_states`, `GenotypeConcordance::classify`, `GenotypeConcordance::writeVcfTuple`

**Compared with.** Java, which determines the states once for the counts and once for the output, and normalizes the alleles in each
of these and once more for the output. Processors: any. Stringency: any.

**Claim.** The counts, the records of the output and the first error are those of Java.

**Premises.**

1. The two records, the samples and the options are the same in all calls for a pair. [code: GenotypeConcordance::doWork]
2. `getStateCode` and `normalizeAlleles` depend on their arguments only and change nothing.
   [code: GenotypeConcordance::getStateCode, GenotypeConcordance::normalizeAlleles]

**Argument.** By 1 and 2 Java's second `determineState` gives the pair of the first, or was not reached because the first failed. So
the writer can take the pair from `classify`, also if neither counter took it. `determineState` replaces a record by null for
`normalizeAlleles` if its state is known already, the writer passes both records. If every record with a known state is missing
anyway, which `same_inputs` tests, the arguments are the same and so is the result. Otherwise `writeVcfTuple` normalizes again, at
the place where Java does, after the test for symbolic alleles. `count_states` has the branches of `classifyVariants` behind its
call of `determineState`. `classifyVariantsWithCounters` and `determineState` call these two functions, and the command does not
use them.

**Limits.** A genotype with low depth, low quality or a filter has a known state but is in the output. Its alleles are normalized
twice. Nothing is kept from one pair to the next.

**Tests.** `the_output_is_the_same_if_each_pair_is_classified_twice`, `the_files_are_those_of_picard`

**Evidence.** The commands for EQP-VCF-SUBSET. 132,929 random commands of GenotypeConcordance and MakeSitesOnlyVcf against Picard:
17 differed, all from known causes outside this code and in the same way as with the ordinary path.

### EQP-VCF-SITE-METRICS Known sites and transitions looked up once

**Java.**
- `picard/vcf/CallingMetricAccumulator.java`: `CallingMetricAccumulator.accumulate:117-130`,
  `CallingMetricAccumulator.updateSummaryMetric:195-279`

**Rust.**
- `crates/core/src/picard/vcf/calling_metric_accumulator.rs`: `Site`, `CallingMetricAccumulator::updateSummaryMetric`,
  `CallingMetricAccumulator::accumulate`

**Compared with.** Java, which asks for the known site and the transition again for each sample. Processors: any. Stringency: any.

**Claim.** After each record the metrics of the summary and of all samples are those of Java, or both throw the same exception.

**Premises.**

1. The record and the sets of known sites do not change during `accumulate`. [type: Site]
2. The lookup depends only on the contig, the start and the set. The set is the one for SNPs exactly if the record is a SNP, in each
   of Java's four branches. [java: picard/vcf/CallingMetricAccumulator.java: CallingMetricAccumulator.updateSummaryMetric:195-279]

**Argument.** All calls of `updateSummaryMetric` for one record take the same of the four branches, because it depends on the record
only. So they ask for the same site and the same alleles. The first call that asks is the one for the summary, which comes first and
does the lookup where Java does. An error ends `accumulate` there. Otherwise the answer is the same for each sample.

**Limits.** The answers are kept for one record. Another record at the same position can be of another type.

**Tests.** `each_sample_gets_the_site_of_the_record`

**Evidence.** The commands of CollectVariantCallingMetrics among those for EQP-VCF-CHUNKS.

### EQP-PLAIN-CALLS Genotypes of nothing but GT

**Java.**
- `picard/vcf/filter/FilterApplyingVariantIterator.java`: `FilterApplyingVariantIterator.next:74-129`
- `picard/vcf/filter/AlleleBalanceFilter.java`: `AlleleBalanceFilter.filter:59-84`
- `picard/vcf/FixVcfHeader.java`: `FixVcfHeader.doWork:116-219`

**Rust.**
- `crates/core/src/picard/vcf/vcf_utils.rs`: `PlainCalls`
- `crates/core/src/picard/vcf/filter/filter_applying_variant_iterator.rs`: `FilterApplyingVariantIterator::keepText`,
  `FilterApplyingVariantIterator::filter_plain`
- `crates/core/src/picard/vcf/filter/allele_balance_filter.rs`: `AlleleBalanceFilter::filter`
- `crates/core/src/picard/vcf/fix_vcf_header.rs`: `discover`

**Compared with.** The same commands with decoded genotypes, which follow Java. Processors: any. Stringency: any.

**Claim.** If `PlainCalls::of` accepts the genotypes of a record, decoding them has no error, `AlleleBalanceFilter` lets the record
pass, and `FixVcfHeader` finds no FORMAT key in them. `filter_plain` gives a record with the same filters, whose genotypes a VCF
writer writes as the same text. All other uses of these genotypes, including a message that shows them, see the decoded ones.

**Premises.**

1. The text is `GT` and, for each sample, a tab, two alleles and `/` or `|` between them. Each allele is a point or one digit
   below the number of alleles of the record. [branch: PlainCalls::of]
2. No allele of the record is a no-call. [branch: PlainCalls::of]
3. A genotype without DP and GQ has the value -1 for them, and the genotype filters ask for nothing else.
   [java: picard/vcf/filter/DepthFilter.java: DepthFilter.filter:39-43]
   [java: picard/vcf/filter/GenotypeQualityFilter.java: GenotypeQualityFilter.filter:41-45]
   [assumed: every caller of `keepText` passes only such filters]
4. The header of the writer declares GT and FT. [branch: FilterApplyingVariantIterator::keepText]
5. The genotypes with changed text are made from those of the record when something else than a VCF writer needs them.
   [code: with_filters]

**Argument.** By 1 the decoder finds one key, as many genotypes as samples and only alleles that exist. Without AD no genotype
counts for the allele balance. GT is not an extended attribute, so there is no key to declare. By 3 all genotypes of the record
fail the same filters, those of a genotype without any value. If there is none, the genotypes stay as they are, because PASS as
the filter of a genotype means none. Otherwise FT is the only other key, and the encoder writes it behind each GT, which it
prints as it was: an index has one digit and no leading zero. A genotype is called and not homozygous for the reference unless
it is one of `./.`, `.|.`, `0/0` and `0|0`. If there is such a genotype, it has failed, and so have all.

**Limits.** `filter_vcf.rs` is the only caller of `keepText`. If premise 3 were false, filters would be missing.

**Tests.** `genotypes_that_stay_text_are_filtered_like_decoded_ones`

### EQP-VCF-SITE-ALLELES Alleles that are not set again

**Java.**
- `picard/vcf/MakeSitesOnlyVcf.java`: `MakeSitesOnlyVcf.subsetToSamplesWithOriginalAnnotations:128-133`

**Rust.**
- `crates/core/src/picard/vcf/make_sites_only_vcf.rs`: `MakeSitesOnlyVcf::subsetToSamplesWithOriginalAnnotations`

**Compared with.** Java, which sets the alleles of the record on a builder that has them already. Processors: any. Stringency: any.

**Claim.** The result is the same record or the same error.

**Premises.**

1. The builder made from a record has its alleles, in their order.
   [java: htsjdk/variant/variantcontext/VariantContextBuilder.java: VariantContextBuilder.<init>:174-196]
2. Setting the alleles has one other effect: `make` then checks the stop position and looks for a no-call among the alleles.
   [java: htsjdk/variant/variantcontext/VariantContextBuilder.java: VariantContextBuilder.alleles:230-234]
3. Setting the genotypes also makes `make` check the stop position, even if no genotype is left.
   [java: htsjdk/variant/variantcontext/VariantContextBuilder.java: VariantContextBuilder.genotypes:459-466]

**Argument.** The list does not change by 1. By 2 and 3 only the search for a no-call depends on the call that is left out. The code
makes this call if there is a no-call among the alleles. If there is none, the search finds nothing.

**Limits.** The argument needs `genotypes`. With `genotypesNoValidation` the stop position would not be checked. No file leads to
the call that the code keeps, so no test of the command can reach it. `AbstractVCFCodec.parseSingleAltAllele` leaves out a no-call
in ALT. The codec for BCF files does not, but like the other one it sets the alleles on a builder, whose `make` then stops there.

**Tests.** `a_site_is_the_same_if_its_alleles_are_set_again`

**Evidence.** 45,256 random commands of MakeSitesOnlyVcf against the form that sets the alleles, without a difference, and the
commands against Picard for EQP-VCF-STATES. VCF and BCF files with a no-call as REF or ALT: the same sites or the same error from
the reader in both programs.

### EQP-FINGERPRINT-ORDER A sorted map for a fingerprint

**Java.**
- `picard/fingerprint/Fingerprint.java`: `Fingerprint.add:68-70`, `Fingerprint.merge:75-91`
- `picard/fingerprint/HaplotypeBlock.java`: `HaplotypeBlock.compareTo:148-155`, `HaplotypeBlock.hashCode:164-170`

**Rust.**
- `crates/core/src/picard/fingerprint/fingerprint.rs`: `Calls`, `Calls::of`, `java_tree`, `NativeFingerprint::sorted_pairs`

**Compared with.** `Calls::Tree` with the model of Java's tree and of the set of `merge`. Processors: any. Stringency: any.

**Claim.** While no block of a fingerprint starts or ends below zero, a sorted map gives the entries of Java's tree, and `merge` takes
its steps in the same order. The first other block that comes changes the map into the tree that Java has then.

**Premises.**

1. `compareTo` subtracts starts and ends. The difference of two numbers that are not negative does not wrap. So the order of such
   blocks is that of the chromosome, the start and the end. [java: picard/fingerprint/HaplotypeBlock.java:
   HaplotypeBlock.compareTo:148-155] [branch: NativeFingerprint::put, Calls::of]
2. No block changes when it is in a map, and fingerprints take only blocks of a map. [code: HaplotypeMap::addHaplotype]
3. Nothing is removed from a fingerprint. Each entry has its number, which a later `put` for the same key does not change, as the key
   itself. [code: NativeFingerprint::put]
4. `objects_order` gives the order of a `HashSet` with distinct elements. [model: hash_map]

**Argument.** In a total order what a `TreeMap` finds, and the order of its entries, do not depend on the shape of the tree. The shape
depends only on the keys and the order in which they came. `java_tree` adds them again in this order, so it makes Java's tree.
A search for a block below zero finds nothing in either, because `compareTo` gives 0 only for equal positions.
The set of `merge` gets the keys of this fingerprint and then those of the other one that are new. The values are looked up before
the loop. Its steps add only their own key, and no key comes twice, so Java finds the same values.

**Limits.** None.

**Tests.** `a_sorted_map_and_the_tree_give_the_same`, `contradictory_order_follows_the_tree`

### EQP-FINGERPRINT-FILES Fingerprints of files on threads

**Java.**
- `picard/fingerprint/FingerprintChecker.java`: `FingerprintChecker.fingerprintFiles:697-760`

**Rust.**
- `crates/core/src/picard/fingerprint/fingerprint_checker.rs`: `FingerprintChecker::fingerprintFiles`,
  `FingerprintChecker::fingerprintFile`, `Packet`, `Packet::pack`, `Packet::restore`, `WorkerMap`, `WorkerMap::snapshot`,
  `WorkerMap::checker`, `Blocks`
- `crates/core/src/picard/fingerprint/haplotype_block.rs`: `BlockImage`, `BlockImage::of`, `BlockImage::block`
- `crates/core/src/picard/fingerprint/snp.rs`: `SnpImage`, `SnpImage::of`, `SnpImage::snp`

**Compared with.** Java with NUM_THREADS=1. Processors: any. Stringency: any.

**Claim.** For every NUM_THREADS the map has the entries that Java's map has, with bit-identical likelihoods, and the order of
iteration that Java's has with one thread. The messages are those of Java with one thread, in the same
order, but the count in the DEBUG message "Processed file" and the place of lines like "Processed 100 out of 250" can differ.

**Premises.**

1. The fingerprint of a file depends only on the file, the haplotype map and the settings of the checker, not on other files.
   [code: FingerprintChecker::fingerprintSamFile, FingerprintChecker::fingerprintVcfWithIndex]
2. `snapshot` and `checker` carry over every field. The code that takes them names all fields of each type, so it does not compile
   with a field that it does not know. [code: WorkerMap::snapshot, WorkerMap::checker, BlockImage::of, SnpImage::of]
   - Checker: the map and all settings. The set of the files that have had their warning is the same one for all copies.
   - Map: the header and the blocks in order. The tables of a map and its list of intervals come from these when a block is added.
     No code changes a block that is in a map. [code: HaplotypeMap::addHaplotype]
   - Block: the frequency of the allele, the frequencies of the haplotypes, the SNPs in the order of their names, and, apart from
     them, the first SNP, the chromosome, the start and the end. If a block gets a name twice, the second SNP replaces the
     first one in the table of names only. So the first SNP and the ends can be those of a SNP that the block does not contain.
   - SNP: the name, the place, the alleles, the frequency, the panels and the genotypes.
3. `Packet` holds every field of a fingerprint: the sample, the text, and for each entry its block, the block of its model and the
   state of the model. The source is that of the file. [code: Packet::pack, Packet::restore]
   - A block is named by its number in the map, not by the place of its first SNP, which can belong to another block. The two
     blocks of an entry can differ if two blocks of the map are equal. A block or a SNP of another map is an error.
     [error: Blocks::number, Blocks::place]
   - The entries come with the numbers of the order in which their haplotypes were added, so `restore` builds the same map again,
     or the same tree. That matters if two haplotypes start 2^31 or more apart, because the comparison then contradicts itself.
     [code: NativeFingerprint::numbered, NativeFingerprint::set_numbered] [test: contradictory_order_follows_the_tree]
   - A model is one of three classes. Its state is the likelihoods with the SNP, or the logarithms, or these with the counts.
     The other values of a model come from the logarithms when they are needed. Another class is an error.
     [error: Packet::pack]
4. The order of the map after `putAll` for each file. [model: concurrent_hash_map]
5. The checker has no limit of reads per locus, or 1 would not hold. Only ExtractFingerprint sets one, and it reads its file without
   `fingerprintFiles`. [code: ExtractFingerprint::doWork]
6. A worker keeps all lines that it prints for a file, those of RuHTSJDK too. [entry: EQH-HELD-MESSAGES] The caller prints them with
   the result, so in the order of the files. The line "Processed 100 out of" follows those of its file.
   [code: FingerprintChecker::fingerprintFiles]
7. Java logs nothing more about a file that fails. The line "A thread failed:" of its pool does not appear here.
   [observed: CrosscheckFingerprints with STRICT and a read without a read group]

**Argument.** Java puts the entries of a file into a `ConcurrentHashMap` when the file is done. With one thread this is the order of
the files. Worker i reads files i, i + workers and so on. It must hand each result to the caller before starting
another. The caller takes result j from worker j modulo workers, so it sees exactly the original file order and
retains at most one waiting packet per worker. Each handoff depends only on earlier handoffs. The first failure
is retained while the remaining workers finish. `restore` copies the logarithms as they are and does not normalize them
again, so no value is rounded twice. An error is that of the first file with one, wrapped as Java's `ExecutionException` is.

Java goes on with the other files if one fails, and prints their messages. So does the caller here. The set of files that have been named
because of reads without a read group belongs to the checker in Java. Here all workers share it with the checker that made them,
so a file is named once, also if it is given twice or read again for SECOND_INPUT.

**Limits.**

- With more than one thread, Java's order and the choice between several errors depend on the timing of the threads. Here they do not.
- A positive limit of reads, LENIENT and DEBUG use one worker. So the draws, the warning about a file that is given twice and the
  number of files in a DEBUG line do not depend on time. In Java they do if there are several threads. For DEBUG the number is that
  of a run in which NUM_THREADS jobs, but not more than eight, begin together.

**Tests.** `threads_give_the_fingerprints_of_a_loop_over_the_files`, `a_file_is_named_once_for_its_reads_without_a_group`. The first
test of EQP-FINGERPRINT-COPIES compares every field of a map and of its fingerprints with the copies, in both directions, for random
maps, half of them with names that come twice.

**Evidence.** CrosscheckFingerprints and others of the identity cases with NUM_THREADS above 1.

### EQP-FINGERPRINT-TRIALS Trials that compute only the LOD

**Java.**
- `picard/fingerprint/CalculateFingerprintMetrics.java`: `CalculateFingerprintMetrics.getFingerprintMetrics:146-219`,
  `CalculateFingerprintMetrics.randomizeFingerprint:224-239`
- `picard/fingerprint/FingerprintChecker.java`: `FingerprintChecker.calculateMatchResults:879-946`

**Rust.**
- `crates/core/src/picard/fingerprint/calculate_fingerprint_metrics.rs`: `CalculateFingerprintMetrics::getFingerprintMetrics`,
  `CalculateFingerprintMetrics::remaining_trials`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** For every fingerprint the metrics have the bits of Java's, and a failure is Java's, although only the first of the 100
trials computes the results of the loci and the LODs for a tumor. The others leave them out.

**Premises.**

1. Of the result of a trial Java uses only the LOD, the difference of two sums that take nothing from what is left out.
   [java: picard/fingerprint/CalculateFingerprintMetrics.java: CalculateFingerprintMetrics.getFingerprintMetrics:146-219]
   [java: picard/fingerprint/FingerprintChecker.java: FingerprintChecker.calculateMatchResults:879-946]
2. What is left out prints nothing and changes nothing that is used later. The models with logarithms have computed all derived
   values when their logarithms were set. [code: HaplotypeProbabilitiesUsingLogLikelihoods::set_logs_with,
   FingerprintChecker::calculateMatchResultsWithOptions]
3. All trials compare the same fingerprint with one that has the same blocks as keys and models of one class. They differ only in
   the likelihoods of that second fingerprint. [code: CalculateFingerprintMetrics::randomizeFingerprint]
4. No likelihood makes what is left out fail. It fails if a SNP is not in its block, if two blocks differ or if a chromosome has no
   name. The functions on likelihoods that it calls fail only for arrays of the wrong length, and all have three elements.
   [code: HaplotypeProbabilities::getMostLikelyGenotype, HaplotypeProbabilities::shiftedLogEvidenceProbabilityGivenOtherEvidence,
   LocusResult::compareTo]

**Argument.** The first trial computes everything, in Java's order. If what the others leave out can fail, it fails there, as in Java.
If it does not, it would not fail in a later trial either, because of 3 and 4. Then it has no effect, because of 1 and 2. For a sequence, likelihood or genotype model on its own nonnegative key,
the sorted keys are unchanged by rebuilding the fingerprint. Each trial still draws one permutation per entry in key
order, with the same generator and arguments. Its first index and the order of the other two identify one of six
permutations. The first use of each builds the same model, including the underflow check, and records either
absence of evidence or both double addends. The model depends only on that entry and its permutation.
Reusing the addends preserves each addition, the subtraction, and the order of pushes into RunningStat. Other
models, unlike keys and negative positions keep the full rebuild.

**Limits.** None.

**Tests.** `trials_and_threads_give_the_metrics_of_complete_trials_in_turn`, `a_trial_that_only_the_rows_can_stop_fails_as_in_java`

**Evidence.** The identity cases of CalculateFingerprintMetrics.

### EQP-FINGERPRINT-COPIES Fingerprints computed on copies

**Java.**
- `picard/fingerprint/CalculateFingerprintMetrics.java`: `CalculateFingerprintMetrics.doWork:124-144`

**Rust.**
- `crates/core/src/picard/fingerprint/calculate_fingerprint_metrics.rs`: `CalculateFingerprintMetrics::allMetrics`
- `crates/core/src/picard/fingerprint/fingerprint_checker.rs`: `FingerprintChecker::onCopies`

**Compared with.** The loop of `allMetrics` for one thread. Processors: any. Stringency: any.

**Claim.** The metrics, their order and the failure are the same for every number of threads.

**Premises.**

1. The metrics depend only on the fingerprint. The generator of the trials is new for each one, with a fixed seed. Nothing is printed.
   [code: CalculateFingerprintMetrics::getFingerprintMetrics]
2. A copy has every field of its fingerprint, and the map of the copy has every field of the map of the checker. The list of the
   fields is in premises 2 and 3 of the other entry. [entry: EQP-FINGERPRINT-FILES]
3. The blocks of a fingerprint are those of the map of the checker, which `fingerprintFiles` has given it. Merging adds none.
   [code: NativeFingerprint::mergeFingerprintsBy] A block that the map does not have leaves the fingerprint without a result.
   [branch: Blocks::number]
4. A computation that fails has no result. [branch: FingerprintChecker::onCopies]

**Argument.** The results are stored by the number of the fingerprint, so the order of the threads does not matter. The calling
thread goes through the fingerprints in order and computes those without a result from the originals. So the first failure is that of
the loop, with its message.

**Limits.** After a failure, the threads may have computed fingerprints that the loop does not reach. This has no effect.

**Tests.** `trials_and_threads_give_the_metrics_of_complete_trials_in_turn`, `threads_fail_at_a_block_without_its_first_snp`

**Evidence.** The identity cases of CalculateFingerprintMetrics with several read groups and several numbers of CPUs.

## Adapters and barcodes

### EQP-ADAPTER-SEARCH Search for an adapter

**Java.**
- `picard/util/ClippingUtility.java`: `ClippingUtility.findIndexOfClipSequence:292-317`

**Rust.**
- `crates/core/src/picard/util/clipping_utility.rs`: `CLASSES`, `AdapterClasses`, `AdapterClasses::differs`,
  `ClippingUtility::findIndexOfClipSequence`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** The method returns Java's index for all reads, adapters, minimum lengths and error rates. MarkIlluminaAdapters and others
use it through `AdapterMarker`.

**Premises.**

1. `CLASSES[a] == CLASSES[b] != 0` exactly if `basesEqual(a, b)`. [test: the_table_agrees_for_all_pairs_of_bytes]

**Argument.** Java accepts a start unless the number of differences, counted base by base, exceeds `allowed` right after an
increase. The number only grows. So this happens at some base exactly if the final number is positive and exceeds `allowed`, and
it is enough to compare after each block of 16 bases. `(class ^ class') & mask` is zero exactly for equal bases and for a
no-call of the adapter. An adapter base that equals nothing gets the class 255, which no read base has.

**Limits.** None. A negative `allowed` and a start behind the read are covered by the argument.

**Tests.** `blocks_give_the_index_of_the_java_loop`, `the_table_agrees_for_all_pairs_of_bytes`

### EQP-BARCODE-DISTANCE Distance of a barcode

**Java.**
- `picard/util/SingleBarcodeDistanceMetric.java`: `SingleBarcodeDistanceMetric.hammingDistance:65-85`

**Rust.**
- `crates/core/src/picard/util/single_barcode_distance_metric.rs`: `SingleBarcodeDistanceMetric::hamming_distance`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** The method returns Java's distance, or fails with its exception, for all barcodes, reads, qualities and limits.

**Premises.**

1. `bases_equal` is `basesEqual`. [entry: EQP-ADAPTER-SEARCH]

**Argument.** Java counts from left to right and stops when the count is above the limit `m`, so it returns the smaller of the full
count and `m` + 1. If `m` is 2^31 - 1, no count is above it, so Java returns the full count, and `most` is `m`. If `m` is negative, it
returns 0. Java reads a quality only for a base that is called and equal to that of the
barcode. So a quality array that is too short fails only at such a base behind its end, and only if the count has not passed the limit
before. The last loop looks for that base with the count of the bases before it.

**Limits.** The claim is about this method only. The free distance has Java's structure and wraps at limits near 2^31 - 1, as in Java.

**Tests.** `hamming_distance_stops_and_fails_like_the_loop`

## Illumina converters

ExtractIlluminaBarcodes, IlluminaBasecallsToFastq, IlluminaBasecallsToSam, CollectHiSeqXPfFailMetrics and MarkIlluminaAdapters. With
NUM_PROCESSORS above 1, the output of Java depends on the timing in two places: the adapters that are kept, and what a failed
command reports and leaves. So these entries compare with Java with NUM_PROCESSORS=1.

### EQP-TILE-JOBS Tiles on worker threads

**Java.**
- `picard/illumina/ExtractIlluminaBarcodes.java`: `ExtractIlluminaBarcodes.doWork:159-232`
- `picard/illumina/SortedBasecallsConverter.java`: `SortedBasecallsConverter.processTilesAndWritePerSampleOutputs:119-127`
- `picard/illumina/quality/CollectHiSeqXPfFailMetrics.java`: `CollectHiSeqXPfFailMetrics.doWork:177-280`

**Rust.**
- `crates/core/src/picard/illumina/extract_illumina_barcodes.rs`: `for_each_tile`, `ExtractIlluminaBarcodes::doWork`
- `crates/core/src/picard/illumina/sorted_basecalls_converter.rs`: `SortedBasecallsConverter::new`,
  `SortedBasecallsConverter::processTilesAndWritePerSampleOutputs`
- `crates/core/src/picard/illumina/quality/collect_hi_seq_x_pf_fail_metrics.rs`: `CollectHiSeqXPfFailMetrics::doWork`

**Compared with.** Java with NUM_PROCESSORS=1, whose pool runs the tasks one after the other. Processors: any. Stringency: has no
influence.

**Claim.** `for_each_tile` runs every job exactly once and returns the results of a loop over the jobs, for every number of threads.

**Premises.**

1. A job changes only itself and shared state whose final value does not depend on the order of the jobs: the converter, the
   lookups, the counts of poor qualities, which are atomic sums, and the positions of a flow cell, which are read once and then
   constant. [entry: EQP-ADAPTER-ORDER, EQP-BARCODE-LOOKUP] [code: BclQualityEvaluationStrategy::logQuality, LocationCache::read]
2. The files that a job writes are its own: one for the lane and the tile in ExtractIlluminaBarcodes, and the temporary files of its
   collections in the sorted converter. [code: ExtractIlluminaBarcodes::getBarcodeFile, TileProcessor::createSortingCollection]
   If the file of a tile is a link to that of another one, ExtractIlluminaBarcodes uses one worker.
   [code: ExtractIlluminaBarcodes::doWork]
3. A job waits for no job behind it. [entry: EQP-CONVERSION-TURNS]

**Argument.** The iterator behind the lock hands out each job once, in ascending order. The result has the place of its job, and the
callers go through the results in this order. A thread that the system refuses leaves its jobs to the others, of which the calling
thread is one. The numbers of processors, of threads of this program and of files that can be open only bound the number of workers.

CollectHiSeqXPfFailMetrics of Java opens the files of all tiles before it reads the first one. Here a worker opens those of its
tile. The first failure to open one, in the order of the tiles, is raised after all jobs and before any failure to read. So the
command ends as in Java, and no metrics have been written by then. On an open failure the command keeps empty entries
through the failing tile, as Java does before submitting any jobs. The pass over the entries replaces existing tiles in
place and appends new tiles in order, preserving the order of Java's two `LinkedHashMap` instances on repeated calls.

A job prints its lines at once, as a task of Java does. With one worker they have the order of the jobs, and with more
than one Java's order is that of its threads as well.

**Limits.**

- With several lanes, ExtractIlluminaBarcodes of Java runs the tiles of the earlier lanes again for each later one, and prints their
  lines again. RuPicard reads each tile once per lane entry. It repeats the extraction line and any
  "Error processing tile" message with its causes for each submission. It omits repeated parser diagnostics.
- If a tile cannot be opened, CollectHiSeqXPfFailMetrics of Java prints no line about a tile. Here the others have theirs. With
  VERBOSITY=DEBUG Java's lines about the parsers of all tiles come before the first tile.
- A panic becomes a `RuntimeException` of its job. It has no counterpart in Java, where an `Error` of a task takes the same way.
- With PROB_EXPLICIT_READS between 0 and 1, the rows of the detailed metrics are drawn at random, in Java too.
- Two log lines of CollectHiSeqXPfFailMetrics have no counterpart. "Got unexpected fail Reason" cannot come: the constructor of
  `ReadClassifier` gives `failClass` one of four values, and the `switch` has a case for each. "Parent thread encountered problem
  submitting ..." comes if the system refuses a thread, and Java then ends with 2. No input leads there, because the calls in this
  `try` only hand over the tasks and wait. Here the other threads do the work.

**Tests.** `every_job_runs_once_and_a_panic_is_its_own_failure`, `failed_tile_keeps_a_partial_line_and_repeats_the_error`

### EQP-CONVERSION-TURNS Turns of the tasks that convert

**Java.** None. With NUM_PROCESSORS above 1 Java has no order between its tasks, and with 1 it needs no turns.

**Rust.**
- `crates/core/src/picard/illumina/basecalls_converter.rs`: `ConversionOrder`, `ConversionOrder::wait`, `Turn`, `Turn::is_next`,
  `Turn::wait`, `Turn::drop`

**Compared with.** A loop over the tasks. Processors: any. Stringency: has no influence.

**Claim.** `Turn::is_next` is true for task `k` exactly if all tasks below `k` have ended. `ConversionOrder::wait` and `Turn::wait`
return once this holds or `settled` is true, and they always return.

**Premises.**

1. The tasks have the numbers 0, 1, 2, ... without a gap, and all tasks below `k` exist before task `k` starts.
   [code: SortedBasecallsConverter::processTilesAndWritePerSampleOutputs, UnsortedBasecallsConverter::submit]
2. The tasks of a thread start in ascending order, and an unfinished task that has not started is behind all that have.
   [code: for_each_tile, WriterThreads::serve]
3. `settled` stays true once it is true, and the thread that makes it true calls `announce` afterwards.
   [code: ClusterDataToSamConverter::mark_adapters]

**Argument.** `next` is the smallest number that has not ended: `drop` inserts a number into `later` and moves `next` over all
numbers that follow without a gap. A `Turn` is dropped when its task returns, fails, panics or never runs, so every number arrives.
Waiting, announcing and dropping use the same lock, so no wake-up is lost.

There is no deadlock, because the lowest task that has not ended never waits. By 2 it is not stuck behind another one either:
`for_each_tile` hands out the lowest task first. A writer thread gets ascending tasks, so its first unfinished task is lower than
all others in its queue. A request that writes kept records waits too, but no task waits for it, and on each thread it is behind all
tasks that it can wait for.

**Limits.** None.

**Tests.** `a_turn_comes_after_all_earlier_tasks`, `a_settled_order_ends_the_wait`

### EQP-ADAPTER-ORDER Adapters in the order of one thread

**Java.**
- `picard/illumina/ClusterDataToSamConverter.java`: `ClusterDataToSamConverter.convertClusterToOutputRecord:237-305`
- `picard/util/AdapterMarker.java`: `AdapterMarker.adapterTrimIlluminaSingleRead:202-206`,
  `AdapterMarker.adapterTrimIlluminaPairedReads:244-249`, `AdapterMarker.tallyAndFixAdapters:231-239`,
  `AdapterMarker.tallyFoundAdapter:279-328`, `AdapterMarker.fixAlreadySeenReads:330-340`

**Rust.**
- `crates/core/src/picard/illumina/cluster_data_to_sam_converter.rs`: `ClusterDataToSamConverter::new`,
  `ClusterDataToSamConverter::mark_adapters`, `ClusterDataToSamConverter::settled_by`
- `crates/core/src/picard/illumina/unsorted_basecalls_converter.rs`: `TileRecordToWriterPump::run`,
  `TileRecordToWriterPump::submit`, `write_all`
- `crates/core/src/picard/illumina/illumina_basecalls_to_sam.rs`: `SAMFileWriterWrapper::can_change`,
  `SAMFileWriterWrapper::freeze`
- `crates/core/src/picard/util/adapter_marker.rs`: `AdapterMarker::mark`, `AdapterMarker::matches`

**Compared with.** Java with NUM_PROCESSORS=1 and MAX_RECORDS_IN_RAM divided by the NUM_PROCESSORS of this program, rounded down, at
least 1. Processors: any. Stringency: has no influence.

**Claim.** Every record that IlluminaBasecallsToSam writes has the XT tag of Java, in SAM, BAM and CRAM files.

The marker counts the adapters that it finds. When it has counted 100, its *threshold*, it keeps only the most frequent ones and
removes the tags of the others from the earlier records that it still holds.

**Premises.**

1. The turns are in the order in which Java converts the clusters: with SORT a task is a tile, otherwise a group of a tile.
   [entry: EQP-CONVERSION-TURNS, EQP-BARCODE-GROUPS]
2. At the threshold the marker keeps a part of its list, and changes nothing after that.
   [java: picard/util/AdapterMarker.java: AdapterMarker.tallyFoundAdapter:279-328]
3. Each adapter is tried on its own: whether it matches does not depend on the others in the list.
   [java: picard/util/ClippingUtility.java: ClippingUtility.adapterTrimIlluminaSingleRead:109-121]
   [java: picard/util/ClippingUtility.java: ClippingUtility.adapterTrimIlluminaPairedReads:204-239]
4. With SORT the records in temporary files are those of Java when the threshold is reached. A collection belongs to one tile and
   one output, gets its records in the order of the clusters, and is written whenever it is full. [entry: EQP-SORT-USERS]
5. A file is made from the records as they are when its writer converts them. For SAM and BAM that is when they are written, for
   CRAM when their slice is complete, which only the next record for this file or its end can bring about. The slices are those of
   Java. [entry: EQP-HELD-MARKS]
6. `matches` sets the XT tag of a record back to the value that it had before the search, if it found an adapter. Without a find
   the search does not set the tag. [code: AdapterMarker::matches]

**Argument.** Before the threshold, only the task whose turn it is calls `adapterTrimIllumina...`, so the calls that count adapters
have Java's order. Java's call is `mark` and then `tallyAndFixAdapters`. Any other task first calls `matches`, which counts nothing
and by 6 leaves the records as they were. If no adapter of the present list matches, then by 3 none of a part of this list does. So
the result is final, and Java's call would not have counted anything. If one matches, the task waits for its turn or for the
threshold. From then on the list is constant, and a result depends only on the record. The threshold, the shorter list and the
correction of earlier records change under one lock.

What remains are the earlier records that the marker cannot correct any more, because they have been written. A record gets a tag
before the threshold only in its turn, so all of them are from tasks that have ended or from the present one. With SORT the written
ones are those of premise 4, and the files are made after all conversions. Without SORT these are all, because Java writes each
record right after its conversion.

By 5 the marker still corrects a written record in a slice of a CRAM file that is not complete. `can_change` tells whether a file
has such a record that the marker holds. The next record for this file can complete the slice, so it matters whether the threshold
comes before this record in Java's order. As long as that is open, a task keeps the records for such a file back and converts the
next cluster. It does so in its turn as well, because the tasks behind it need its conversions, not its writing. When the marker
counts an adapter, `mark_adapters` first calls `settle`, which writes what has been kept, and `run` writes the counted record at
once. So the marker holds none of the records that are kept. A file without a record that can change has only records in their last
state. The order of the tasks does not matter for it, and it gets each record at once.

- *In the task.* The kept records are written when the threshold is reached. No task that Java runs later can have reached it, so
  the corrections come first. They are also written when they are too many. The task then first waits for its turn or for the
  threshold. All tasks that Java runs before have then made their corrections.
- *After the task.* What it still keeps is written by a second request for the same thread, behind the conversions of the whole
  tile. This waits until all earlier tasks have ended or the threshold is reached. If the threshold was in an earlier task, by
  `settled_by`, the corrections come first. Otherwise it is in a later task or never. Then `freeze` keeps the corrections out of the
  slices that these records complete. A slice that stays open gets them afterwards, as in Java.
- *Order in a file.* A tile has one task for each file, and the next tile is submitted after all requests of this one. So the kept
  records come before those of the next tile.

The files are closed after all tasks, in both programs, so the last slices have all corrections.

A task keeps at most MAX_RECORDS_IN_RAM / NUM_PROCESSORS clusters, divided by the number of files of a thread, and none if there is
only one thread or if two outputs are one file. So all tasks together keep at most MAX_RECORDS_IN_RAM clusters.

**Limits.**

- With several processors Java counts whichever adapters come first. For 24 tiles and 16 processors, 20 runs had four different
  results, and Java with one processor had another one. RuPicard always has the last one.
- A collection that is full before the threshold makes the tags depend on NUM_PROCESSORS, in Java and here, because the collections
  have MAX_RECORDS_IN_RAM / NUM_PROCESSORS / outputs records.
- After a failed write to a BAM file, see EQP-FAILED-CONVERSIONS.
- The kept clusters need memory: with several processors, CRAM output and SORT=false, up to MAX_RECORDS_IN_RAM clusters until the
  threshold is reached. In a run without many adapters and with 8 threads the peak was 815 MB instead of 483 MB with 8 outputs
  (+69 %), and 692 MB instead of 656 MB with 25 outputs (+5 %). A smaller MAX_RECORDS_IN_RAM lowers this and leaves the files as
  they are.

**Tests.** `the_adapters_do_not_depend_on_the_number_of_workers`, `a_slice_has_the_changes_of_all_earlier_tasks`,
`a_counted_record_is_not_kept`, `a_kept_record_is_on_the_right_side_of_the_choice`, `a_search_for_adapters_keeps_the_tag`

**Evidence.** 576 comparisons of 72 run folders whose tiles have 12 to 386 groups, with 1 to 8 processors, against Java. 4,000
records in memory for 25 outputs, with 1, 2, 4, 8 and 16 processors: 620 to 648 records with a tag, equal to Java with 4,000 divided
by this number. 126 cases with 1, 2, 8 and 16 processors: SAM, BAM and CRAM, with and without SORT, 1 to 41 outputs, a molecular
index in XT, and the threshold in the first tile, near the end of the first slices, behind them, or never. All files were equal to
those of Java. SORT=false with kept records: 89 run folders to CRAM with 1, 2, 3, 4, 8 and 16 processors and four values of
MAX_RECORDS_IN_RAM from 16 to 500,000, 3,916 runs, and 864 runs with an output that fails: equal to Java.

### EQP-HELD-MARKS Marks that are taken back after writing

**Java.**
- `picard/illumina/MarkIlluminaAdapters.java`: `MarkIlluminaAdapters.doWork:154-252`
- `picard/illumina/IlluminaBasecallsToSam.java`: `IlluminaBasecallsToSam.SAMFileWriterWrapper.write:624-629`
- `picard/util/AdapterMarker.java`: `AdapterMarker.fixAlreadySeenReads:330-340`
- `htsjdk/samtools/CRAMContainerStreamWriter.java`: `CRAMContainerStreamWriter.writeAlignment:100-105`

**Rust.**
- `crates/core/src/helpers/written_reads.rs`: `WrittenReads`, `WrittenReads::write`, `WrittenReads::update`,
  `WrittenReads::can_change`
- `crates/core/src/picard/illumina/mark_illumina_adapters.rs`: `MarkIlluminaAdapters::doWork`
- `crates/core/src/picard/illumina/illumina_basecalls_to_sam.rs`: `SAMFileWriterWrapper::write`, `SAMFileWriterWrapper::close`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** A writer of MarkIlluminaAdapters or IlluminaBasecallsToSam converts every record in the state that it has in Java at this
place of the file, if the calls of the marker and the writes have the order of Java. The histogram of MarkIlluminaAdapters has the
same counts.

**Premises.**

1. The marker changes a record of an earlier call only in the call that reaches the threshold.
   [java: picard/util/AdapterMarker.java: AdapterMarker.tallyFoundAdapter:279-328]
2. After a call, the marker has a handle of a record only if a later call may change it. It drops all handles in the call that
   reaches the threshold, after the changes and under the same lock. [code: AdapterMarker::tallyAndFixAdapters]
3. A writer for CRAM converts a record when its slice is complete, and the slices are those of Java. The other writers convert it at
   once. A writer drops its handle of a record when it has converted it, and converts the records in their order.
   [java: htsjdk/samtools/CRAMContainerStreamWriter.java: CRAMContainerStreamWriter.writeAlignment:100-105]
   [observed: see the evidence]

**Argument.** In Java the marker and the writer have the same object. Here the marker has the record, and the writer a copy.
`WrittenReads` has a handle of both until one of the two others drops its own. If the writer does, the copy has been converted. If
the marker does, the record has its last state, and `update` moves it into the copy. The records with a changed state that still
matter are all released at once by 2, and the writer releases the copies from the front, so `update` can stop at the first pair that
nobody has released.

The two states can differ only after the call of premise 1. `write` calls `update` before it hands over the next record, and
`update` also comes before a writer is closed. Nothing else completes a slice. So the copy has the state of the record whenever the
writer looks at it. After the threshold the marker holds nothing, and a record goes to the writer without a copy.

The writer sets the header of a record. In Java this reaches the object of the marker too, so `write` copies the record back.

While `frozen` is set, `update` does nothing, so the slices that are completed have the state before the changes. EQP-ADAPTER-ORDER
says when that is the state in Java.

The histogram counts a record when it is written, in both programs, and does not follow later changes.

**Limits.** With PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN below 1 the marker keeps all records with an adapter, as in Java.
The order of the calls in IlluminaBasecallsToSam is the subject of EQP-ADAPTER-ORDER.

**Tests.** `a_mark_can_go_until_the_slice_is_complete`, `a_frozen_slice_keeps_the_marks_from_before_the_choice`,
`only_cram_files_can_change`, `a_mark_can_go_until_the_file_is_closed`

**Evidence.** 96 runs of MarkIlluminaAdapters against Java: pairs, single reads and records with tags of every type, to SAM, BAM and
CRAM, with thresholds from -1 to 9,000 and one or two adapters to keep. The files and the histograms are equal. In the CRAM files
with 700 and 3,000 the threshold is behind the first slice, and 9,000 is never reached. For IlluminaBasecallsToSam see
EQP-ADAPTER-ORDER.

### EQP-BARCODE-GROUPS Groups of barcodes in a tile

**Java.**
- `picard/illumina/UnsortedBasecallsConverter.java`: `UnsortedBasecallsConverter.processTilesAndWritePerSampleOutputs:128-171`

**Rust.**
- `crates/core/src/picard/illumina/unsorted_basecalls_converter.rs`: `Groups`, `Groups::position`, `Groups::ordered`,
  `ClusterQueue`, `ClusterQueue::push`, `ClusterQueue::into_clusters`, `UnsortedBasecallsConverter::read_tile`

**Compared with.** `barcodeToClusterData` of Java. Processors: any. Stringency: has no influence.

**Claim.** `Groups::ordered` has the groups in the order of `barcodeToClusterData.keySet()`. Each group yields the clusters of Java,
unchanged and in the order of the tile.

**Premises.**

1. `StringValueMap` has the order of Java's `HashMap` after the same calls. [model: hash_map]
2. A call of `computeIfAbsent` for a known key changes the order at most if no such call has come since the newest key.
   [observed: 120,000 random tiles with 1 to 770 groups on Java 17]
   [test: the_groups_have_the_order_of_a_map_that_is_asked_for_every_cluster]
3. Java looks at the clusters of a tile in their order. The stream is parallel, but `forEachOrdered` is specified to do that.
   [java: picard/illumina/UnsortedBasecallsConverter.java: UnsortedBasecallsConverter.processTilesAndWritePerSampleOutputs:128-171]

**Argument.** Java calls `computeIfAbsent` for every cluster, `position` calls it for the first one of each group. By 2 the calls
that are left out have no effect, except for those after the newest key. `ordered` makes one of them if there was any. In runs of
Java 17, this call changes the order for 13, 25, 49, 97, 193 and 385 keys.

`push` appends the bases and qualities of all reads of a cluster to a block, and `into_clusters` cuts them off again with the same
lengths. A cluster goes into the last block only if its barcode and the types and lengths of its reads, with those that are missing,
are those of the block. All other fields stay in the cluster.

**Limits.** Premise 2 is tested, not derived.

**Tests.** `a_repeated_barcode_can_change_the_order_of_the_groups`,
`the_groups_have_the_order_of_a_map_that_is_asked_for_every_cluster`, `the_queue_returns_the_clusters_unchanged`

### EQP-TILE-WRITERS Outputs on writer threads

**Java.**
- `picard/illumina/BasecallsConverter.java`: `BasecallsConverter.<init>:86-120`
- `picard/illumina/SortedBasecallsConverter.java`: `SortedBasecallsConverter.awaitTileProcessingCompletion:241-254`,
  `SortedBasecallsConverter.SortedRecordToWriterPump.run:143-150`
- `picard/illumina/UnsortedBasecallsConverter.java`: `UnsortedBasecallsConverter.processTilesAndWritePerSampleOutputs:128-171`,
  `UnsortedBasecallsConverter.awaitTileWriting:173-185`, `UnsortedBasecallsConverter.TileRecordToWriterPump.run:110-117`
- `picard/illumina/IlluminaBasecallsToFastq.java`: `IlluminaBasecallsToFastq.buildWriter:435-459`
- `picard/illumina/IlluminaBasecallsToSam.java`: `IlluminaBasecallsToSam.buildSamFileWriter:521-550`

**Rust.**
- `crates/core/src/picard/illumina/basecalls_converter.rs`: `WriterThreads`, `WriterThreads::open`, `WriterThreads::serve`,
  `WriterThreads::drop`, `WriterHandle::submit_with`, `PendingWrite::ended`, `BasecallsConverter::new`
- `crates/core/src/picard/illumina/basecalls_converter_builder.rs`: `BasecallsConverterBuilder::new`
- `crates/core/src/picard/illumina/sorted_basecalls_converter.rs`: `SortedBasecallsConverter::awaitTileProcessingCompletion`
- `crates/core/src/picard/illumina/unsorted_basecalls_converter.rs`: `UnsortedBasecallsConverter::new`,
  `UnsortedBasecallsConverter::submit`, `UnsortedBasecallsConverter::awaitTileWriting`,
  `UnsortedBasecallsConverter::processTilesAndWritePerSampleOutputs`
- `crates/core/src/picard/illumina/illumina_basecalls_to_fastq.rs`: `IlluminaBasecallsToFastq::buildWriter`
- `crates/core/src/picard/illumina/illumina_basecalls_to_sam.rs`: `IlluminaBasecallsToSam::buildSamFileWriter`

**Compared with.** Java with NUM_PROCESSORS=1. Processors: any. Stringency: has no influence.

**Claim.** The outputs are opened in Java's order and with its failures. If the command succeeds, every output gets the records of
Java in the same order.

**Premises.**

1. A writer is opened, used and closed by one thread, which takes its requests one after the other. [code: WriterThreads::serve]
2. Writers share no state. The adapter marker of a FASTQ writer is its own.
   [java: picard/illumina/IlluminaBasecallsToFastq.java: IlluminaBasecallsToFastq.ClusterToFastqWriter.<init>:494-513]
   If two of them have one file, `submit_with` returns after the request has ended. [code: WriterThreads::open,
   WriterHandle::submit_with]
3. The conversion of a cluster does not depend on the number of threads. [entry: EQP-ADAPTER-ORDER]
4. A collection yields the records in the order of Java, and so does a group. [entry: EQP-SORT-USERS, EQP-BARCODE-GROUPS]

**Argument.** `open` waits for the answer of the thread, so the next output is opened after this one, and a failure ends the command
at the place of Java. The checks of the path and the header are made before that, on the calling thread.

Java submits one pump for each writer and tile, and waits for all pumps of a tile before it submits those of the next. So a writer
gets its pumps in the order of the tiles, and no two at the same time. Here the queue of its thread ensures both.

- *Sorted.* All pumps are submitted in the order of the tiles. A writer can be some tiles ahead of another one. This does not change
  its own order, and by 2 the others don't notice.
- *Unsorted.* The converter waits after each tile like Java. With more than one processor, it reads the next tile before it waits.
  That tile is not submitted before the wait has ended, and its error is reported after one of the writers. What the reading prints
  is held until the wait has ended, and lost if a writer has failed: Java would not have read the tile. [entry: EQH-HELD-MESSAGES]
- *Lines of the sorted converter.* `WrittenTiles` waits for the pumps in the order of the tiles. It prints the start of a tile behind
  the end of the one before, and its end when all its pumps have ended.

- *Two outputs with one file.* Two barcodes can name one output, also through a link. The bytes that remain are those of the last
  write at each place. The requests then run one after the other in the order of a single thread, and each ends with `settle`, so no
  block is written later. The unsorted converter keeps no records back. The file is the same for every number of processors.

The queue of Java's writer pool for FASTQ keeps the order of the clusters of a writer, so writing them at once gives the same file.

**Limits.** Two clusters with equal names have the order of the collection, see EQP-SORT-USERS. For the XT tags, the limits of
EQP-ADAPTER-ORDER hold. With SORT, a progress line of the writing can come between the lines of a tile before its own, if a writer is
ahead. The count in it is right.

**Tests.** `writers_share_threads_and_report_errors`, `a_failed_tile_is_the_last_one_for_all_writers`,
`writers_with_one_file_leave_the_same_text_for_every_number_of_threads`,
`two_writers_with_one_file_get_the_records_in_the_order_of_the_tasks`

**Evidence.** The 576 comparisons of EQP-ADAPTER-ORDER. 792 runs of eleven cases with 16 and 64 processors on 1, 4 and 8 CPUs: one
result for each case.

### EQP-WORKER-COUNTS Counts of the workers

**Java.**
- `picard/illumina/BarcodeExtractor.java`: `BarcodeExtractor.updateMetrics:193-220`
- `picard/illumina/BasecallsConverter.java`: `BasecallsConverter.updateMetrics:322-329`
- `picard/illumina/ExtractIlluminaBarcodes.java`: `ExtractIlluminaBarcodes.doWork:159-232`

**Rust.**
- `crates/core/src/picard/illumina/barcode_extractor.rs`: `WorkerMetrics`, `BarcodeExtractor::worker_metrics`
- `crates/core/src/picard/illumina/basecalls_converter.rs`: `BasecallsConverter::updateMetrics`
- `crates/core/src/picard/illumina/extract_illumina_barcodes.rs`: `ExtractIlluminaBarcodes::doWork`

**Compared with.** Java. Processors: any. Stringency: has no influence.

**Claim.** The barcode metrics and the counts of poor qualities are those of Java, and each file `s_*_barcode.txt` is written once
instead of several times.

**Premises.**

1. Reading a tile again gives the same counts and the same file. [assumed: nobody changes the run folder during the run]
2. Every count is a sum of ones over the clusters, in integers that wrap.
   [java: picard/illumina/BarcodeMetric.java: BarcodeMetric.merge:125-132]

**Argument.** Such a sum does not depend on the order, nor on the workers that have parts of it. Ratios are computed once, from the
totals, over the barcodes in the order of Java's map.

For lane `i` of `n`, counted from 0, ExtractIlluminaBarcodes submits the tiles of all lanes up to `i` in Java. So a tile of lane `i`
is read `n - i` times. It writes the same file each time, and its extractor adds the counts up. `doWork` reads it once and merges
its counts `n - i` times. The counts of poor qualities before lane `i` are added once more for this lane, which gives the same
factor.

**Limits.** If a tile fails only when it is read or written again, Java fails and this program does not.

**Tests.** `matching_does_not_count_until_the_separate_update_call`

**Evidence.** ExtractIlluminaBarcodes with two lanes against Java.

### EQP-BARCODE-LOOKUP Matches found before

**Java.**
- `picard/illumina/BarcodeExtractor.java`: `BarcodeExtractor.<init>:31-77`, `BarcodeExtractor.findBestBarcode:103-121`

**Rust.**
- `crates/core/src/picard/illumina/barcode_extractor.rs`: `WorkerLookup`, `append_rows`, `BarcodeExtractor::worker_lookup`,
  `BarcodeExtractor::findBestBarcode`

**Compared with.** Java. Processors: any. Stringency: has no influence.

**Claim.** `findBestBarcode` returns what it returns in Java, for every order of calls and every number of lookups.

**Premises.**

1. The barcodes and the limits of an extractor do not change after `new`, and a program passes one value of `inline` only.
   [type: BarcodeExtractor] [code: BasecallsConverter::maybeDemultiplex, PerTileBarcodeExtractor::run]
2. If all qualities reach the minimum, they have no influence on a distance.
   [java: picard/util/SingleBarcodeDistanceMetric.java: SingleBarcodeDistanceMetric.<init>:52-63]
   [java: picard/util/SingleBarcodeDistanceMetric.java: SingleBarcodeDistanceMetric.hammingDistance:65-85]

**Argument.** Java shares one map between its threads, here each worker has its own. Both are asked only if all qualities reach the
minimum. By 2 the match is then a function of the bases, the barcodes and the limits, and the map only decides whether it is
computed again. The entries that `new` makes can be negative and are made with `inline`. They are in the map before the first call
in Java, and every worker starts with them. The key has the length of each row in front, so different rows have different keys, as
in Java.

A worker of the sorted converter takes a lookup that is idle, so there are never more than workers. The unsorted converter has one,
and ExtractIlluminaBarcodes one for each tile.

**Limits.** A worker computes some matches that another one knows already.

**Tests.** `lookup_retains_positive_and_prepopulated_negative_matches`

### EQP-READ-VALUES Bases and qualities that are present

**Java.**
- `picard/illumina/BasecallsConverter.java`: `BasecallsConverter.maybeDemultiplex:277-307`,
  `BasecallsConverter.getDataTypesFromReadStructure:214-222`
- `picard/illumina/ExtractBarcodesProgram.java`: `ExtractBarcodesProgram.customCommandLineValidation:125-143`
- `picard/illumina/ExtractIlluminaBarcodes.java`: `ExtractIlluminaBarcodes.customCommandLineValidation:234-279`,
  `ExtractIlluminaBarcodes.PerTileBarcodeExtractor.run:347-394`
- `picard/illumina/parser/readers/BclReader.java`: `BclReader.next:216-219`
- `picard/util/SingleBarcodeDistanceMetric.java`: `SingleBarcodeDistanceMetric.<init>:52-63`

**Rust.**
- `crates/core/src/picard/illumina/basecalls_converter.rs`: `BasecallsConverter::maybeDemultiplex`
- `crates/core/src/picard/illumina/parser/illumina_data_provider_factory.rs`: `IlluminaDataProviderFactory::decodeOnly`
- `crates/core/src/picard/illumina/parser/readers/bcl_reader.rs`: `Wanted`, `BclReader::next`
- `crates/core/src/picard/util/single_barcode_distance_metric.rs`: `SingleBarcodeDistanceMetric::new`

**Compared with.** Java. Processors: any. Stringency: has no influence.

**Claim.** No command can tell that `Wanted` leaves out bases or qualities. Two exceptions of Java that the signatures no longer
allow cannot occur: `NullPointerException` for a barcode read without bases or qualities, and `ArrayIndexOutOfBoundsException` in
the constructor of `SingleBarcodeDistanceMetric` for more qualities than bases.

**Premises.**

1. The reads of a cluster come from one of two methods. Both make the bases and the qualities of a read from the same calls.
   [code: BclReader::next, CbclReader::next]
2. The converters request qualities. ExtractIlluminaBarcodes requests them if it uses them. CollectIlluminaBasecallingMetrics does
   not request them and does not look at them.
   [code: BasecallsConverter::getDataTypesFromReadStructure, ExtractIlluminaBarcodes::doWork, CollectIlluminaBasecallingMetrics::addCluster]
3. ExtractIlluminaBarcodes looks only at the sample barcodes of a cluster. The other reads are there as well: the method that turns
   them into skips then calls the method of the parent class, which reads READ_STRUCTURE again.
   [code: PerTileBarcodeExtractor::run, ExtractIlluminaBarcodes::customCommandLineValidation]

**Argument.** By 1 a read has bases and equally many qualities, unless `Wanted` leaves them out. It leaves out qualities if the
command did not request them. Java decodes them, but by 2 nobody asks. The cycles are read in any case, and their poor qualities
counted.

`decodeOnly` leaves the reads that are no barcodes empty, but in their places. Its only caller is ExtractIlluminaBarcodes, which by 3
does not look at them. Without qualities the EAMSS filter has nothing to do for them. In Java it changes only their qualities.

**Limits.** Other callers of `SingleBarcodeDistanceMetric::new` have to check the lengths themselves.

**Tests.** `a_reader_tells_nothing_of_what_it_leaves_out`. It covers the reader for BCL files only.
The reader for CBCL files and the callers, which the claim is about, have no unit test.

### EQP-CLUSTER-MEMORY Clusters in memory

**Java.**
- `picard/illumina/SortedBasecallsConverter.java`: `SortedBasecallsConverter.awaitTileProcessingCompletion:241-254`
- `picard/illumina/UnsortedBasecallsConverter.java`: `UnsortedBasecallsConverter.processTilesAndWritePerSampleOutputs:128-171`

**Rust.**
- `crates/core/src/picard/illumina/basecalls_converter.rs`: `WriterThreads`

**Compared with.** Java with NUM_PROCESSORS=1. Processors: any. Stringency: has no influence.

**Claim.** This entry bounds the memory; it has no influence on the output. Without SORT, the queues of the writer threads hold the
clusters of at most one tile, and with more than one processor the converter holds a second tile, which it reads. With SORT, the
queues hold no clusters but those of the collections, which exist in Java too.

**Premises.**

1. Nobody else submits clusters. [code: UnsortedBasecallsConverter::submit, SortedBasecallsConverter::awaitTileProcessingCompletion]
2. The unsorted converter submits a tile after the requests of the one before are done.
   [code: UnsortedBasecallsConverter::processTilesAndWritePerSampleOutputs]

**Argument.** The queues have no limit of their own. Without SORT, 2 is the limit, also with a slow output. With SORT, a request
holds a collection. Java reads all tiles before it writes, so all collections exist at that time in both programs.

**Limits.**

- With SORT the requests of all tiles and outputs exist when writing starts, and each costs 0.5 to 0.7 KB: 228 MB for 936 tiles and
  385 outputs. A slow output adds nothing to that.
- Another caller of `submit_with` would have to wait as well, or the queues grow without a limit.
- Java holds one tile. Its queues for IlluminaBasecallsToFastq hold up to half of MAX_RECORDS_IN_RAM in addition. Here clusters are
  written at once.

**Tests.** None. The output does not depend on this entry, so a comparison of outputs cannot fail. Its claim is the peak memory
that the evidence gives.

**Evidence.** Peak memory with outputs that are read slowly: with SORT the same as with fast ones, without it one tile more.

### EQP-FAILED-CONVERSIONS Failed commands

**Java.**
- `picard/illumina/BasecallsConverter.java`: `BasecallsConverter.closeWriters:135-143`,
  `BasecallsConverter.interruptAndShutdownExecutors:309-320`
- `picard/illumina/SortedBasecallsConverter.java`: `SortedBasecallsConverter.awaitTileProcessingCompletion:241-254`,
  `SortedBasecallsConverter.awaitExecutor:256-269`
- `picard/illumina/UnsortedBasecallsConverter.java`: `UnsortedBasecallsConverter.awaitTileWriting:173-185`
- `picard/illumina/IlluminaBasecallsToFastq.java`: `IlluminaBasecallsToFastq.populateWritersFromMultiplexParams:387-426`,
  `IlluminaBasecallsToFastq.buildWriter:435-459`,
  `IlluminaBasecallsToFastq.ClusterToFastqWriter.writeSingle:603-625`
- `picard/illumina/IlluminaBasecallsToSam.java`: `IlluminaBasecallsToSam.populateWritersFromLibraryParams:411-477`
- `picard/util/ThreadPoolExecutorWithExceptions.java`: `ThreadPoolExecutorWithExceptions.afterExecute:30-51`
- `htsjdk/io/AsyncWriterPool.java`: `AsyncWriterPool`

**Rust.**
- `crates/core/src/picard/illumina/basecalls_converter.rs`: `cut_files`, `BasecallsConverter::closeWriters`
- `crates/core/src/picard/illumina/unsorted_basecalls_converter.rs`: `TileRecordToWriterPump::submit`
- `crates/core/src/picard/illumina/sorted_basecalls_converter.rs`: `SortedBasecallsConverter::awaitTileProcessingCompletion`,
  `WrittenTiles::end`
- `crates/core/src/picard/illumina/illumina_basecalls_to_fastq.rs`: `BufferedOutput::write_record`, `PooledWriter`,
  `IlluminaBasecallsToFastq::populateWritersFromMultiplexParams`
- `crates/core/src/picard/illumina/illumina_basecalls_to_sam.rs`: `IlluminaBasecallsToSam::populateWritersFromLibraryParams`
- `crates/core/src/picard/util/thread_pool_executor_with_exceptions.rs`: `ThreadPoolExecutorWithExceptions::failed`

**Compared with.** Java with NUM_PROCESSORS=1. Processors: any. Stringency: has no influence.

**Claim.** If reading a tile, writing or closing fails, the exit status and the exception are those of Java. The files that remain
are those of Java if they are SAM files, or FASTQ files for which no queue of Java's writer pool has been half full before the
failure. A queue has room for MAX_RECORDS_IN_RAM / 2 / outputs clusters.

**Premises.**

1. The outputs have the order of Java's `HashMap`: with load factor 1 for IlluminaBasecallsToSam, and with 1 bucket and load factor
   0.5 for IlluminaBasecallsToFastq. [model: hash_map]
2. No task of Java's writer pool has run before the pool is closed. A task starts when a queue is half full.
   [assumed: the claim for FASTQ files is restricted to this case]
3. Files only grow at their end, and `lengths` returns what is on disk. [code: ConvertedClusterDataWriter::lengths]
4. After `settle` the stream has written every full block, and has returned the failure that a single thread would have noticed.
   [entry: EQH-BGZF-POOL]

**Argument.**

- *Executors.* In Java `afterExecute` runs after every job of `ThreadPoolExecutorWithExceptions`, and again for the exception that it
  throws itself. The jobs here run on other threads. When all of them have ended, `failed` makes the same two calls for each failure.
  So the pool never has a job that waits or runs, and Picard's message about cancelled tasks says 0 as in Java, where the pool has
  ended before too.
- *Reading.* All tiles are read, also after a failure. Java's executor keeps the last exception, in the order of the tiles. With
  SORT nothing has been written.
- *Writing.* In Java all pumps of the tile run, also after a failure, and the executor keeps the last exception in the order of the
  pumps. Without SORT that is the order of the groups of the tile (EQP-BARCODE-GROUPS). With SORT each tile has a map of its own
  with load factor 1. For IlluminaBasecallsToSam it has the order of the outputs by 1. For IlluminaBasecallsToFastq it can have
  another one, but all failures of its pool have the same message. No later tile is written, and no output is closed. An output
  that is not closed loses its buffer.
- *Writing ahead.* With SORT, some writers can be in later tiles when a pump of tile `k` fails. Let `k` be the first tile with a
  failure. A pump is only left out if an earlier tile than its own has failed, so all pumps of the tiles up to `k` run. Each returns
  the lengths of its files when it ends. By 3, cutting the files to those of tile `k` gives what they were then. The failures of
  later tiles are not reported.
- *Blocks in the pool.* The library compresses the blocks of a BAM file on other threads and notices a failed write later. Each pump
  ends with `settle`. By 4 the failure belongs to the tile of Java, and the lengths do not depend on the timing. `settle` also comes
  before a cut, so that nothing is written behind it. FASTQ and CRAM files do not use the pool, and only records for CRAM files are
  written after the pump (EQP-ADAPTER-ORDER).
- *Adapters after a failure.* Java's pump converts nothing after a failed write. The pump here can convert the clusters of about two
  more blocks per thread. Only their adapters could change other outputs, if the marker counted them. So before the marker counts an
  adapter, `mark_adapters` calls `settle`, and the pump ends there if an earlier write has failed.
- *Full buffers.* Java writes a FASTQ record in nine pieces to a buffered file. A piece that does not fit writes the buffer, which
  ends between two pieces. `write_record` writes the record in one piece if it fits, which has the same effect, and otherwise these
  nine pieces.
- *Closing.* IlluminaBasecallsToSam closes one output after the other and stops at a failure. `AsyncWriterPool` closes all.
- *Writer pool.* Java queues the clusters of a writer, and a task writes them when half of the queue is full. Its failure comes to
  light with the next cluster, or else when the pool is closed. Clusters that no task has written are lost. `PooledWriter` writes
  them at once and cuts the files to their length at the end of the last task. It reports I/O failures on the first write
  after the task or at close. For a null trim length it lets the producer enqueue up to twice the scheduling threshold
  after the failed record. If the remaining records fit, closing the pool reports the failure as a `CompletionException`.
  With premise 2 there is no task before the end.

**Limits.**

- With several processors Java keeps the exception that comes last in time. Five runs of the same failure named three different
  records.
- *FASTQ after a task of the pool.* The files then depend on the timing in Java, also with one processor. The pumps go on while a
  task writes, so Java often notices the failure some tiles later and leaves more. Exit status and final message were equal
  in 35 runs of Java with one output on a full disk, the files in 8. Java can include another `RuntimeIOException` among the
  causes and name `BinaryCodec` for compressed output. With MIN_TRIMMED_LENGTH=null, Java can report the same failure
  during tile processing or when closing the pool, depending on how far the producer gets. Its exception chain can also
  contain an extra `NullPointerException` without a message.
- *BAM.* The files that a failed command leaves are not those of Java, also with USE_JDK_DEFLATER=true. They are 18 bytes longer,
  and in some cases longer or shorter by whole blocks. RuHTSJDK models the pieces in which a block reaches the disk twice, in
  `BlockCompressedOutputStream` and in the file below it. For every NUM_PROCESSORS they are the same.
- *A block that ends with a tile.* If the last byte of a tile fills a block and its write fails, Java reports it in this tile and
  RuPicard in the next one. If the block ends right before a cluster with an adapter, the marker counts this adapter too. This was
  read, not run.
- What has gone into a pipe or a device cannot be cut.
- With small queues Java can wait forever for room in a queue: usually with 20 clusters, and in 6 of 6 runs with 400 clusters and
  two outputs that fail. RuPicard ends with exit status 1.
- The text of an error of the operating system differs, for example by "(os error 28)". The message for an output of
  IlluminaBasecallsToSam that cannot be closed names `java.io.IOException` at another place.
- Picard logs the failure of a task, and then the exception that its executor makes from it. RuPicard logs the first one with its
  causes.
- With SORT Picard logs the failure of a tile when it happens. RuPicard logs all of them after the last tile, so that the last one,
  which the final message names, does not depend on the timing.
- While Picard waits for its executors, it logs every five minutes how many jobs are left. RuPicard does not.
- With CREATE_MD5 as a default of the library, a partial FASTQ file can end some bytes earlier.
- For a barcode without an output and without SORT, or a missing later lane in ExtractIlluminaBarcodes, Java prints the exception
  but does not exit.

**Tests.** `a_failed_tile_is_the_last_one_for_all_writers`, `only_a_pool_closes_the_writers_after_a_failure`,
`a_failure_shows_after_half_of_the_queue_or_at_the_end`, `failed_trim_after_a_writer_task_surfaces_at_close`,
`a_failed_command_loses_the_clusters_of_the_queue`,
`a_bam_file_can_be_cut_to_what_a_shorter_run_leaves`, `no_adapter_counts_after_a_failed_write`

**Evidence.** 35 cases of failures with 1, 2, 4 and 8 processors against Java, and one output that cannot be closed among 19 to 385.
A BAM file that fails at nine places around the 100th adapter, with 1, 2, 8 and 16 processors: the SAM file behind it is equal.

### EQP-OPEN-FILES Limit of open files

**Java.** None. Java opens what its threads need and fails if that is too much.

**Rust.**
- `crates/core/src/helpers/open_files.rs`: `raise_limit`, `available`, `workers`
- `crates/core/src/picard/illumina/parser/illumina_data_provider_factory.rs`: `IlluminaDataProviderFactory::openFiles`
- `crates/core/src/picard/illumina/sorted_basecalls_converter.rs`: `SortedRecordToWriterPump::new`

**Compared with.** The same command without a limit. Processors: any. Stringency: has no influence.

**Claim.** The limit of open files does not change the output, unless the command fails. With NUM_PROCESSORS=1 this program does not
need more open files than Java.

**Premises.**

1. Only three kinds of files are open in a number that depends on the number of workers: the input files, the temporary files, and
   in ExtractIlluminaBarcodes one output for each worker. All other outputs are open before the limit is shared.
   [code: ExtractIlluminaBarcodes::doWork, SortedBasecallsConverter::processTilesAndWritePerSampleOutputs]
2. The number of workers has no influence on the output. [entry: EQP-TILE-JOBS, EQP-TILE-WRITERS]

**Argument.** `raise_limit` does at the start what the documented JVM option `MaxFDLimit` does by default. A tile needs one file for
each cycle and up to three more. A pump needs all temporary files of its collection. `workers` and the loop over the pumps start
only as many at the same time as the limit allows, but at least one.

**Limits.** If one tile or one pump alone needs too many files, the command fails like Java. With several processors this program
also succeeds where Java fails. Other files that are opened at the same time could use up the small reserve.

**Tests.** `workers_share_the_limit`

**Evidence.** Seven conversions under eight limits with 1 to 16 processors: this program never fails where Java with one processor
succeeds.

## Genotyping arrays

### EQP-ARRAY-ANGLES Angles of intensities

**Java.**
- `picard/arrays/illumina/InfiniumGTCFile.java`: `InfiniumGTCFile.calculateRandTheta:187-196`, `InfiniumGTCFile.normalizeIntensities:238-276`
- `picard/arrays/GtcToVcf.java`: `GtcToVcf.polarToEuclidean:434-466`

**Rust.**
- `crates/core/src/picard/arrays/illumina/infinium_gtc_file.rs`: `InfiniumGTCFile::calculateRandTheta`,
  `InfiniumGTCFile::normalizeIntensities`
- `crates/core/src/picard/arrays/gtc_to_vcf.rs`: `GtcToVcf::polarToEuclidean`

**Compared with.** Java. Processors: any. Stringency: any.

**Claim.** For transformations of ordinary scales, from hundreds to ten thousands, the fields of the VCF file that GtcToVcf writes
from angles are those of Java. For scales so small that they enlarge a difference of nearly equal terms, the last printed digits
can differ.

**Premises.**

1. `sin`, `cos`, `tan` and `atan` come from the C library of the machine. In double precision they differ from Java's in at most the
   last bit. [observed: 3 million arguments of each kind, see the evidence]
2. A last bit does not reach the output, because the value is printed with three decimals. In the rotation it is an absolute error:
   the terms of `-sin * x + cos * y` are up to 65,535 and nearly cancel for a homozygous call, so the sum is wrong by about 1e-11,
   however small it is. Divided by a scale of hundreds or more this is far below the third decimal, although the float can differ.
   [assumed: no rounding boundary of the third decimal lies between the two results]
3. `Math.pow(x, 2)` is `x * x`, and `Math.pow(x, 0.5)` is the square root. [observed: 3 million arguments of each kind]

**Argument.** The steps are those of Java, in the same order and with the same types.

**Limits.** Premise 2 is likely for each value and not certain. It fails for tiny scales, as a damaged file can have them: with a
scale of 1e-9, a rotation of 0.1724742 and the raw intensities 64183 and 11181 Picard prints 170161.203 for the normalized Y
intensity, and this code prints 170161.219. Java promises for these functions only an error of at most one unit in the last place,
so its own digits can differ there between JDKs and processors. Here they can depend on the version of the C library.

**Tests.** `angles_give_the_values_of_java`, `a_tiny_scale_shows_the_last_bit_of_a_sine`, which records the known difference

**Evidence.** Temurin 17.0.21.1 against glibc 2.43, with the angles of normalizations and clusters as arguments: `sin` differs in
0.15% of the cases, `cos` in 0.05% and 0.19%, `tan` in 0.42% and `atan` in 5.0%, always in the last bit. After rounding to a float
none of these 15 million results differs; they are single functions and clusters, without a rotation that cancels. For 6 million
SNPs with scales from 500 to 10,000, half of them homozygous, and for 6 million clusters all floats are bit for bit those of the
same methods of Picard. Two GTC files of five SNPs with a scale of 1e-9: both exit with 0, and NORMY and R differ in every line.
Of 40,000 rotations from 0.01 to 0.3 this many results of Java are not those of glibc, and not the correctly rounded ones: `sin`
129 and 44, `cos` 16 and 16, `tan` 287 and 202, `atan` 746 and 733. So correctly rounded functions would not give Java's digits
either.

## Messages

### EQP-PROGRESS Progress lines

**Java.**
- `htsjdk/samtools/util/AbstractProgressLogger.java`: `AbstractProgressLogger.record:104-121`,
  `AbstractProgressLogger.record:123-126`, `AbstractProgressLogger.record:132-139`

**Rust.**
- `crates/core/src/helpers/progress.rs`: `PositionLogger`, `RecordForms`, `SharedProgress`

**Compared with.** Calls of `record` and `recordPosition` of the logger of RuHTSJDK, which prints Java's lines (EQH-PROGRESS).
Processors: any. Stringency: any.

**Claim.** `addAndRecord(rec, add)` prints the lines of `add(rec)` and then of Java's `record(rec)`, at the same moments with
respect to `add`, and returns the first error of the two. `before(rec)`, `add(rec)` and `after`, each stopping at an error, do the
same. A `PositionLogger` prints the lines of the same calls of `record(chrom, position)`, each before its call returns. For a
variant, `place(ctx).record()` prints the line of `record(ctx)`, also if a writer has taken the variant in between.
`recordRun(chrom, first, count)` prints the lines of `count` calls with the positions from `first` on. All of them hold apart from
the times. Calls of a `SharedProgress` print the lines of the same calls of one synchronized logger: the same number of lines with
the same counts in ascending order. If only one thread calls, the positions are the same too.

**Premises.**

1. The lines and the count of the logger are those of Java, if nobody calls its method `log()`. [entry: EQH-PROGRESS] No class of
   Picard calls it. [observed: there is no such call in the sources of Picard 3.5.0]
2. Nobody uses the logger after a failed `add`, or between `before` and `after`. [assumed: the count would be too large by one] In
   Picard the exception ends the command.
3. `add` leaves the contig, the position and the name of its record as they are. [assumed: Java asks the record after `add`]
4. No call of a `PositionLogger` or a `SharedProgress` names a read. [type: PositionLogger, SharedProgress]
5. `SharedProgress::new` and `PositionLogger::new` get a logger that has counted nothing, or the period and the first count would be
   wrong. [assert: SharedProgress::new, PositionLogger::new] Nobody else uses this logger afterwards.
   [type: SharedProgress, PositionLogger]
6. The positions of a run stay below 2^31. [assumed: the bases of a contig are fewer]
7. Nobody records anything between `place` and the `record` of its result, which holds the logger. [type: Place]

**Argument.** `untilReport` is 1 exactly if the next call prints a line. Otherwise the call prints nothing, so it can come before
`add`. If it is 1, the arguments of the call are kept, and the call comes after `add`. A failed `add` prints no line either way. An
unreadable read name is found before `add`, and its error is returned behind it. By 3 Java finds it there too. Such a record does
not count in either program.

The first call of a run has its own position, so it is a step back exactly if it is one in Java. The positions behind it ascend, so
no other call of the run is one. The rest of a run is cut at the calls that print a line, so the last call of a piece is the only
one that can. The other positions are not visible.

A `PositionLogger` has the first call counted, which starts the clock, and then only the calls that print a line. `untilReport`
tells how many calls it is to the next one. That one is counted together with those before it, so the count in the line is right.
Its position is that of the call itself. The logger knows neither the count nor the positions of the calls in between, and nothing
shows them: the type has no method that returns the count, and by 4 the steps back do not matter. `place` counts nothing, so a
variant whose `add` fails is not counted, as in Java.

`fetch_add` gives each call its own interval of counts, and these intervals follow each other without a gap. The call whose interval
contains a multiple of the period calls `report`. `report` counts, under the lock, up to the end of the interval, so all multiples
up to there are printed, in ascending order. A thread that comes later with a smaller count adds a number that is not positive, and
nothing happens. When all calls have returned, every multiple up to the last count is printed, each once. The logger sees only some
of the positions, so it counts fewer steps back. By 4 they do not matter, because they only add the name of a read to a line.

**Limits.** With several threads the position in a line can be that of another record than the one with this count, if the thread of
a later line comes first. In Java, too, the threads decide which record has which count. The clock of a shared logger starts when
the first call has the lock. That of `addAndRecord` starts before the first `add`, in Java after it.

**Tests.** `a_record_is_counted_after_the_writer_took_it`, `a_failed_write_prints_no_line`,
`an_unreadable_name_fails_after_the_write`, `the_writer_form_names_the_read_like_record`,
`a_position_logger_prints_the_ordinary_lines`, `a_position_logger_is_new`,
`a_variant_is_counted_after_the_writer_took_it`, `a_run_is_a_call_for_each_base`, `one_thread_prints_the_ordinary_lines`,
`threads_print_every_line_once`, `a_shared_logger_is_new`

### EQP-FINGERPRINT-LOCUS One index for the block and SNP at a position

**Java.**
- `picard/fingerprint/HaplotypeMap.java`: `HaplotypeMap.addHaplotype:293-307`, `HaplotypeMap.getHaplotype:310-312`,
  `HaplotypeMap.getHaplotype:320-322`, `HaplotypeMap.getSnp:330-332`, `HaplotypeMap.toKey:345-347`

**Rust.**
- `crates/core/src/picard/fingerprint/haplotype_map.rs`: `HaplotypeMap::addHaplotype`, `HaplotypeMap::toKey`

**Compared with.** Separate indexes by SNP and by chromosome and position. Processors: any. Stringency: any.

**Claim.** Every lookup gives the same object, including after an unsuccessful insertion.

**Premises.**

1. A stored chromosome is non-null and SNP identity uses its code units and the position. [code: Locus::of]
2. Iteration uses separate lists for SNPs, blocks and intervals. [code: HaplotypeMap::getAllSnps, HaplotypeMap::getHaplotypes, HaplotypeMap::getIntervalList]

**Argument.** In the text key the last colon separates an arbitrary chromosome from the decimal position.
Thus equality is precisely equality of the two components, also for negative positions and embedded colons.
An absent chromosome argument still means the literal string null. A duplicate fails before either object
is installed. Both objects were installed before the first fallible interval operation. Storing them together
preserves that state. No traversal observes the hash table's iteration order.

**Limits.** The name index and the order of SNPs within a block remain separate.

**Tests.** `duplicate_locus_keeps_block_and_previous_indexes`, `trials_and_threads_give_the_metrics_of_complete_trials_in_turn`

### EQP-FINGERPRINT-PAIRS Ordered comparisons of capped fingerprints

**Java.**
- `picard/fingerprint/CrosscheckFingerprints.java`: `CrosscheckFingerprints.crossCheckFingerprints:870-922`
- `picard/fingerprint/FingerprintChecker.java`: `FingerprintChecker.calculateMatchResults:879-946`
- `picard/fingerprint/Fingerprint.java`: `Fingerprint.mergeFingerprintsBy:120-160`

**Rust.**
- `crates/core/src/picard/fingerprint/crosscheck_fingerprints.rs`: `CrosscheckFingerprints::crossCheckFingerprints`,
  `Call`, `scores`, `score`
- `crates/core/src/picard/fingerprint/fingerprint.rs`: `NativeFingerprint::len`, `NativeFingerprint::mergeFingerprintsBy`

**Compared with.** The ordinary pair loop without locus results. Processors: any. Stringency: any.

**Claim.** Rows, matrix entries, classifications, both directional LODs and the first error occur in their ordinary order with the same values.

**Premises.**

1. All keys occur by identity in a common ordered list of nonnegative blocks. Each model is capped and has
   its own key. A failed preparation selects the ordinary pair loop. [branch: scores]
2. These models hold their derived values fixed during comparisons. [code: CappedHaplotypeProbabilities::new]
3. Results are taken in submission order. [entry: EQH-POOL]

**Argument.** A singleton group has exactly one distinct map. For larger groups the original equality test
still determines the merge order. A pointer lookup gives the rank of each key in the common list. Removing
entries without evidence and advancing the left cursor to the right rank visits exactly the contributing
blocks in right-map order. Each snapshot holds the existing likelihoods, posteriors and evidence terms.
The three multiplications and additions for a conditional probability use the original order and logarithm.
Each of the four accumulators receives its own terms in sequence, including the two subtractions in each
tumor direction. Batches divide only the outer row-major list of comparisons. The caller still resolves
identities, checks errors, creates results, and writes the matrix and metrics in the original nested loop.

**Limits.** At most one million source entries are prepared. Missing ranks, other models and small comparisons
use the original calculation. The matrix requested by the user still has one entry per pair.

**Tests.** `groups_retain_singletons_and_collapse_equal_maps`, `a_sorted_map_and_the_tree_give_the_same`

### EQP-METRIC-BATCHES Counts from a single BAM pass

**Java.**
- `picard/analysis/SinglePassSamProgram.java`: `SinglePassSamProgram.makeItSo:98-182`
- `picard/analysis/AlignmentSummaryMetricsCollector.java`: `IndividualAlignmentSummaryMetricsCollector.collectReadData:329-395`

**Rust.**
- `crates/core/src/helpers/metric_batches.rs`: `Groups::for_read`, `Reads::each`, `Reads::each_mut`, `Routed::all_reads`, `Routed::consecutive`, `Scan::run_with`, `Spans::new`, `Spans::overlaps`
- `crates/core/src/picard/analysis/alignment_summary_metrics_collector.rs`: `AlignmentSummaryMetricsCollector::merge`, `AlignmentSummaryMetricsCollector::plan`, `Bins::flush`, `Bins::increment`
- `crates/core/src/picard/analysis/artifacts/collect_sequencing_artifact_metrics.rs`: `CollectSequencingArtifactMetrics::merge`, `CollectSequencingArtifactMetrics::plan`
- `crates/core/src/picard/analysis/artifacts/context_accumulator.rs`: `ContextAccumulator::merge_counts`
- `crates/core/src/picard/analysis/collect_alignment_summary_metrics.rs`: `CollectAlignmentSummaryMetrics::plan`
- `crates/core/src/picard/analysis/collect_base_distribution_by_cycle.rs`: `CollectBaseDistributionByCycle::merge`, `CollectBaseDistributionByCycle::plan`
- `crates/core/src/picard/analysis/collect_gc_bias_metrics.rs`: `CollectGcBiasMetrics::plan`
- `crates/core/src/picard/analysis/collect_insert_size_metrics.rs`: `CollectInsertSizeMetrics::merge`, `CollectInsertSizeMetrics::plan`
- `crates/core/src/picard/analysis/collect_multiple_metrics.rs`: `CollectMultipleMetrics::doWork`
- `crates/core/src/picard/analysis/collect_quality_yield_metrics.rs`: `CollectQualityYieldMetrics::merge`, `CollectQualityYieldMetrics::plan`
- `crates/core/src/picard/analysis/collect_quality_yield_metrics_flow.rs`: `CollectQualityYieldMetricsFlow::merge`, `CollectQualityYieldMetricsFlow::plan`
- `crates/core/src/picard/analysis/collect_quality_yield_metrics_snvq.rs`: `CollectQualityYieldMetricsSNVQ::merge`, `CollectQualityYieldMetricsSNVQ::plan`
- `crates/core/src/picard/analysis/collect_rna_seq_metrics.rs`: `CollectRnaSeqMetrics::plan`
- `crates/core/src/picard/analysis/directed/collect_targeted_metrics.rs`: `CollectTargetedMetrics::doWork`
- `crates/core/src/picard/analysis/directed/rna_seq_metrics_collector.rs`: `Annotation::count`, `PerUnitRnaSeqMetricsCollector::classify`, `RnaSeqMetricsCollector::annotation`, `RnaSeqMetricsCollector::merge`, `RnaSeqMetricsCollector::snapshot`
- `crates/core/src/picard/analysis/directed/target_metrics_collector.rs`: `PerUnitTargetMetricCollector::apply`, `TargetMetricsCollector::batches`
- `crates/core/src/picard/analysis/gc_bias_metrics_collector.rs`: `GcBiasMetricsCollector::merge`, `GcBiasMetricsCollector::plan`
- `crates/core/src/picard/analysis/mean_quality_by_cycle.rs`: `MeanQualityByCycle::merge`, `MeanQualityByCycle::plan`
- `crates/core/src/picard/analysis/quality_score_distribution.rs`: `QualityScoreDistribution::merge`, `QualityScoreDistribution::plan`
- `crates/core/src/picard/analysis/single_pass_sam_program.rs`: `SameThread::batches`
- `crates/core/src/picard/metrics/multi_level_collector.rs`: `MultiLevelCollector::accept_group`

**Compared with.** The one-thread scan through SameThread. Processors: two or more.
Stringency: STRICT or SILENT.

**Claim.** For these commands, including a batchable set in CollectMultipleMetrics, the
records counted, output metrics and first error are independent of where batches end and which pool thread counts them. Diagnostic lines
retain their order, apart from the timing and memory fields.

**Premises.**

1. Only a private BAM scan can take complete frames with the same index, positive read lengths
   and a readable sequence. The qualities may end early. The getter reports that in the job as on one thread.
   The iterator validates a successor before delivering a record.
   [branch: SinglePassSamProgram::makeItSo] [entry: EQH-BAM-METRIC-BATCH]
2. Only the caller sets up and finishes. The group distributors start with the same header
   as the BAM records. Their only new key is the unknown group and its creation cannot fail
   for these collectors. [code: MultiLevelCollector::setup, MultiLevelCollector::accept_group]
3. A job has no output except the messages and result that it returns. GC and the flow
   metrics can warn during counting. GC does it for empty sequences, handled on the caller, and the
   flow metrics through the log, whose lines are held with the other messages of the job.
   [entry: EQH-HELD-MESSAGES] [code: Scan::run_with, PerUnitGcBiasMetricsCollector::accept_read]
4. The progress logger has a positive period and never logs a partial period.
   [code: progress_logger] [entry: EQP-PROGRESS]
5. Hs and targeted PCR use copy-on-clip. The path that counts indels stays serial because
   one deletion can expand to arbitrarily many coverage operations.
   [code: CollectHsMetrics::makeCollector, CollectTargetedPcrMetrics::makeCollector]
   [branch: CollectTargetedMetrics::doWork]
6. RNA snapshots require complete ordered exons, lengths equal to the sum of exon sizes,
   named transcripts and distinct coverage keys. [branch: RnaSeqMetricsCollector::snapshot]
7. The artifact path requires unmasked reference access and the full context table for
   a width of at most five. [branch: CollectSequencingArtifactMetrics::batch_program]
8. The target metrics count a base quality only while the depth at its position is at most
   COVERAGE_CAP. So a child must get its reads in the order of the file. A batch has a new row
   for every change of the read group and never joins two rows of a group.
   [code: Routed::consecutive]

**Argument.** The initial record, a change of reference and a progress line always use
the serial path. A job only sees the current contig after a successful walker request,
so further requests would return the same bytes. It has room for at most the remaining
reads before the next report and through STOP_AFTER. An unplaced read is serial. Each job
checks the name after acceptance and records positions for the caller in file order.
The caller takes results in submission order and drains the queue before a serial record.
The first failed job ends the scan after releasing its messages. A worker can discard
partial counts then because no collector finishes on a failed pass.

For each group the first observation creates a row in encounter order. The header is
immutable throughout the pass. Two records referring to the same group borrow the same
header entry. The caller sends each row through the original levels. Coalescing groups
changes only the order of integer additions to a common child. The target metrics, for
which the order matters, do not coalesce (premise 8). GC bins, yield totals and
quality distributions use wrapping addition. GC uses the serial window table and uppercase
bases and sets the group label only for a mapped contribution. An empty sequence still
updates the per-unit warning count on the caller. All GC divisions and dropout sums
remain in bin order. Yield division happens once after all additions.

Alignment read and quality contributions depend only on the record, options and reference.
Both paired categories have the same options, so a successful first calculation supplies
both. On the serial path partial increments preceding a getter failure are still applied.
Alignment and insert histograms receive the same number of unit increments per key.
Their medians and other derived values are computed only after the pass. Mean quality
uses the mean-only generator. In a successful call each cycle receives at most one
integer from 0 to 100 per stream. Batching ends after at most 2^46 reads, so even the
largest accumulated total is below 2^53. The generator's probability arrays have no
consumer here. Padding a shorter source with zeros preserves counts and sums.

For MultipleMetrics, the owner constructs plans in program order. Each plan constructs
its private state inside the job. The record is visited once, by each program in that
same order before the next read. A failed getter ends the visit without a retry, including
an error reported only on the first tag decode. Results are returned in program order.
All nine programs retain their setup and finish order. Base distribution adds the five
integer bins by cycle and end, takes the largest allocated length and ORs the second-end
flag. None of these operations depends on the partition.

The small alignment bins hold only increments of one. Repeated additions starting at
zero count exactly to 2^53 and stay there. Combining two partial counts, each limited
to that number, with room for at most 2^53 minus the existing bin therefore gives the
same value. No bin is queried until the flush in finish. Each owner caches at most 256
entries for each of five histograms per category. Jobs never allocate these caches.

Spans sorts by closed start, end and unique insertion index after the same wrapping
padding as the detector. The prefix maximum discards only entries whose ends all
precede the query. Among starts through the query end, testing each end gives exactly
the detector's set. Reversed queries give no hits. Target intervals are disjoint and
the probe loop uses integer sums. Ribosomal overlap uses a maximum. For genes with
complete exons the locus assignment takes the maximum label independently at each
position. Only the single-gene case needs a strand. For multiple hits the caller
repeats the original detector query for coverage order. It uses the original transcripts
and block boundaries, including the excluded terminal position. The snapshot checks
ensure that coverage arrays can be indexed and that equal keys cannot alias. Both
coverage and first occurrence follow record order across groups. Transcript choice,
medians, end bias and normalized floating-point additions still run in finish.

The panel worker runs the original filters and alignment walk once. Each level sees
the same read since clipping uses a copy. The worker reports a target quality of 127
at its original place. It saves runs in CIGAR order, retaining on-target qualities.
For off-target runs it returns the two counts from the same signed quality test.
Consecutive reads with the same group share an integer subtotal and a list of runs.
With only ALL_READS the sole distributor drops every group. The worker still calls
getReadGroup on each read before the filters, but one subtotal suffices for the job.
They keep separate floating-point terms and the first on-target run resets the set.
The owner replays each run for every level in input order with a fresh covered-target
list per read and level. Depth limits, quality caps, read counts and the additions of
rejected base counts are therefore unchanged. Duplicate and overlap exclusions each
have at most one integer-valued term per read. Sensitivity sampling is untouched.

The SNVQ metrics are integers: counts, and sums of scores by position. The flow metrics have
integer counts too. Their mean of a cycle can be a third, so a sum of them depends on the order.
A job therefore returns the scores of each read, and the caller adds them in the order of the file.
A header with large classes or a long flow order keeps the flow metrics on one thread, as in
EQP-FLOW-BATCHES.

All artifact libraries use the full word set generated in the same order. The shared
lookup table therefore addresses the same rows in every library. Both block and
individual base paths retain the filters and missing-key behavior. The four orientation
counts combine by wrapping addition. Report order, ties and derived fields use the
original counters. Each job allocates at most 8192 rows across all libraries.

**Limits.** At most twice the thread count and at most 16 batches wait. Each job has one
lookahead and at most one BGZF buffer plus contributions for its reads. Group state
scales with groups represented in that buffer. The reference and windows are shared.
This excludes allocation failure, changing inputs and externally observed speculative
reads. No claim about the contents of a failed collector after abandoning the command.

**Tests.** `metric_batches_count_once_and_raise_the_first_failure`,
`gc_dropout_keeps_the_order_of_the_bins`, `read_only_spans_preserve_closed_overlap_queries`,
`batch_bins_preserve_unit_increments_at_the_precision_limit`,
`metric_batch_invalid_successor_hides_the_previous_read`,
`metric_batch_stops_before_the_next_reference`,
`metric_batch_second_batch_keeps_the_file_record_number`,
`metric_batch_routes_interleaved_libraries_separately`,
`qualities_that_end_early_fail_in_a_batch_like_on_one_thread`,
`read_groups_in_turn_keep_the_order_below_the_cap`.

### EQP-WGS-BATCHES Disjoint slices of WGS depth histograms

**Java.**
- `picard/analysis/CollectWgsMetrics.java`: `WgsMetricsCollector.addInfo:410-446`
- `picard/analysis/FastWgsMetricsCollector.java`: `FastWgsMetricsCollector.addInfo:98-121`,
  `FastWgsMetricsCollector.processRecord:123-157`
- `picard/analysis/WgsMetricsProcessorImpl.java`: `WgsMetricsProcessorImpl.processFile:85-110`

**Rust.**
- `crates/core/src/helpers/wgs_threads.rs`: `Batches`, `EdgeBatches`
- `crates/core/src/picard/analysis/counter_manager.rs`: `Counter::restore`

**Compared with.** The single-threaded WGS collectors. Processors: more than one. Stringency: STRICT or SILENT.

**Claim.** For a BAM scan the three histograms and excluded-base counts at the consistency check are identical.
The first exception, warnings, progress positions and the records read through a stop are unchanged.

**Premises.**

1. Filtering, interval queries, lookahead, emission and the accumulation threshold are decided on the caller.
   A deferred read still increments the size of each aligned locus once. [entry: EQH-DEFER-COUNTS]
2. In the ordinary collector, deferral requires bounded, ordered, disjoint blocks within the read and alignment,
   a readable name, both arrays and no quality 127. [branch: Batches::accept]
3. In the fast collector the iterator still supplies both kinds of edge. Each deferred BEGIN fits its read, reference
   and counter window, starts at the event position or one after it and has valid earlier-name comparisons.
   [branch: EdgeBatches::begin_read]
4. The fast path with a stop and the nonzero collector with an edge iterator retain their single-thread loops.
   [branch: CollectWgsMetrics::run_policy]
5. The workers own their inputs, use no shared collector and make no calls into the pool. [entry: EQH-POOL]
6. The guards ask a record for its name, bases, qualities and CIGAR before the direct path does. That hides no error. A damaged name
   or array fails again at each call. [java: htsjdk/samtools/BAMRecord.java: BAMRecord.getReadName:251-258]
   [java: htsjdk/samtools/BAMRecord.java: BAMRecord.getReadBases:367-374]
   [java: htsjdk/samtools/BAMRecord.java: BAMRecord.getBaseQualities:377-384] The iterators need the alignment blocks before they
   call a guard, so the CIGAR has been decoded. [entry: EQH-LOCUS-COUNTER] Damaged tags fail only at the first call, and no guard
   asks for a tag. [code: Batches::accept, EdgeBatches::begin_read] A record that a guard has seen answers like one that nobody has
   asked: `a_batch_leaves_every_error_to_the_direct_path`.

**Argument.** In the ordinary case, keep the reads accepted since the last cut, including survivors in their original
order. At a cut the mask contains precisely the emitted nonempty, non-N positions of this slice. The next read
cannot add to them. Retaining every alignment ending at or beyond the first pending position suffices for the
next slice. When the accumulator empties, a new sequence or a return to an earlier range forces a cut.
Otherwise earlier ranges are disjoint. The name table links blocks by exact name in insertion order. At each
position the earlier links with a qualifying, called base are exactly the previous entries of the serial set.
Only the first such observation counts as high quality. The first cap qualities above two count before that
test. All other exclusions and the high-quality cap follow by counting the corresponding cases. The caller
handles empty loci. A refused record ends deferral and the iterator replays only pending bases, without
changing sizes. Deferral can restart only at an empty accumulator. All directly counted positions have then
been consumed or skipped, and the deferred read starts a new name set just as direct counting would.
The original collector therefore observes any failure at its original locus.

Fast mode retains the edge set on the caller. Its quality predicate, including its treatment of earlier no-calls,
is evaluated while the set still has exactly its original members. The position of a BEGIN event determines
order, while its reference start determines where the block contributes. A cut before the next increasing
event partitions each crossing block into a prefix and a suffix. The suffix list preserves BEGIN order.
Unmasked reference bases contribute base counts even where the iterator emits no depth. Only emitted
non-N loci contribute depth and capping. The caller still advances the counter window. A returned slice
restores only the part at or beyond its current offset, precisely the part surviving a rebase or clear.
The caller drains before a sequence change, backward event or unsafe access. On a mid-locus handoff the
slice includes all earlier BEGIN contributions and excludes the current depth observation.
After the guarded base loop succeeds, addInfo checks the record hash once before inserting the BEGIN.
It propagates a decoding failure directly. Retrying processRecord here could lose the first tag error.

Each histogram cell and exclusion is a sum modulo 2^64. Disjoint contributions can therefore be added
in job order, including after serial contributions. Workers cannot report a failure or a message. Reference
fetches, stops, logging and all fallible operations remain on the input thread. Floating-point calculations,
sampling and file emission run once after the merge.

**Limits.** Worker storage is bounded by the slice and queue limits. Excess depth or oversized records can end
deferral. The original accumulator, name sets, reference and output histograms retain their input-dependent sizes.
This claim excludes resource exhaustion and elapsed times.

**Tests.** `spanning_reads_share_one_cap_and_one_name_set`, `direct_counts_must_drain_before_the_next_batch`,
`edge_tails_keep_quality_order_across_an_unreported_position`, `begin_propagates_first_tag_failure`,
`a_damaged_record_fails_like_its_getters`, `a_batch_leaves_every_error_to_the_direct_path`.

**Evidence.** Against Picard on 1, 2, 4 and 8 processors, with exit status, files, exception, warnings and errors: 6,617 inputs of the
three commands, 2,056 of them in fast mode, with damaged records, truncated files, very uneven depth and positions near 2^31; and one
damaged record in 40 ways, with mapping quality 60 and 0. All equal. In one input Picard's own failure depends on the number of
processors, and so does this one. Eleven errors put in at the borders, carries and counts of the batches were all found.

### EQP-UMI-SINGLE A duplicate set containing one record

**Java.**
- `picard/sam/markduplicates/UmiGraph.java`: `UmiGraph.<init>:73-104`, `UmiGraph.joinUmisIntoDuplicateSets:106-203`
- `picard/sam/markduplicates/UmiAwareDuplicateSetIterator.java`: `UmiAwareDuplicateSetIterator.process:130-186`
- `picard/sam/markduplicates/SimpleMarkDuplicatesWithMateCigar.java`: `SimpleMarkDuplicatesWithMateCigar.doWork:89-228`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/umi_graph.rs`: `UmiGraph::new`, `UmiGraph::into_subsets`
- `crates/core/src/picard/sam/markduplicates/umi_aware_duplicate_set_iterator.rs`: `UmiAwareDuplicateSetIterator::process`
- `crates/core/src/picard/sam/markduplicates/simple_mark_duplicates_with_mate_cigar.rs`: `Mark::accept`

**Compared with.** The general graph and optical duplicate paths. Processors: any. Stringency: any.

**Claim.** Moving the only read into a new set gives the same label, tags, flags and metrics.
Omitting the two optical tracking collections for a singleton preserves diagnostics and counts.

**Premises.**

1. The first missing-tag check and normalization have succeeded. [error: UmiGraph::new]
2. Only the iterator can consume its input set. It has already obtained the library and metrics
   row before joining. [code: UmiAwareDuplicateSetIterator::process]
3. The graph shortcut and the optical shortcut each test the size of their own set.
   [branch: UmiGraph::into_subsets, Mark::accept]

**Argument.** One normalized label gives one count of one and a graph with one vertex and no
comparisons at every distance. The same read wins by count or, with an N, by fewest Ns.
Nothing changes the label between normalization and assignment. A fresh child accepts its
first record without comparing it. Assignment therefore acts on that record directly, with
the same empty-tag removal, molecular identifier and transient label. The parent disappears.
Subsequent metric updates and sorting still visit a fresh child. The first name always enters
an empty name set. Parsing, error checks and library allocation still happen, and neither zero
nor one location can pass the test for optical tracking.

**Limits.** The public join keeps its parent. Sets with several reads retain the original
traversal and tie rules.

**Tests.** `a_single_read_moves_into_the_set_that_the_graph_makes`

### EQP-MATE-LIBRARY Read the mapped read group once

**Java.**
- `picard/sam/markduplicates/MarkDuplicatesWithMateCigarIterator.java`: `MarkDuplicatesWithMateCigarIterator.markDuplicatesAndGetTheNextAvailable:346-467`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar_iterator.rs`: `MarkDuplicatesWithMateCigarIterator::markDuplicatesAndGetTheNextAvailable`

**Compared with.** A second read group lookup for metrics. Processors: any. Stringency: any.

**Claim.** The library ID, metrics row and first error are unchanged.

**Premises.**

1. The mapped read supplied its read group, possibly absent, through the same checked cast as
   the ID lookup. [error: MarkDuplicatesWithMateCigarIterator::markDuplicatesAndGetTheNextAvailable]
2. The two lookups use their respective immutable headers. Neither polling nor buffering changes
   the read group on the queued copy. [code: MarkDuplicatesWithMateCigarIterator::markDuplicatesAndGetTheNextAvailable]

**Argument.** A failing cast still stops before assigning an ID. After success the metrics
library name is a pure lookup on the same group and header. Keeping that name across polling
does not insert a metrics row. That insertion still follows advancing the input, accepting
the record in the buffer and advancing the ordinal.

**Limits.** Unmapped reads retain the separate lookups.

**Tests.** None.

### EQP-UMI-EDGES Clusters of UMIs without the edges of the graph

**Java.**
- `picard/sam/markduplicates/UmiGraph.java`: `UmiGraph.joinUmisIntoDuplicateSets:106-203`

**Rust.**
- `crates/core/src/picard/sam/markduplicates/umi_graph.rs`: `UmiGraph::joinUmisIntoDuplicateSets`, `cluster_labels`

**Compared with.** The graph of `GraphUtils` with all its edges. Processors: any. Stringency: any.

**Claim.** Every distinct UMI gets the same cluster number, which also decides the order of the groups. The memory
grows with the number of UMIs, not with that of the edges.

**Premises.**

1. The iterator supplies distinct normalized labels in the same map traversal order. [code: UmiGraph::new]
2. Normalization admits only letters in `ATCGNatcgn` and the hyphen. [error: UmiUtil::normalized_umi]
3. Every label has the length of the first before the search starts. [error: cluster_labels]
4. The graph gives a node its index when it first adds it, and joins the nodes in the order of these indices, each with
   its neighbors in the order in which the edges were added. [code: Graph::add_node, Graph::add_edge, Graph::cluster_of_each_node]

**Argument.** Java compares label 0 with every other label first, so a wrong length fails in the same place. At a
distance of 0 or less, distinct labels have no edges, and the indices are those of the labels. Otherwise:

- *Indices.* Java adds node i and then an edge to each later neighbor j, in the order of j. An edge to a node that is in
  the graph adds none. So only later neighbors without an index matter, and the first pass gives them theirs in that
  order. It can stop when all have one.
- *Order of the neighbors.* The edges of a node come from the rows of its earlier neighbors, in their order, and then
  from its own row, so they follow the order of the labels.
- *Joins.* The root of node i takes over the root of each neighbor j. If j has a smaller index, its own turn has put
  both under one root already, because neighbors are mutual, and the join changes no root. The second pass leaves
  those out. Shortening the path to a root never changes the root, and only roots are read at the end.

From 512 labels on, at a distance of 1, both passes look up the labels with one other letter instead of comparing all.
By premise 2 the eleven characters are all that can occur, each neighbor is found once, and sorting the indices, which
are distinct, restores the order.

**Limits.** At a distance above 1 the time grows with the square of the number of distinct labels at one position, as
in Java.

**Tests.** `rows_number_the_labels_as_the_graph_does`
