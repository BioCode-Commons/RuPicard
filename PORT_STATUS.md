# Rust port verification status

This snapshot targets the production sources of Picard 3.5.0 at
`a53d7ebd`. Of 497 source files, 496 have Rust mappings covering 3,768
declarations. BaitDesigner accounts for the remaining 22 declarations.

Of the 496 mapped files, 464 have passed individual differential checks.
The tally includes 450 earlier ports, 11 tested separately and three
verified with RuHTSJDK at the revision below. The remaining 32 mapped
files are under review. Individual results do not cover every combination
of commands in the integrated binary.

The two basecalls export commands and BaitDesigner have no standalone
entry point. Some other commands are available with known limitations.
RuHTSJDK is pinned to `5a61804eb20004820957feff6ef0044841906a0a`.
The RunInfo.xml reader uses roxmltree 0.21.3.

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

## New files

| Picard source | Status | Verification notes |
| --- | --- | --- |
| [analysis/CollectMultipleMetrics.java](./crates/core/src/picard/analysis/collect_multiple_metrics.rs) | Under review | Header option order, error details and RNA dependencies remain under review. |
| [analysis/CollectRnaSeqMetrics.java](./crates/core/src/picard/analysis/collect_rna_seq_metrics.rs) | Under review | Transcripts with the same name and bounds can share coverage across genes. Traversal can change the reported strand bias or cause a Java exception. |
| [analysis/directed/RnaSeqMetricsCollector.java](./crates/core/src/picard/analysis/directed/rna_seq_metrics_collector.rs) | Under review | Transcripts with the same name and bounds can share coverage across genes. Traversal can change the reported strand bias or cause a Java exception. |
| [analysis/replicates/CollectIndependentReplicateMetrics.java](./crates/core/src/picard/analysis/replicates/collect_independent_replicate_metrics.rs) | Passed separately | Repeat the checks in the integrated build. |
| [annotation/GeneAnnotationReader.java](./crates/core/src/picard/annotation/gene_annotation_reader.rs) | Under review | Transcripts with the same name and bounds can share coverage across genes. Traversal can change the reported strand bias or cause a Java exception. |
| [annotation/RefFlatReader.java](./crates/core/src/picard/annotation/ref_flat_reader.rs) | Under review | Transcripts with the same name and bounds can share coverage across genes. Traversal can change the reported strand bias or cause a Java exception. |
| [cmdline/CommandLineProgram.java](./crates/core/src/picard/cmdline/command_line_program.rs) | Under review | Temporary directory selection depends on the account name when USER is absent or overridden. |
| [fingerprint/CalculateFingerprintMetrics.java](./crates/core/src/picard/fingerprint/calculate_fingerprint_metrics.rs) | Passed separately | Repeat the checks in the integrated build. |
| [fingerprint/CheckFingerprint.java](./crates/core/src/picard/fingerprint/check_fingerprint.rs) | Passed separately | Repeat the checks in the integrated build. |
| [fingerprint/ClusterCrosscheckMetrics.java](./crates/core/src/picard/fingerprint/cluster_crosscheck_metrics.rs) | Passed separately | Repeat the checks in the integrated build. |
| [fingerprint/CrosscheckFingerprints.java](./crates/core/src/picard/fingerprint/crosscheck_fingerprints.rs) | Under review | Concurrent traversal can permute matrix rows and columns. Compare identifiers and all keyed values. |
| [fingerprint/CrosscheckReadGroupFingerprints.java](./crates/core/src/picard/fingerprint/crosscheck_read_group_fingerprints.rs) | Under review | Concurrent traversal can permute matrix rows and columns. Compare identifiers and all keyed values. |
| [fingerprint/ExtractFingerprint.java](./crates/core/src/picard/fingerprint/extract_fingerprint.rs) | Passed separately | Repeat the checks in the integrated build. |
| [fingerprint/FingerprintChecker.java](./crates/core/src/picard/fingerprint/fingerprint_checker.rs) | Under review | Check floating-point accumulation beyond the last digit, group ordering and early score reads. |
| [fingerprint/IdentifyContaminant.java](./crates/core/src/picard/fingerprint/identify_contaminant.rs) | Passed separately | Repeat the checks in the integrated build. |
| [illumina/BarcodeExtractor.java](./crates/core/src/picard/illumina/barcode_extractor.rs) | Under review | Tied, colliding barcode keys can change assignments with permissive matching settings. |
| [illumina/BasecallsConverter.java](./crates/core/src/picard/illumina/basecalls_converter.rs) | Under review | Direct comparisons passed. Parser behavior and barcode ties remain open. |
| [illumina/BasecallsConverterBuilder.java](./crates/core/src/picard/illumina/basecalls_converter_builder.rs) | Under review | Callbacks can run on a different thread than in Java even when record output matches. |
| [illumina/CheckIlluminaDirectory.java](./crates/core/src/picard/illumina/check_illumina_directory.rs) | Passed separately | Repeat the checks in the integrated build. |
| [illumina/ClusterDataToSamConverter.java](./crates/core/src/picard/illumina/cluster_data_to_sam_converter.rs) | Under review | The caller and the record do not share mutable arrays as in Java. See [RuHTSJDK #53](https://github.com/BioCode-Commons/RuHTSJDK/issues/53). |
| [illumina/CollectIlluminaBasecallingMetrics.java](./crates/core/src/picard/illumina/collect_illumina_basecalling_metrics.rs) | Under review | Malformed tile data can change the first parser error or shift a record between tiles. |
| [illumina/CollectIlluminaLaneMetrics.java](./crates/core/src/picard/illumina/collect_illumina_lane_metrics.rs) | Passed | CLI and direct tests passed, including mixed metric classes. |
| [illumina/ExtractBarcodesProgram.java](./crates/core/src/picard/illumina/extract_barcodes_program.rs) | Under review | Tied, colliding barcode keys can change assignments with permissive matching settings. |
| [illumina/ExtractIlluminaBarcodes.java](./crates/core/src/picard/illumina/extract_illumina_barcodes.rs) | Under review | Check exception types, causes and failure behavior when a lane is missing. |
| [illumina/IlluminaBasecallsToFastq.java](./crates/core/src/picard/illumina/illumina_basecalls_to_fastq.rs) | Under review | The direct rerun completed after a Java stall. Command-line integration and converter dependencies remain open. |
| [illumina/IlluminaBasecallsToSam.java](./crates/core/src/picard/illumina/illumina_basecalls_to_sam.rs) | Under review | The direct API was tested. Command-line integration and converter dependencies remain open. |
| [illumina/MarkIlluminaAdapters.java](./crates/core/src/picard/illumina/mark_illumina_adapters.rs) | Passed separately | Repeat the checks in the integrated build. |
| [illumina/SortedBasecallsConverter.java](./crates/core/src/picard/illumina/sorted_basecalls_converter.rs) | Under review | Callbacks can run on a different thread than in Java even when record output matches. |
| [illumina/UnsortedBasecallsConverter.java](./crates/core/src/picard/illumina/unsorted_basecalls_converter.rs) | Under review | Callbacks can run on a different thread than in Java even when record output matches. |
| [illumina/parser/IlluminaDataProviderFactory.java](./crates/core/src/picard/illumina/parser/illumina_data_provider_factory.rs) | Under review | Malformed tile data can change the first parser error or shift a record between tiles. |
| [illumina/parser/TileMetricsUtil.java](./crates/core/src/picard/illumina/parser/tile_metrics_util.rs) | Under review | The public tile sequence can vary. Compare by tile and check numeric rounding and NaN values separately. |
| [illumina/quality/CollectHiSeqXPfFailMetrics.java](./crates/core/src/picard/illumina/quality/collect_hi_seq_x_pf_fail_metrics.rs) | Under review | Seeded sampling agrees. Errors on damaged input still need verification. |
| [sam/FilterSamReads.java](./crates/core/src/picard/sam/filter_sam_reads.rs) | Passed | JavaScript filtering and equivalent failures verified. |
| [sam/MergeSamFiles.java](./crates/core/src/picard/sam/merge_sam_files.rs) | Under review | Tied records in an unsorted merge can change which sequence survives downstream duplicate removal. |
| [sam/SamErrorMetric/CollectSamErrorMetrics.java](./crates/core/src/picard/sam/sam_error_metric/collect_sam_error_metrics.rs) | Under review | Direct comparisons passed. Ambiguous overlap pairing remains open. |
| [sam/SamErrorMetric/ErrorType.java](./crates/core/src/picard/sam/sam_error_metric/error_type.rs) | Under review | The choice among multiple eligible mates can change overlap error counts. |
| [sam/SamErrorMetric/OverlappingReadsErrorCalculator.java](./crates/core/src/picard/sam/sam_error_metric/overlapping_reads_error_calculator.rs) | Under review | The choice among multiple eligible mates can change overlap error counts. |
| [sam/ValidateSamFile.java](./crates/core/src/picard/sam/validate_sam_file.rs) | Under review | Verbose array identifiers differ. Some malformed BAM inputs also produce different partial reports. |
| [sam/markduplicates/MarkDuplicatesWithMateCigar.java](./crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar.rs) | Passed separately | Repeat the checks in the integrated build. |
| [sam/markduplicates/MarkDuplicatesWithMateCigarIterator.java](./crates/core/src/picard/sam/markduplicates/mark_duplicates_with_mate_cigar_iterator.rs) | Passed separately | Repeat the checks in the integrated build. |
| [sam/markduplicates/util/MarkQueue.java](./crates/core/src/picard/sam/markduplicates/util/mark_queue.rs) | Passed separately | Repeat the checks in the integrated build. |
| [sam/markduplicates/util/PhysicalLocationForMateCigarSet.java](./crates/core/src/picard/sam/markduplicates/util/physical_location_for_mate_cigar_set.rs) | Under review | Membership in optical duplicate groups can differ even with matching aggregate counts. |
| [sam/markduplicates/util/ReadEndsForMateCigar.java](./crates/core/src/picard/sam/markduplicates/util/read_ends_for_mate_cigar.rs) | Under review | Membership in optical duplicate groups can differ even with matching aggregate counts. |
| [sam/util/PrimaryAlignmentKey.java](./crates/core/src/picard/sam/util/primary_alignment_key.rs) | Under review | The enum identity hash is specific to a JVM instance. |
| [util/AdapterMarker.java](./crates/core/src/picard/util/adapter_marker.rs) | Under review | Equal counts and colliding adapter keys can change the XT clipping tag. |
| [vcf/filter/FilterVcf.java](./crates/core/src/picard/vcf/filter/filter_vcf.rs) | Passed | JavaScript filtering and index lookups verified. See the performance regression above. |
