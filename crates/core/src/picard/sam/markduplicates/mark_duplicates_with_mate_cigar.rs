//! Port of picard/sam/markduplicates/MarkDuplicatesWithMateCigar.java (owner: T17).
use super::{
    mark_duplicates_with_mate_cigar_iterator::MarkDuplicatesWithMateCigarIterator as Iter,
    simple_mark_duplicates_with_mate_cigar::with_exception_class,
    util::{
        abstract_mark_duplicates_command_line_program::{
            AbstractMarkDuplicatesCommandLineProgram as Shared, DuplicationMetricsFile,
            InputReaders,
        },
        optical_duplicate_finder::OpticalDuplicateFinder,
    },
};
use crate::{
    helpers::hts_records::{AlignmentIo, OnInputError},
    picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMRecord, SAMTagValue, ScoringStrategy, SortOrder,
    metrics::MetricsFile,
    util::{IOUtil, Log},
};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{
    collections::{BTreeMap, HashSet},
    path::PathBuf,
};
const CLASS: &str = "picard.sam.markduplicates.MarkDuplicatesWithMateCigar";

pub struct MarkDuplicatesWithMateCigar {
    pub shared: Shared,
    pub io: AlignmentIo,
    pub headers: MetricsFile<i32>,
    pub comments: Vec<String>,
    pub output: String,
    pub metrics: String,
    pub tmp_dirs: Vec<PathBuf>,
    pub scoring: Option<ScoringStrategy>,
    pub optical_duplicate_finder: OpticalDuplicateFinder,
    pub remove_duplicates: bool,
    pub add_pg_tag_to_reads: bool,
    pub minimum_distance: i32,
    pub skip_pairs_with_no_mate_cigar: bool,
    pub block_size: i32,
    warned_null: bool,
    warned_missing: bool,
}
impl Default for MarkDuplicatesWithMateCigar {
    fn default() -> Self {
        Self {
            shared: Shared {
                program_group_name: Some("MarkDuplicatesWithMateCigar".into()),
                ..Default::default()
            },
            io: AlignmentIo::default(),
            headers: MetricsFile::new(),
            comments: vec![],
            output: String::new(),
            metrics: String::new(),
            tmp_dirs: vec![],
            scoring: Some(ScoringStrategy::TOTAL_MAPPED_REFERENCE_LENGTH),
            optical_duplicate_finder: OpticalDuplicateFinder::default(),
            remove_duplicates: false,
            add_pg_tag_to_reads: true,
            minimum_distance: -1,
            skip_pairs_with_no_mate_cigar: true,
            block_size: 100000,
            warned_null: false,
            warned_missing: false,
        }
    }
}
#[allow(non_snake_case)]
impl MarkDuplicatesWithMateCigar {
    pub fn doWork(&mut self) -> NativeResult<i32> {
        self.execute()
            .map_err(|e| with_exception_class(e, self.io.reference.as_deref()))
    }
    fn execute(&mut self) -> NativeResult<i32> {
        IOUtil::assertInputsAreValid(&self.shared.inputs)?;
        IOUtil::assertFileIsWritable(&self.output)?;
        IOUtil::assertFileIsWritable(&self.metrics)?;
        let mut owners = InputReaders::default();
        let input = self.shared.openInputs(true, &mut owners)?;
        let mut output = input.header.tryClone()?;
        if output.getSortOrder() != SortOrder::coordinate {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some("This program requires inputs in coordinate SortOrder".into()),
            }
            .into());
        }
        for comment in &self.comments {
            output.addComment(comment);
        }
        self.setPGIdsSeen(&output);
        let chained = self.shared.getChainedPgIds(&mut output)?;
        let writer = self
            .io
            .marked_output(&self.shared.inputs, &self.output, output);
        let (mut iter, seen) = writer.write(OnInputError::Abandon, |emit| {
            let max = self.io.max_records.ok_or(JavaException {
                class: "java.lang.NullPointerException",
                message: Some(r#"Cannot invoke "java.lang.Integer.intValue()" because "this.MAX_RECORDS_IN_RAM" is null"#.into())
            })?;
            if self.tmp_dirs.is_empty() {
                self.tmp_dirs.push(std::env::temp_dir())
            }
            let mut iter = Iter::new(
                input.header,
                input.iterator,
                self.optical_duplicate_finder.clone(),
                self.scoring,
                self.minimum_distance,
                self.remove_duplicates,
                self.skip_pairs_with_no_mate_cigar,
                max,
                self.block_size,
                &self.tmp_dirs,
            )?;
            let mut seen = 0u64;
            while iter.hasNext() {
                let mut rec = iter.next()?;
                seen = seen.wrapping_add(1);
                if seen.is_multiple_of(1_000_000) {
                    iter.logMemoryStats()
                }
                self.updateProgramRecord(&mut rec, chained.as_ref())?;
                emit(rec)?;
            }
            iter.close();
            Ok((iter, seen as i64))
        })?;
        // Only report final counts after the iterator and writer both close.
        let _ = iter.getOpticalDupesByLibraryId()?;
        let log = Log::getInstance(CLASS);
        log.infoLazy(|| format!("Processed {seen} records"));
        let missing = iter.getNumRecordsWithNoMateCigar()?;
        log.infoLazy(|| format!("Found {missing} records with no mate cigar optional tag."));
        let duplicates = iter.getNumDuplicates()?;
        log.infoLazy(|| format!("Marking {duplicates} records as duplicates."));
        let libraries = iter.getLibraryIdGenerator()?;
        log.infoLazy(|| {
            format!(
                "Found {} optical duplicate clusters.",
                libraries.getNumberOfOpticalDuplicateClusters()
            )
        });
        let mut file = DuplicationMetricsFile::new();
        for h in self.headers.getHeaders() {
            file.addHeader(h.clone());
        }
        Shared::finalizeAndWriteMetrics(libraries, &mut file, &self.metrics)?;
        Ok(0)
    }
    fn updateProgramRecord(
        &mut self,
        record: &mut SAMRecord,
        chained: Option<&BTreeMap<Option<String>, String>>,
    ) -> NativeResult<()> {
        if self.shared.program_record_id.is_some() && self.add_pg_tag_to_reads {
            let id = record
                .getStringAttribute("PG")
                .map_err(|e| JavaException {
                    class: e.className(),
                    message: Some(e.getMessage().into()),
                })?
                .map(str::to_owned);
            if id.is_none() {
                if !self.warned_null {
                    self.warned_null = true;
                    Log::getInstance(CLASS).warn([format!(
                        "Encountered a record with no program record, program group chaining will not occur for this read: {}",
                        record.toString()?
                    )]);
                }
            } else if let Some(next) = chained.and_then(|m| m.get(&id)) {
                record.setAttribute("PG", SAMTagValue::String(next.clone()))?;
            } else if !self.warned_missing {
                self.warned_missing = true;
                eprintln!(
                    "Encountered a record with an intermediate program record, program group chaining will not occur for this read: {}",
                    record.toString()?
                );
            }
        }
        Ok(())
    }
    fn setPGIdsSeen(&mut self, header: &SAMFileHeader) {
        let prev: HashSet<_> = header
            .getProgramRecords()
            .iter()
            .filter_map(|p| p.getPreviousProgramGroupId())
            .collect();
        for p in header.getProgramRecords() {
            let id = p.getId();
            if !id.is_some_and(|v| prev.contains(v)) {
                self.shared.pg_ids_seen.push(id.map(str::to_owned));
            }
        }
    }
}
