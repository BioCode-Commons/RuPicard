//! Port of picard/sam/FilterSamReads.java (owner: T03).
use crate::helpers::{
    arguments::Late,
    exceptions,
    hts_records::{AlignmentIo, file_name},
    lifecycle::log,
    progress::{RecordForms, progress_logger},
    uncaught::describe,
};
use crate::picard::cmdline::command_line_program::{NativeResult, OutputFiles, refuse_input};
use ruhtsjdk::htsjdk::samtools::{
    SAMTagValue, SamReadIterator, SamReader, SamReaderFactory, SortOrder,
    filter::{
        AlignedFilter, FilteringSamIterator, IntervalKeepPairFilter, JavascriptSamRecordFilter,
        ReadNameFilter, SamRecordFilter, TagFilter,
    },
    util::{IOUtil, Interval, IntervalList, Log},
};
use rupicard_jdk::java::text::decimal_format::{self, with_pattern};
use std::{
    io::Write,
    path::{Path, PathBuf},
};

#[derive(Clone, Copy, Debug)]
pub struct Filter {
    pub name: &'static str,
    description: &'static str,
}
#[allow(non_snake_case)]
impl Filter {
    pub fn new(value: &str) -> NativeResult<Self> {
        let (name, description) = match value {
            "includeAligned" => (
                "includeAligned",
                "Output aligned reads only. INPUT SAM/BAM/CRAM must be in queryname SortOrder. (Note: first and second of paired reads must both be aligned to be included in OUTPUT.)",
            ),
            "excludeAligned" => (
                "excludeAligned",
                "Output Unmapped reads only. INPUT SAM/BAM/CRAM must be in queryname SortOrder. (Note: first and second of pair must both be aligned to be excluded from OUTPUT.)",
            ),
            "includeReadList" => (
                "includeReadList",
                "Output reads with names contained in READ_LIST_FILE. See READ_LIST_FILE for more detail.",
            ),
            "excludeReadList" => (
                "excludeReadList",
                "Output reads with names *not* contained in READ_LIST_FILE. See READ_LIST_FILE for more detail.",
            ),
            "includeJavascript" => (
                "includeJavascript",
                "Output reads that have been accepted by the JAVASCRIPT_FILE script, that is, reads for which the value of the script is true. See the JAVASCRIPT_FILE argument for more detail. ",
            ),
            "includePairedIntervals" => (
                "includePairedIntervals",
                "Output reads that overlap with an interval from INTERVAL_LIST (and their mate). INPUT must be coordinate sorted.",
            ),
            "includeTagValues" => (
                "includeTagValues",
                "Output reads that have a value of tag TAG that is contained in the values for TAG_VALUES",
            ),
            "excludeTagValues" => (
                "excludeTagValues",
                "Output reads that do not have a value of tag TAG that is contained in the values for TAG_VALUES",
            ),
            _ => return Err(format!("ERROR: '{value}' is not a valid value for Filter.").into()),
        };
        Ok(Self { name, description })
    }
    pub fn getHelpDoc(&self) -> &'static str {
        self.description
    }
}
pub struct FilterSamReads<'a> {
    pub input: &'a str,
    pub output: &'a str,
    /// A null is found only where Picard chooses the filter, after the first file of read names.
    pub filter: Late<Filter>,
    pub read_list: Option<&'a str>,
    pub intervals: Option<&'a str>,
    pub tag: Option<&'a str>,
    pub tag_values: &'a [String],
    pub sort_order: Option<SortOrder>,
    pub javascript: Option<&'a str>,
    pub write_reads_files: bool,
    pub io: AlignmentIo,
}

#[allow(non_snake_case)]
impl FilterSamReads<'_> {
    pub fn setReferenceSequence(&mut self, reference: Option<PathBuf>) {
        self.io.reference = reference;
    }
    /// The filter as Java's string concatenation shows it: a null is "null".
    fn mode(&self) -> &'static str {
        self.filter.as_ref().map_or("null", |filter| filter.name)
    }
    fn filterReads(
        &self,
        mut passing: FilteringSamIterator<SamReadIterator<'_>, Box<dyn SamRecordFilter>>,
    ) -> NativeResult<()> {
        // Re-open the input header only after the filter has primed its first record.
        let mut header = SamReaderFactory::makeDefault()
            .setValidationStringency(self.io.stringency()?)
            .referenceSequenceNullable(self.io.reference.as_deref())?
            .getFileHeader(self.input)?;
        let order = header.getSortOrder();
        if let Some(output_order) = self.sort_order {
            header.setSortOrder(output_order);
        }
        if self.mode() == "includePairedIntervals" && header.getSortOrder() != SortOrder::coordinate
        {
            return Err(exceptions::error(
                "java.lang.UnsupportedOperationException",
                "Input must be coordinate sorted to use includePairedIntervals",
            )
            .into());
        }
        let presorted = header.getSortOrder() == order;
        let log = Log::getInstance("FilterSamReads");
        let name = |path| {
            rupicard_jdk::java::io::file::unix_file_name(Path::new(path)).unwrap_or_default()
        };
        log.infoLazy(|| {
            format!(
                "Filtering [presorted={presorted}] {} -> OUTPUT={} [sortorder={}]",
                name(self.input),
                name(self.output),
                header.getSortOrder()
            )
        });
        let mut writer = self.io.writer(header, presorted, self.output)?;
        let mut progress = progress_logger("FilterSamReads", 1_000_000, "Written", "records");
        while passing.hasNext() {
            progress.addAndRecord(passing.nextOrError()?, |record| writer.addAlignment(record))?;
        }
        passing.close();
        writer.close()?;
        log.infoLazy(|| {
            let count = decimal_format::format(&with_pattern("#,###"), progress.getCount() as f64);
            format!("{count} SAMRecords written to {}", name(self.output))
        });
        Ok(())
    }
    fn reads_file(&self, path: &str) -> PathBuf {
        Path::new(self.output).with_file_name(format!("{}.reads", IOUtil::basename(path)))
    }
    fn writeReadsFile(&self, path: &str) -> NativeResult<()> {
        let file = self.reads_file(path);
        IOUtil::assertFileIsWritable(&file)?;
        {
            let mut reader = self.io.reader(path)?;
            let mut out = IOUtil::openFileForBufferedWriting(&file)?;
            for rec in reader.iterator()? {
                writeln!(out, "{}", rec?.toString()?)?;
            }
            out.flush()?;
            reader.close()?;
        }
        IOUtil::assertFileIsReadable(&file)?;
        Ok(())
    }
    fn getIntervalList(&self, path: &str) -> NativeResult<Vec<Interval>> {
        IOUtil::assertFileIsReadable(path)?;
        Ok(IntervalList::fromFile(path)?.getIntervals().to_vec())
    }
    /// Picard catches every Exception here, but no Error: that leaves the output.
    pub fn doWork(&self) -> NativeResult<i32> {
        // Picard compares the names only. An error below would delete the input.
        self.io.refuse_input([self.input], self.output)?;
        if self.write_reads_files {
            // This file is written before the others are read.
            let before = [
                Some(self.input),
                self.read_list,
                self.intervals,
                self.javascript,
            ];
            refuse_input(before.into_iter().flatten(), self.reads_file(self.input))?;
        }
        if let Err(e) = self.run() {
            if exceptions::is_instance(&*e, "java.lang.Error") {
                return Err(e);
            }
            Log::getInstance("FilterSamReads").errorWithThrowable(
                &describe(e.as_ref()),
                ["Failed to filter ", file_name(self.input)],
            );
            // The original catch also removes a pre-existing output on setup errors.
            let path = Path::new(self.output);
            if path.exists() {
                let removed = if path.is_dir() && !path.is_symlink() {
                    std::fs::remove_dir(path)
                } else {
                    std::fs::remove_file(path)
                };
                if removed.is_err() {
                    Log::getInstance("FilterSamReads").warnLazy(|| {
                        format!(
                            "Failed to delete possibly incomplete output file:{}",
                            rupicard_jdk::java::io::file::absolute(path)
                                .unwrap_or_else(|_| self.output.to_owned())
                        )
                    });
                }
            }
            return Ok(1);
        }
        Ok(0)
    }
    fn run(&self) -> NativeResult<()> {
        IOUtil::assertFileIsReadable(self.input)?;
        IOUtil::assertFileIsWritable(self.output)?;
        if self.write_reads_files {
            self.writeReadsFile(self.input)?;
        }
        let mut reader = self.io.reader(self.input)?;
        let mode = self.filter.as_ref().map_err(Clone::clone)?.name;
        let include = mode.starts_with("include");
        // SAMFileHeader.tryClone would change the version that a script sees.
        let script_filter = if mode == "includeJavascript" {
            Some(JavascriptSamRecordFilter::fromReader(
                exceptions::file_input_stream(self.javascript.ok_or("JAVASCRIPT_FILE is null")?)?,
                reader.getFileHeader().ok_or("Missing SAM header")?,
            )?)
        } else {
            None
        };
        let records = reader.iterator()?;
        let filter: Box<dyn SamRecordFilter> = match mode {
            "includeAligned" | "excludeAligned" => Box::new(AlignedFilter::new(include)),
            "includeReadList" | "excludeReadList" => Box::new(ReadNameFilter::fromFile(
                self.read_list.ok_or("READ_LIST_FILE is null")?,
                include,
            )?),
            "includeJavascript" => Box::new(script_filter.ok_or("Missing script filter")?),
            "includePairedIntervals" => Box::new(IntervalKeepPairFilter::new(
                &self.getIntervalList(self.intervals.ok_or("INTERVAL_LIST is null")?)?,
            )?),
            "includeTagValues" | "excludeTagValues" => {
                Box::new(TagFilter::fromValuesWithIncludeReads(
                    self.tag.ok_or("TAG is null")?.to_owned(),
                    self.tag_values
                        .iter()
                        .cloned()
                        .map(SAMTagValue::String)
                        .collect::<Vec<_>>(),
                    include,
                ))
            }
            _ => {
                return Err(exceptions::error(
                    "java.lang.UnsupportedOperationException",
                    format!("{mode} has not been implemented!"),
                )
                .into());
            }
        };
        self.filterReads(FilteringSamIterator::fromReader(
            records,
            filter,
            mode.ends_with("Aligned"),
        )?)?;
        IOUtil::assertFileIsReadable(self.output)?;
        if self.write_reads_files {
            let mut files = OutputFiles::default();
            files.add(self.reads_file(self.input));
            files.add(self.reads_file(self.output));
            self.writeReadsFile(self.output)?;
        }
        Ok(())
    }
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let mut errors = Vec::new();
        if self.input == self.output {
            errors.push("INPUT file and OUTPUT file must differ!".into());
        }
        let tags = &["includeTagValues", "excludeTagValues"];
        errors.extend(self.checkInputs(
            &["includeReadList", "excludeReadList"],
            self.read_list,
            "READ_LIST_FILE",
        ));
        errors.extend(self.checkInputs(
            &["includePairedIntervals"],
            self.intervals,
            "INTERVAL_LIST",
        ));
        errors.extend(self.checkInputs(&["includeJavascript"], self.javascript, "JAVASCRIPT_FILE"));
        errors.extend(self.checkInputs(tags, self.tag, "TAG"));
        if tags.contains(&self.mode()) && self.tag_values.is_empty() {
            log("FilterSamReads").warn(["Running FilterSamReads with a Tag Filter but no TAG_VALUE argument provided.  This will recreate the original input file i.e. not filter anything"]);
        }
        (!errors.is_empty()).then_some(errors)
    }
    fn checkInputs(&self, filters: &[&str], value: Option<&str>, field: &str) -> Option<String> {
        let mode = self.mode();
        match (filters.contains(&mode), value) {
            (true, None) => Some(format!(
                "{field} must be specified when using FILTER={mode}, but it was null."
            )),
            (false, Some(v)) => Some(format!(
                "{field} may only be specified when using FILTER from {}, FILTER value: {mode}, {field} value: {v}",
                filters.join(", ")
            )),
            _ => None,
        }
    }
}
