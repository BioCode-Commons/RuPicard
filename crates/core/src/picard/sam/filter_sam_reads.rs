//! Port of picard/sam/FilterSamReads.java (owner: T03).
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{
    SAMTagValue, SamReadIterator, SamReader, SamReaderFactory, SortOrder, ValidationStringency,
    filter::{
        AlignedFilter, FilteringSamIterator, IntervalKeepPairFilter, JavascriptSamRecordFilter,
        ReadNameFilter, SamRecordFilter, TagFilter,
    },
    util::{IOUtil, Interval, IntervalList},
};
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
    pub filter: Filter,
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
    fn filterReads(
        &self,
        mut passing: FilteringSamIterator<SamReadIterator<'_>, Box<dyn SamRecordFilter>>,
    ) -> NativeResult<()> {
        // Re-open the input header only after the filter has primed its first record.
        let mut header = SamReaderFactory::makeDefault()
            .setValidationStringency(ValidationStringency::valueOf(&self.io.policy)?)
            .referenceSequenceNullable(self.io.reference.as_deref())?
            .getFileHeader(self.input)?;
        let order = header.getSortOrder();
        if let Some(output_order) = self.sort_order {
            header.setSortOrder(output_order);
        }
        if self.filter.name == "includePairedIntervals"
            && header.getSortOrder() != SortOrder::coordinate
        {
            return Err("Input must be coordinate sorted to use includePairedIntervals".into());
        }
        let presorted = header.getSortOrder() == order;
        let mut writer = self.io.writer(header, presorted, self.output)?;
        while passing.hasNext() {
            writer.addAlignment(passing.nextOrError()?)?;
        }
        passing.close();
        writer.close()?;
        Ok(())
    }
    fn writeReadsFile(&self, path: &str) -> NativeResult<()> {
        let file =
            Path::new(self.output).with_file_name(format!("{}.reads", IOUtil::basename(path)));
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
    pub fn doWork(&self) -> i32 {
        if let Err(e) = self.run() {
            eprintln!("Failed to filter {}: {e}", self.input);
            // The original catch also removes a pre-existing output on setup errors.
            let path = Path::new(self.output);
            if path.exists() {
                let removed = if path.is_dir() && !path.is_symlink() {
                    std::fs::remove_dir(path)
                } else {
                    std::fs::remove_file(path)
                };
                if let Err(err) = removed {
                    eprintln!(
                        "Failed to delete possibly incomplete output file:{} ({err})",
                        self.output
                    );
                }
            }
            return 1;
        }
        0
    }
    fn run(&self) -> NativeResult<()> {
        IOUtil::assertFileIsReadable(self.input)?;
        IOUtil::assertFileIsWritable(self.output)?;
        if self.write_reads_files {
            self.writeReadsFile(self.input)?;
        }
        let mut reader = self.io.reader(self.input)?;
        let mode = self.filter.name;
        let include = mode.starts_with("include");
        let header = if mode == "includeJavascript" {
            Some(
                reader
                    .getFileHeader()
                    .ok_or("Missing SAM header")?
                    .tryClone()?,
            )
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
            "includeJavascript" => Box::new(JavascriptSamRecordFilter::fromFile(
                self.javascript.ok_or("JAVASCRIPT_FILE is null")?,
                header.as_ref().ok_or("Missing SAM header")?,
            )?),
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
            _ => return Err(format!("{mode} has not been implemented!").into()),
        };
        self.filterReads(FilteringSamIterator::fromReader(
            records,
            filter,
            mode.ends_with("Aligned"),
        )?)?;
        IOUtil::assertFileIsReadable(self.output)?;
        if self.write_reads_files {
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
        if tags.contains(&self.filter.name) && self.tag_values.is_empty() {
            eprintln!(
                "Running FilterSamReads with a Tag Filter but no TAG_VALUE argument provided.  This will recreate the original input file i.e. not filter anything"
            );
        }
        (!errors.is_empty()).then_some(errors)
    }
    fn checkInputs(&self, filters: &[&str], value: Option<&str>, field: &str) -> Option<String> {
        let mode = self.filter.name;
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
