//! Port of picard/sam/markduplicates/CheckDuplicateMarking.java (owner: T17).
#![allow(non_snake_case)]

use crate::{
    helpers::{
        hts_records::AlignmentIo,
        hts_records3::{QuerySorter, RecordStream},
    },
    picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SAMRecord, SAMRecordComparator, SAMRecordError, SAMRecordQueryNameComparator,
    SamReader, SamReaderError, SamReaderFactoryError, SortOrder,
    util::{IOUtil, SortingError},
};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Mode {
    name: &'static str,
    message: &'static str,
}
impl Mode {
    const fn new(name: &'static str, message: &'static str) -> Self {
        Self { name, message }
    }
    pub const ALL: Self = Self::new("ALL", "Check all reads.");
    pub const PRIMARY_ONLY: Self = Self::new("PRIMARY_ONLY", "Check primary alignments.");
    pub const PRIMARY_MAPPED_ONLY: Self =
        Self::new("PRIMARY_MAPPED_ONLY", "Check mapped alignments.");
    pub const PRIMARY_PROPER_PAIR_ONLY: Self =
        Self::new("PRIMARY_PROPER_PAIR_ONLY", "Check mapped alignments.");
    pub const fn getHelpDoc(self) -> &'static str {
        self.message
    }
    pub fn parse(raw: &str) -> NativeResult<Self> {
        [
            Self::ALL,
            Self::PRIMARY_ONLY,
            Self::PRIMARY_MAPPED_ONLY,
            Self::PRIMARY_PROPER_PAIR_ONLY,
        ]
        .into_iter()
        .find(|m| m.name == raw)
        .ok_or_else(|| format!("'{raw}' is not a valid value for Mode.").into())
    }
}

pub struct CheckDuplicateMarking<'a> {
    input: &'a str,
    output: Option<&'a str>,
    mode: Option<Mode>,
    io: AlignmentIo,
    info: bool,
    warnings: bool,
    currentReadName: String,
    currentReadDuplicateMarked: bool,
    numBadRecords: i32,
    checked: u64,
}

impl<'a> CheckDuplicateMarking<'a> {
    const NUM_WARNINGS: i32 = 100;
    pub fn new(
        input: &'a str,
        output: Option<&'a str>,
        mode: Option<Mode>,
        io: AlignmentIo,
        verbosity: &str,
    ) -> Self {
        Self {
            input,
            output,
            mode,
            io,
            info: matches!(verbosity, "INFO" | "DEBUG"),
            warnings: verbosity != "ERROR",
            currentReadName: String::new(),
            currentReadDuplicateMarked: false,
            numBadRecords: 0,
            checked: 0,
        }
    }

    // The common native reader and sorter return boxed errors. Keep the
    // underlying Java exception classes when crossing the command boundary.
    fn failure(&self, error: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
        let (class, message) = if let Some(e) = error.downcast_ref::<SamReaderError>() {
            (e.className(), e.getMessage())
        } else if let Some(e) = error.downcast_ref::<SamReaderFactoryError>() {
            (e.className(), e.getMessage())
        } else if let Some(e) = error.downcast_ref::<SortingError>() {
            (e.className(), e.getMessage())
        } else {
            return error;
        };
        if class == "java.io.IOException" {
            return format!(
                "picard.PicardException: Error while reading input file {}: {error}",
                self.input
            )
            .into();
        }
        match message {
            Some(message) => format!("{class}: {message}").into(),
            None => class.into(),
        }
    }

    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(self.input)
            .map_err(|e| format!("{}: {}", e.className(), e.getMessage()))?;
        if let Some(path) = self.output {
            IOUtil::assertFileIsWritable(path)
                .map_err(|e| format!("{}: {}", e.className(), e.getMessage()))?;
        }
        let mut reader = self.io.reader(self.input).map_err(|e| self.failure(e))?;
        let work = self.getSortedRecordsFromReader(&mut reader);
        if work.is_ok() {
            if self.numBadRecords > 0 {
                eprintln!(
                    "ERROR\tCheckDuplicateMarking\tFound {} records that do not agree on their duplicate flag.",
                    self.numBadRecords
                );
            } else if self.info {
                eprintln!("INFO\tCheckDuplicateMarking\tAll records' duplicate markings agree.");
            }
        }
        // Preserve the original failure if closing the reader also fails.
        let closed = reader.close();
        work.map_err(|e| self.failure(e))?;
        closed.map_err(|e| self.failure(Box::new(e)))?;
        Ok(i32::from(self.numBadRecords > 0))
    }

    // The spill iterator borrows its sorting collection. Consume it in this
    // scope, after sorting has succeeded and before dropping the collection.
    fn getSortedRecordsFromReader(
        &mut self,
        reader: &mut FactorySamReader<'static>,
    ) -> NativeResult<()> {
        let header = reader.getSharedFileHeader().ok_or("Missing input header")?;
        // Keep the lazy representation private. Existing output paths and
        // streams retain their original read and error order.
        let packed = matches!(self.io.policy.as_str(), "STRICT" | "SILENT")
            && self.input.ends_with(".bam")
            && std::fs::metadata(self.input).is_ok_and(|m| m.is_file())
            && self.output.is_none_or(|path| {
                std::fs::symlink_metadata(path)
                    .is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound)
            });
        if packed {
            reader.prepare_packed_bam_scan(0);
        }
        if header.getSortOrder() == SortOrder::queryname {
            let mut records = reader.iterator()?.map(|item| item.map_err(Into::into));
            return self.checkDuplicateMarkingsInIterator(&mut records);
        }
        if self.info {
            eprintln!(
                "INFO\tCheckDuplicateMarking\tInput file isn't queryname sorted. Sorting into temp space."
            );
        }
        let mut sorter = QuerySorter::configured(header, &self.io, packed, |a, b| {
            compare_query_names(a, b).map_err(|e| format!("{}: {e}", e.className()))
        })?;
        for (i, item) in reader.iterator()?.enumerate() {
            sorter.add(item?)?;
            if self.info && (i + 1).is_multiple_of(1_000_000) {
                eprintln!(
                    "INFO\tCheckDuplicateMarking\tRead into sorter {} records",
                    i + 1
                );
            }
        }
        // TreeSet compares the first head to itself even when all names
        // are unique. Opening the output must follow that initial comparison.
        sorter.consume_sorted(true, |records| {
            self.checkDuplicateMarkingsInIterator(records)
        })
    }

    fn checkAndTallyRecordDuplicateMarking(&mut self, rec: &SAMRecord) -> NativeResult<bool> {
        let name = rec
            .getReadName()
            .ok_or("java.lang.NullPointerException: missing read name")?;
        if name != self.currentReadName {
            name.clone_into(&mut self.currentReadName);
            self.currentReadDuplicateMarked = rec.getDuplicateReadFlag();
        } else if rec.getDuplicateReadFlag() != self.currentReadDuplicateMarked {
            // Do not update the baseline after a mismatch. A query name
            // can be written repeatedly, even past the warning limit.
            self.numBadRecords = self.numBadRecords.wrapping_add(1);
            if self.warnings && self.numBadRecords <= Self::NUM_WARNINGS {
                eprintln!(
                    "WARNING\tCheckDuplicateMarking\tReads with queryname {name} have different duplicate flags (at {}:{})",
                    rec.getContig().unwrap_or("null"),
                    rec.getStart()
                );
                if self.numBadRecords == Self::NUM_WARNINGS {
                    eprintln!(
                        "WARNING\tCheckDuplicateMarking\tFurther warnings will be suppressed."
                    );
                }
            }
            return Ok(false);
        }
        Ok(true)
    }

    fn checkDuplicateMarkingsInIterator(
        &mut self,
        records: &mut RecordStream<'_>,
    ) -> NativeResult<()> {
        // Opening the writer may fail. PrintWriter does not propagate
        // subsequent IOExceptions from println, flush or close.
        let mut writer = self
            .output
            .map(|name| File::create(name).map(BufWriter::new))
            .transpose()
            .map_err(|e| {
                format!(
                    "picard.PicardException: Error while reading input file {}: {e}",
                    self.input
                )
            })?;
        for record in records {
            let rec = record?;
            if self.mode != Some(Mode::ALL) && rec.isSecondaryOrSupplementary() {
                continue;
            }
            if self.mode == Some(Mode::PRIMARY_MAPPED_ONLY) && rec.getReadUnmappedFlag() {
                continue;
            }
            // Java calls this getter even for an unpaired read. Such a
            // record raises IllegalStateException instead of being skipped.
            if self.mode == Some(Mode::PRIMARY_PROPER_PAIR_ONLY)
                && !rec.getProperPairFlag().map_err(|e| {
                    format!("{}: {}", e.className(), e.getMessageOrNull().unwrap_or(""))
                })?
            {
                continue;
            }
            if !self.checkAndTallyRecordDuplicateMarking(&rec)?
                && let Some(w) = writer.as_mut()
            {
                let _ = writeln!(w, "{}", self.currentReadName);
            }
            self.checked += 1;
            if self.info && self.checked.is_multiple_of(1_000_000) {
                eprintln!(
                    "INFO\tCheckDuplicateMarking\tChecked. {} records",
                    self.checked
                );
            }
        }
        Ok(())
    }
}

// SortingCollection uses only the sign. Distinct ASCII names have the same
// byte and UTF-16 order. An unequal pair of ASCII prefixes decides
// the order before any suffix is reached. Defer ties and ambiguous names so
// pairing, strand, alignment type, HI and comparator errors are preserved.
fn compare_query_names(a: &SAMRecord, b: &SAMRecord) -> Result<i32, SAMRecordError> {
    if let (Some(x), Some(y)) = (a.getReadName(), b.getReadName()) {
        if let (Some(i), Some(j)) = (
            x.as_bytes().first_chunk::<8>(),
            y.as_bytes().first_chunk::<8>(),
        ) && i != j
            && i.is_ascii()
            && j.is_ascii()
        {
            return Ok(u64::from_be_bytes(*i).cmp(&u64::from_be_bytes(*j)) as i32);
        }
        if x.is_ascii() && y.is_ascii() {
            let order = x.cmp(y);
            if order.is_ne() {
                return Ok(order as i32);
            }
        }
    }
    SAMRecordQueryNameComparator::new().compare(a, b)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn check(mode: Option<Mode>) -> CheckDuplicateMarking<'static> {
        CheckDuplicateMarking::new("input.sam", None, mode, AlignmentIo::default(), "ERROR")
    }
    fn rec(name: &str, flags: i32) -> SAMRecord {
        let mut r = SAMRecord::new(None);
        r.setReadName(name);
        r.setFlags(flags);
        r
    }
    #[test]
    fn tally_compares_to_first_record_even_after_warning_limit() {
        let mut c = check(Some(Mode::ALL));
        assert!(c.checkAndTallyRecordDuplicateMarking(&rec("A", 0)).unwrap());
        for _ in 0..102 {
            assert!(
                !c.checkAndTallyRecordDuplicateMarking(&rec("A", 1024))
                    .unwrap()
            );
        }
        assert!(c.checkAndTallyRecordDuplicateMarking(&rec("A", 0)).unwrap());
        assert!(
            c.checkAndTallyRecordDuplicateMarking(&rec("B", 1024))
                .unwrap()
        );
        assert!(!c.checkAndTallyRecordDuplicateMarking(&rec("B", 0)).unwrap());
        assert_eq!(c.numBadRecords, 103);
    }
    #[test]
    fn filtering_precedes_tally_and_unpaired_error() {
        for (mode, expected) in [
            (Some(Mode::ALL), 4),
            (Some(Mode::PRIMARY_ONLY), 2),
            (None, 2),
            (Some(Mode::PRIMARY_MAPPED_ONLY), 1),
            (Some(Mode::PRIMARY_PROPER_PAIR_ONLY), 1),
        ] {
            let mut c = check(mode);
            let rows = [99, 99 + 1024, 256 + 1024, 2048 + 1024, 69 + 1024];
            c.checkDuplicateMarkingsInIterator(&mut rows.into_iter().map(|f| Ok(rec("one", f))))
                .unwrap();
            assert_eq!(c.numBadRecords, expected);
        }
        let mut c = check(Some(Mode::PRIMARY_PROPER_PAIR_ONLY));
        let error = c
            .checkDuplicateMarkingsInIterator(&mut std::iter::once(Ok(rec("x", 0))))
            .unwrap_err();
        assert!(error.to_string().contains("IllegalStateException"));
    }
    #[test]
    fn modes_are_case_sensitive_and_keep_original_help() {
        assert!(Mode::parse("primary_only").is_err());
        assert_eq!(Mode::parse("PRIMARY_ONLY").unwrap(), Mode::PRIMARY_ONLY);
        assert_eq!(
            Mode::PRIMARY_MAPPED_ONLY.getHelpDoc(),
            Mode::PRIMARY_PROPER_PAIR_ONLY.getHelpDoc()
        );
    }

    #[test]
    fn invalid_hi_is_checked_when_the_merge_tree_is_empty() {
        use std::fs;
        let dir = std::env::temp_dir().join(format!("picard-merge-hi-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let input = dir.join("hi.sam");
        let output = dir.join("out.txt");
        for (names, bad, limit, fails, opened) in [
            ("AB", 0, 1, true, false),
            ("AB", 0, 2, false, true),
            ("AB", 1, 1, false, true),
            ("ABCD", 3, 2, true, true),
            ("ACBD", 3, 2, false, true),
        ] {
            let mut text = String::from("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:r\tLN:500\n");
            for (i, name) in names.chars().enumerate() {
                let tag = if i == bad { "\tHI:Z:x" } else { "" };
                text.push_str(&format!(
                    "{name}\t0\tr\t2\t60\t4M\t*\t0\t0\tACGT\tIIII{tag}\n"
                ));
            }
            fs::write(&input, text).unwrap();
            let io = AlignmentIo {
                max_records: Some(limit),
                tmp: Some(dir.clone()),
                ..AlignmentIo::default()
            };
            let mut tool = CheckDuplicateMarking::new(
                input.to_str().unwrap(),
                Some(output.to_str().unwrap()),
                Some(Mode::ALL),
                io,
                "ERROR",
            );
            let result = tool.doWork();
            if fails {
                let err = result.unwrap_err().to_string();
                assert!(err.contains("Value for tag HI is not Number"), "{err}");
            } else {
                assert_eq!(result.unwrap(), 0);
            }
            assert_eq!(output.exists(), opened);
            if opened {
                assert!(fs::read(&output).unwrap().is_empty());
                fs::remove_file(&output).unwrap();
            }
        }
        fs::remove_file(input).unwrap();
        fs::remove_dir(dir).unwrap();
    }

    #[test]
    fn external_sort_keeps_query_name_order_and_comparison_errors() {
        use ruhtsjdk::htsjdk::samtools::{SAMTag, SAMTagValue};
        let base = SAMRecordQueryNameComparator::new();
        let mut reads = vec![SAMRecord::new(None)];
        for name in [
            "",
            "A",
            "a",
            "r10",
            "r2",
            "00000000",
            "00000001",
            "00000000A",
            "00000000B",
            "00000000\u{e000}",
            "00000000\u{10000}",
            "é",
            "🚀",
            "\u{e000}",
        ] {
            reads.push(rec(name, 0));
        }
        for flags in [65, 129, 0, 16, 256, 2048, 1024] {
            reads.push(rec("same", flags));
        }
        for idx in [1, 2] {
            let mut r = rec("same", 0);
            r.setAttribute(SAMTag::HI, SAMTagValue::from(idx)).unwrap();
            reads.push(r);
        }
        let mut bad = rec("same", 0);
        bad.setAttribute(SAMTag::HI, SAMTagValue::from("bad"))
            .unwrap();
        reads.push(bad);
        for a in &reads {
            for b in &reads {
                let project =
                    |v: Result<i32, SAMRecordError>| v.map(i32::signum).map_err(|e| e.to_string());
                assert_eq!(
                    project(compare_query_names(a, b)),
                    project(base.compare(a, b))
                );
            }
        }
    }
}
