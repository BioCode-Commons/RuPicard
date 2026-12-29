//! Port of picard/vcf/VcfToIntervalList.java (owner: T05).

use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader, SAMTextHeaderCodec,
        util::{IOUtil, Interval, IntervalMergerIterator},
    },
    variant::vcf::{VCFFileReader, VCFReader},
};
use rupicard_jdk::java::io::streams::GZIP_HEADER;
use std::{
    cell::Cell,
    fs,
    io::{self, Write},
};

#[derive(Default)]
pub struct VcfToIntervalList;

#[allow(non_snake_case)]
impl VcfToIntervalList {
    pub const INCLUDE_FILTERED_SHORT_NAME: &'static str = "IF";

    pub fn doWork(
        input: &str,
        output: &str,
        include_filtered: bool,
        variant_id_method: &str,
    ) -> NativeResult<i32> {
        let concatenate_ids = variant_id_method == "CONCAT_ALL";
        check_files(&[input], Some(output))?;
        let mut reader = super::vcf_format_converter::open_variant_reader(input, false)?;
        let result = convert(
            &mut reader,
            input,
            output,
            include_filtered,
            concatenate_ids,
        );
        let closed = reader.close();
        result?;
        closed?;
        Ok(0)
    }
}

fn convert(
    reader: &mut VCFFileReader,
    input: &str,
    output: &str,
    include_filtered: bool,
    concatenate_ids: bool,
) -> NativeResult<()> {
    // Creating the cursor reads the first record before the output opens.
    let header = reader.getFileHeader().clone();
    let intervals = reader.toIntervals(include_filtered)?;
    let Some(dictionary) = header.getSequenceDictionary()? else {
        // SAMTextHeaderCodec dereferences the null dictionary after opening
        // the file, before flushing @HD. A failed constructor never closes
        // the gzip stream, leaving just the header written by GZIPOutputStream.
        let mut file = fs::File::create(output)?;
        if IOUtil::hasGzipFileExtension(output) {
            file.write_all(&GZIP_HEADER)?;
        }
        return Err(exceptions::error(
            "java.lang.NullPointerException",
            r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.getSequences()" because the return value of "htsjdk.samtools.SAMFileHeader.getSequenceDictionary()" is null"#,
        )
        .into());
    };
    // IntervalListWriter in the pinned library fixes gzip at level 5. Use
    // its header codec and IOUtil so Picard's configured level is honored.
    let header = SAMFileHeader::withSequenceDictionary(dictionary);
    let mut writer = IOUtil::openFileForBufferedWriting(output)?;
    SAMTextHeaderCodec::new()
        .encode(&mut writer, &header)
        .map_err(exceptions::runtime_io)?;

    let result = write_merged(intervals, concatenate_ids, &mut writer);
    let closed = writer.flush().and_then(|()| writer.get_mut().close());
    drop(writer);
    // Resource closure never replaces the original failure. Only IOExceptions
    // from writing rows or closing the writer trigger Picard's rename.
    match result.and(closed.map_err(Failure::Write)) {
        Ok(()) => Ok(()),
        Err(Failure::Read(error)) => Err(error),
        Err(Failure::Write(error)) => {
            quarantine_output(input, output);
            let text = "Trouble writing IntervalList. Renamed <OUTPUT> to <OUTPUT>.incomplete to avoid misuse.";
            Err(exceptions::caused(exceptions::picard_error(text), error).into())
        }
    }
}

enum Failure {
    Read(Box<dyn std::error::Error>),
    Write(io::Error),
}

fn write_merged(
    intervals: impl Iterator<Item = io::Result<Interval>>,
    concatenate_ids: bool,
    writer: &mut impl Write,
) -> Result<(), Failure> {
    // The merger accepts infallible input. A failed lookahead must not
    // emit the accumulated group as if the source had reached EOF.
    let failure = Cell::new(None);
    let rows = intervals.map_while(|row| match row {
        Ok(interval) => Some(interval),
        Err(error) => {
            failure.set(Some(error));
            None
        }
    });
    let mut merged = IntervalMergerIterator::new(rows, true, false, concatenate_ids);
    loop {
        let next = merged.next();
        if let Some(error) = failure.take() {
            return Err(Failure::Read(error.into()));
        }
        let Some(interval) = next else { return Ok(()) };
        let interval = interval.map_err(|e| Failure::Read(e.into()))?;
        let contig = interval.getContig().ok_or_else(|| {
            Failure::Read(
                exceptions::error("java.lang.NullPointerException", "Missing contig").into(),
            )
        })?;
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}",
            contig,
            interval.getStart(),
            interval.getEnd(),
            interval.getStrand().encode(),
            interval.getName().unwrap_or(".")
        )
        .map_err(Failure::Write)?;
    }
}

fn quarantine_output(input: &str, output: &str) {
    // Never rename devices or replace the input through an alias.
    if !fs::symlink_metadata(output).is_ok_and(|meta| meta.is_file() || meta.is_symlink()) {
        return;
    }
    let incomplete = format!("{output}.incomplete");
    if check_files(&[input], Some(&incomplete)).is_err() || fs::rename(output, &incomplete).is_err()
    {
        let _ = fs::remove_file(output);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::uncaught::describe;

    #[test]
    #[cfg(target_os = "linux")]
    fn a_failed_write_has_its_cause() {
        let input = std::env::temp_dir().join(format!("full-{}.vcf", std::process::id()));
        let head = "##fileformat=VCFv4.2\n##contig=<ID=1,length=9999999>\n\
                    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let rows = (1..20_000).map(|i| format!("1\t{}\tid{i}\tA\tC\t.\t.\t.\n", i * 10));
        std::fs::write(&input, head.to_owned() + &String::from_iter(rows)).unwrap();
        let done =
            VcfToIntervalList::doWork(input.to_str().unwrap(), "/dev/full", true, "CONCAT_ALL");
        // The header goes out first.
        assert_eq!(
            describe(&*done.unwrap_err()),
            "htsjdk.samtools.util.RuntimeIOException: java.io.IOException: No space left on device\n\
             Caused by: java.io.IOException: No space left on device"
        );
        std::fs::remove_file(&input).unwrap();
    }
}
