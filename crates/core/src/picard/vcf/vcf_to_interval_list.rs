//! Port of picard/vcf/VcfToIntervalList.java (owner: T05).

use super::vcf_format_converter::{CopyInput, check_compressed_header};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader, SAMTextHeaderCodec,
        util::{IOUtil, Interval, IntervalMergerIterator, Locatable},
    },
    variant::vcf::{VCFFileReader, VCFSiteReader, VCFSiteRecord},
};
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
        let concatenate_ids = match variant_id_method {
            "CONCAT_ALL" => true,
            "USE_FIRST" => false,
            other => return Err(format!("Invalid VARIANT_ID_METHOD: {other}").into()),
        };
        check_files(&[input], Some(output))?;
        let path = std::path::Path::new(input);
        let mut reader = if VCFFileReader::isBCF(path) {
            CopyInput::open(path, false, false)?
        } else {
            let reader = VCFFileReader::openProjectedSites(path, false)?;
            check_compressed_header(path)?;
            CopyInput::Text(reader)
        };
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

// CopyInput only provides a text projection after the codec validates the
// locus and a supported set of annotations. Let the original typed path
// interpret END, noncanonical alleles and records requiring eager validation.
fn site_intervals(
    reader: &mut VCFSiteReader,
    include_filtered: bool,
) -> io::Result<impl Iterator<Item = io::Result<Interval>> + '_> {
    let mut count = 0_i32;
    let mut make = move |contig: &str, start, end, id: &str| {
        let generated;
        let name = if id == "." {
            count = count.wrapping_add(1);
            generated = format!("interval-{count}");
            &generated
        } else {
            id
        };
        Interval::withStrandAndName(contig, start, end, false, Some(name))
    };
    Ok(reader.iterator()?.filter_map(move |item| {
        let vc = match item {
            Err(e) => return Some(Err(e)),
            Ok(VCFSiteRecord::Parsed(vc)) => vc,
            Ok(VCFSiteRecord::Plain(site)) => {
                let mut columns = site.text().splitn(9, '\t');
                let id = columns.nth(2);
                let filter = columns.nth(3);
                if let (Some(contig), Some(id), Some(filter), Some(info)) =
                    (site.getContig(), id, filter, columns.next())
                {
                    if !include_filtered && !matches!(filter, "." | "PASS") {
                        return None;
                    }
                    if !info
                        .split(';')
                        .any(|entry| entry == "END" || entry.starts_with("END="))
                    {
                        return Some(Ok(make(contig, site.getStart(), site.getEnd(), id)));
                    }
                }
                match site.materialize() {
                    Ok(vc) => Box::new(vc),
                    Err(e) => return Some(Err(e)),
                }
            }
        };
        if !include_filtered && vc.isFiltered() {
            return None;
        }
        let end = match vc.getAttributeAsInt("END", vc.getEnd()) {
            Ok(end) => end,
            Err(error) => return Some(Err(io::Error::other(error))),
        };
        Some(Ok(make(vc.getContig(), vc.getStart(), end, vc.getID())))
    }))
}

fn convert(
    reader: &mut CopyInput,
    input: &str,
    output: &str,
    include_filtered: bool,
    concatenate_ids: bool,
) -> NativeResult<()> {
    // Creating the cursor reads the first record before the output opens.
    let header = reader.header().clone();
    let intervals: Box<dyn Iterator<Item = io::Result<Interval>> + '_> = match reader {
        CopyInput::Parsed(source) => Box::new(source.toIntervals(include_filtered)?),
        CopyInput::Text(source) => Box::new(site_intervals(source, include_filtered)?),
    };
    let Some(dictionary) = header.getSequenceDictionary()? else {
        // SAMTextHeaderCodec dereferences the null dictionary after opening
        // the file, before flushing @HD. A failed constructor never closes
        // the gzip stream, leaving just the header written by GZIPOutputStream.
        let mut file = fs::File::create(output)?;
        if IOUtil::hasGzipFileExtension(output) {
            file.write_all(&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff])?;
        }
        return Err("java.lang.NullPointerException: Missing sequence dictionary".into());
    };
    // IntervalListWriter in the pinned library fixes gzip at level 5. Use
    // its header codec and IOUtil so Picard's configured level is honored.
    let header = SAMFileHeader::withSequenceDictionary(dictionary);
    let mut writer = IOUtil::openFileForBufferedWriting(output)?;
    SAMTextHeaderCodec::new().encode(&mut writer, &header)?;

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
            Err(format!(
                "picard.PicardException: Trouble writing IntervalList. Renamed <OUTPUT> to <OUTPUT>.incomplete to avoid misuse. {error}"
            ).into())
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
            Failure::Read("java.lang.NullPointerException: Missing contig".into())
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
