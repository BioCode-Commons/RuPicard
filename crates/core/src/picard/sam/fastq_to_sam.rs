//! Port of `picard/sam/FastqToSam.java` (owner: T04).
//! Preflight restricts both inputs to plain regular files. As in Picard,
//! the probe and conversion passes have distinct FastqReaders.

use std::fs::File;
use std::io::{self, BufReader};
use std::path::Path;
use std::sync::Arc;

use ruhtsjdk::htsjdk::samtools::fastq::{FastqReader, FastqRecord};
use ruhtsjdk::htsjdk::samtools::util::{
    FastqQualityFormat as Quality, FileContext, QualityEncodingDetector as Detector, SequenceUtil,
    SolexaQualityConverter, StringUtil,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMReadGroupRecord, SAMRecord, SAMTag, SAMTagValue, SAMUtils, SortOrder,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};

use crate::helpers::{hts_fastq as fq, hts_records as hts};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;

const CLASS: &str = "picard.sam.FastqToSam";

#[derive(Clone, Copy, Debug, Default)]
pub struct FastqToSam;

type Reader = FastqReader<BufReader<File>>;

fn log<T: Transport>(ch: &mut Channel<T>, level: Level, message: JavaString) -> Result<(), Fault> {
    runtime::log(ch, CLASS, level, None, &[Value::Str(message)])?;
    ch.flush()
}

fn read_error<T: Transport>(ch: &mut Channel<T>, e: io::Error) -> Fault {
    hts::exception(ch, "htsjdk.samtools.SAMException", Some(e.to_string()))
}

fn open<T: Transport>(ch: &mut Channel<T>, path: &str, skip: bool) -> Result<Reader, Fault> {
    let file = File::open(path).map_err(|e| read_error(ch, e))?;
    // Picard passes a null File, including for errors during lookahead.
    FastqReader::withReader(None, BufReader::new(file), skip).map_err(|e| read_error(ch, e))
}

fn input<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<Option<String>, Fault> {
    match hts::field(clp, CLASS, key)? {
        Value::HtsPath { raw, .. } => raw
            .to_string_exact()
            .map(Some)
            .ok_or_else(|| Fault::Internal(format!("invalid path {key}"))),
        Value::Null => Ok(None),
        _ => Err(Fault::Internal(format!("expected HtsPath for {key}"))),
    }
}

struct Conversion {
    path: String,
    mate: Option<String>,
    rg: String,
    min: i32,
    max: i32,
    skip: bool,
    allow_empty: bool,
    quality: Option<Quality>,
}

impl Conversion {
    fn read<T: Transport>(clp: &mut Clp<'_, T>) -> Result<Self, Fault> {
        let quality = match hts::field(clp, CLASS, "QUALITY_FORMAT")? {
            Value::Null => None,
            Value::Enum { name, .. } => {
                Some(Quality::valueOf(&name.to_string()).map_err(Fault::Internal)?)
            }
            _ => return Err(Fault::Internal("invalid QUALITY_FORMAT".into())),
        };
        Ok(Self {
            path: input(clp, "FASTQ")?.ok_or_else(|| Fault::Internal("missing FASTQ".into()))?,
            mate: input(clp, "FASTQ2")?,
            rg: fq::text(clp, CLASS, "READ_GROUP_NAME")?
                .ok_or_else(|| Fault::Internal("missing READ_GROUP_NAME".into()))?,
            min: fq::number(clp, CLASS, "MIN_Q")?.unwrap_or_default(),
            max: fq::number(clp, CLASS, "MAX_Q")?.unwrap_or(SAMUtils::MAX_PHRED_SCORE),
            skip: fq::flag(clp, CLASS, "ALLOW_AND_IGNORE_EMPTY_LINES")?,
            allow_empty: fq::flag(clp, CLASS, "ALLOW_EMPTY_FASTQ")?,
            quality,
        })
    }

    fn header<T: Transport>(&self, clp: &mut Clp<'_, T>) -> Result<SAMFileHeader, Fault> {
        let mut group = SAMReadGroupRecord::new(self.rg.clone());
        group.setSample(fq::text(clp, CLASS, "SAMPLE_NAME")?.as_deref());
        group.setLibrary(fq::text(clp, CLASS, "LIBRARY_NAME")?.as_deref());
        group.setPlatform(fq::text(clp, CLASS, "PLATFORM")?.as_deref());
        group.setPlatformUnit(fq::text(clp, CLASS, "PLATFORM_UNIT")?.as_deref());
        group.setSequencingCenter(fq::text(clp, CLASS, "SEQUENCING_CENTER")?.as_deref());
        group.setPredictedMedianInsertSize(fq::number(clp, CLASS, "PREDICTED_INSERT_SIZE")?);
        group.setDescription(fq::text(clp, CLASS, "DESCRIPTION")?.as_deref());
        group.setPlatformModel(fq::text(clp, CLASS, "PLATFORM_MODEL")?.as_deref());
        group.setProgramGroup(fq::text(clp, CLASS, "PROGRAM_GROUP")?.as_deref());
        let mut header = SAMFileHeader::new();
        header.addReadGroup(group).map_err(Fault::Internal)?;
        let Value::List(comments) = hts::field(clp, CLASS, "COMMENT")? else {
            return Err(Fault::Internal("missing COMMENT list".into()));
        };
        for item in comments {
            let Value::Str(value) = item else {
                return Err(Fault::Internal("invalid COMMENT".into()));
            };
            header.addComment(&value.to_string());
        }
        let Value::Enum { name, .. } = hts::field(clp, CLASS, "SORT_ORDER")? else {
            return Err(Fault::Internal("missing SORT_ORDER".into()));
        };
        header.setSortOrder(SortOrder::valueOf(&name.to_string()).map_err(Fault::Internal)?);
        Ok(header)
    }

    fn detect<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        let mut first = open(ch, &self.path, self.skip)?;
        if !first.hasNext() {
            if !self.allow_empty {
                return Err(picard_exception(
                    ch,
                    &JavaString::of(
                        "Input fastq is empty. Set ALLOW_EMPTY_FASTQ if you still want to write out a file with no reads.",
                    ),
                ));
            }
            return log(
                ch,
                Level::Warning,
                JavaString::of("Input FASTQ is empty, will write out SAM/BAM file with no reads."),
            );
        }
        let mut detector = Detector::new();
        let limit = Detector::DEFAULT_MAX_RECORDS_TO_ITERATE;
        if let Some(path) = &self.mate {
            let mut second = open(ch, path, self.skip)?;
            detector
                .addFastqReaders(limit, &mut [&mut first, &mut second])
                .map_err(|e| read_error(ch, e))?;
            second.close();
        } else {
            detector
                .addFastqReaders(limit, &mut [&mut first])
                .map_err(|e| read_error(ch, e))?;
        }
        first.close();
        let format = detector
            .generateBestGuess(FileContext::FASTQ, self.quality)
            .map_err(|e| read_error(ch, e))?;
        if detector
            .isDeterminationAmbiguous()
            .map_err(|e| read_error(ch, e))?
        {
            log(
                ch,
                Level::Warning,
                JavaString::of(
                    "Making ambiguous determination about fastq's quality encoding; more than one format possible based on observed qualities.",
                ),
            )?;
        }
        log(
            ch,
            Level::Info,
            JavaString::of(&format!("Auto-detected quality format as: {format}.")),
        )?;
        self.quality = Some(format);
        Ok(())
    }

    fn record<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        header: &Arc<SAMFileHeader>,
        name: &str,
        read: &FastqRecord,
        first: bool,
    ) -> Result<SAMRecord, Fault> {
        let mut rec = SAMRecord::new(header.clone());
        rec.setReadName(name);
        rec.setReadString(read.getReadString());
        rec.setReadUnmappedFlag(true);
        rec.setAttribute(SAMTag::RG, SAMTagValue::String(self.rg.clone()))
            .map_err(|e| {
                hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
            })?;
        let mut quals = StringUtil::stringToBytes(read.getBaseQualityString().unwrap_or_default());
        match self.quality {
            Some(Quality::Standard) => SAMUtils::fastqToPhredInPlace(&mut quals)
                .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?,
            Some(Quality::Illumina) => SolexaQualityConverter::getSingleton()
                .convertSolexa_1_3_QualityCharsToPhredBinary(&mut quals),
            // See the bytes ledger, num/solexa:high and num/solexa:top.
            Some(Quality::Solexa) => SolexaQualityConverter::getSingleton()
                .convertSolexaQualityCharsToPhredBinary(&mut quals)
                .map_err(|e| {
                    hts::exception(ch, "java.lang.ArrayIndexOutOfBoundsException", Some(e))
                })?,
            None => return Err(Fault::Internal("missing detected quality format".into())),
        }
        for &q in &quals {
            if !(self.min..=self.max).contains(&i32::from(q)) {
                let msg = runtime::format(
                    ch,
                    "Base quality %d is not in the range %d..%d for read %s",
                    &[
                        Value::Int(i32::from(q)),
                        Value::Int(self.min),
                        Value::Int(self.max),
                        Value::Str(JavaString::of(read.getReadName().unwrap_or_default())),
                    ],
                )?;
                return Err(picard_exception(ch, &msg));
            }
        }
        rec.setBaseQualities(quals);
        if self.mate.is_some() {
            rec.setReadPairedFlag(true);
            rec.setMateUnmappedFlag(true);
            rec.setFirstOfPairFlag(first);
            rec.setSecondOfPairFlag(!first);
        }
        Ok(rec)
    }
}

fn name<'a, T: Transport>(ch: &mut Channel<T>, read: &'a FastqRecord) -> Result<&'a str, Fault> {
    let raw = read.getReadName().ok_or_else(|| {
        hts::exception(
            ch,
            "java.lang.NullPointerException",
            Some("Cannot invoke \"String.indexOf(String)\" because \"fastqHeader\" is null".into()),
        )
    })?;
    Ok(SequenceUtil::getSamReadNameFromFastqHeader(raw))
}

fn paired_name<T: Transport>(ch: &mut Channel<T>, a: &str, b: &str) -> Result<(), Fault> {
    // SequenceUtil already stripped *every* final /1 or /2. Picard's
    // getReadNameTokens can therefore see only empty or unnumbered names.
    if a.is_empty() || b.is_empty() {
        // error() dereferences the null file label. Observed on only-number.
        return Err(hts::exception(
            ch,
            "java.lang.NullPointerException",
            Some(
                concat!(
                    "Cannot invoke \"java.io.File.getAbsolutePath()\" because the return value of ",
                    "\"htsjdk.samtools.fastq.FastqReader.getFile()\" is null"
                )
                .into(),
            ),
        ));
    }
    if a != b {
        return Err(picard_exception(
            ch,
            &JavaString::of(&format!(
                "In paired mode, read name 1 ({a}) does not match read name 2 ({b})"
            )),
        ));
    }
    Ok(())
}

impl<T: Transport> Program<T> for FastqToSam {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let msg = if fq::number(clp, CLASS, "MIN_Q")?.is_some_and(|n| n < 0) {
            "MIN_Q must be >= 0"
        } else if fq::number(clp, CLASS, "MAX_Q")?.is_some_and(|n| n > SAMUtils::MAX_PHRED_SCORE) {
            "MAX_Q must be <= 93"
        } else {
            return Ok(None);
        };
        Ok(Some(vec![Some(JavaString::of(msg))]))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let mut convert = Conversion::read(clp)?;
        let output = hts::file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &JavaString::of(&output))?;
        let header = Arc::new(convert.header(clp)?);
        let tmp = clp.tmp_dir.last().map(ToString::to_string);
        let ch = &mut *clp.ch;
        let mut writer = hts::configured_writer(
            ch,
            header.clone(),
            &output,
            &opts,
            false,
            true,
            tmp.as_deref().map(Path::new),
        )?;
        let result = (|| {
            convert.detect(ch)?;
            let mut left = open(ch, &convert.path, convert.skip)?;
            let mut right = convert
                .mate
                .as_deref()
                .map(|path| open(ch, path, convert.skip))
                .transpose()?;
            let mut progress = hts::Progress::new(ch)?;
            let mut count = 0i32;
            writer.pipeline(ch, &output, &opts, |ch, writer| {
                while left.hasNext() && right.as_ref().is_none_or(Reader::hasNext) {
                    let a = left.nextRecord().map_err(|e| read_error(ch, e))?;
                    let b = right
                        .as_mut()
                        .map(Reader::nextRecord)
                        .transpose()
                        .map_err(|e| read_error(ch, e))?;
                    let base = name(ch, &a)?;
                    if let Some(mate) = &b {
                        let other = name(ch, mate)?;
                        paired_name(ch, base, other)?;
                    }
                    for (idx, read) in std::iter::once(&a).chain(b.as_ref()).enumerate() {
                        let rec = convert.record(ch, &header, base, read, idx == 0)?;
                        progress.add(ch, CLASS, writer, &output, rec)?;
                    }
                    count = count.wrapping_add(1);
                }
                if left.hasNext() || right.as_ref().is_some_and(Reader::hasNext) {
                    return Err(picard_exception(
                        ch,
                        &JavaString::of("Input paired fastq files must be the same length"),
                    ));
                }
                Ok(())
            })?;
            let msg = runtime::format(ch, "Processed %d fastq reads", &[Value::Int(count)])?;
            log(ch, Level::Info, msg)?;
            left.close();
            if let Some(mate) = &mut right {
                mate.close();
            }
            writer.close(ch, &output)
        })();
        if let Err(e) = result {
            writer.abandon(ch)?;
            return Err(e);
        }
        Ok(0)
    }
}
