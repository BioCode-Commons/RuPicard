//! Direct FASTQ to unaligned SAM, BAM or CRAM conversion.
#![allow(non_snake_case)]
use crate::{
    helpers::hts_records::AlignmentIo, picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMFileWriter, SAMReadGroupRecord, SAMRecord, SAMTag, SAMTagValue, SAMUtils,
    SortOrder,
    fastq::{FastqExtensions, FastqReader, FastqRecord},
    util::{
        FastqQualityFormat as Quality, FileContext, IOUtil, Iso8601Date, Log,
        QualityEncodingDetector as Detector, SequenceUtil, SolexaQualityConverter, StringUtil,
    },
};
use std::{
    io::{BufReader, Read},
    path::{Path, PathBuf},
    sync::Arc,
};
pub type Reader = FastqReader<BufReader<Box<dyn Read>>>;

pub struct FastqToSam<'a> {
    pub fastq: &'a str,
    pub mate: Option<&'a str>,
    pub output: &'a str,
    pub sequential: bool,
    pub quality: Option<Quality>,
    pub rg: &'a str,
    pub sample: &'a str,
    pub library: Option<&'a str>,
    pub platform: Option<&'a str>,
    pub unit: Option<&'a str>,
    pub center: Option<&'a str>,
    pub insert: Option<i32>,
    pub description: Option<&'a str>,
    pub date: Option<Iso8601Date>,
    pub model: Option<&'a str>,
    pub program: Option<&'a str>,
    pub comments: &'a [String],
    pub order: SortOrder,
    pub min: i32,
    pub max: i32,
    pub skip: bool,
    pub allow_empty: bool,
}
impl FastqToSam<'_> {
    pub fn parse_quality(s: &str) -> NativeResult<Quality> {
        Ok(Quality::valueOf(s)?)
    }
    pub fn parse_order(s: &str) -> NativeResult<SortOrder> {
        Ok(SortOrder::valueOf(s)?)
    }
    pub fn parse_date(s: &str) -> NativeResult<Iso8601Date> {
        Ok(Iso8601Date::new(s)?)
    }
    pub fn determineQualityFormat(
        first: &mut Reader,
        second: Option<&mut Reader>,
        expected: Option<Quality>,
    ) -> NativeResult<Quality> {
        let mut detector = Detector::new();
        let limit = Detector::DEFAULT_MAX_RECORDS_TO_ITERATE;
        if let Some(second) = second {
            detector.addFastqReaders(limit, &mut [first, second])?;
            second.close();
        } else {
            detector.addFastqReaders(limit, &mut [first])?;
        }
        first.close();
        let format = detector.generateBestGuess(FileContext::FASTQ, expected)?;
        let log = Log::getInstance("FastqToSam");
        if detector.isDeterminationAmbiguous()? {
            log.warnLazy(||"Making ambiguous determination about fastq's quality encoding; more than one format possible based on observed qualities.".to_owned());
        }
        log.infoLazy(|| format!("Auto-detected quality format as: {format}."));
        Ok(format)
    }
    pub fn getSequentialFileList(base: &Path) -> NativeResult<Vec<PathBuf>> {
        use FastqExtensions::*;
        let mut result = vec![base.to_owned()];
        let variants = [FASTQ, FASTQ_GZ, FQ, FQ_GZ, BFQ];
        let file = base.to_string_lossy();
        let ext = variants
            .iter()
            .map(|v| v.getExtension())
            .find(|ext| file.ends_with(&format!("_001{ext}")))
            .ok_or_else(|| {
                format!(
                    "Could not parse the FASTQ extension (expected '_001' + '{variants:?}'): {file}"
                )
            })?;
        let absolute = std::env::current_dir()?.join(base);
        let absolute = absolute.to_string_lossy();
        let stem = &absolute[..absolute.len() - 4 - ext.len()];
        for index in 2.. {
            let path = PathBuf::from(format!("{stem}_{index:03}{ext}"));
            if IOUtil::assertFileIsReadable(&path).is_err() {
                break;
            }
            result.push(path);
        }
        Ok(result)
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<bool> {
        if self.min < 0 {
            return Err("MIN_Q must be >= 0".into());
        }
        if self.max > SAMUtils::MAX_PHRED_SCORE {
            return Err(format!("MAX_Q must be <= {}", SAMUtils::MAX_PHRED_SCORE).into());
        }
        // BasicFileAttributes.isOther excludes directories. Their error belongs to the subsequent input check.
        let regular = |p: &str| -> NativeResult<bool> {
            let m = std::fs::metadata(p).map_err(|e| format!("{p}: {e}"))?;
            Ok(m.is_file() || m.is_dir())
        };
        let ordinary = regular(self.fastq)? && self.mate.map(regular).transpose()?.unwrap_or(true);
        if self.quality.is_none() && !ordinary {
            return Err("QUALITY_FORMAT must be specified when either of FASTQ or FASTQ2 is not a regular file".into());
        }
        Ok(ordinary)
    }
    fn fileToFastqReader(&self, path: &Path) -> NativeResult<Reader> {
        Ok(FastqReader::withReader(
            None,
            IOUtil::openFileForBufferedReading(path)?,
            self.skip,
        )?)
    }
    pub fn doWork(&mut self, io: &AlignmentIo) -> NativeResult<i32> {
        let regular = self.customCommandLineValidation()?;
        let path = Path::new(self.fastq);
        let mate = self.mate.map(Path::new);
        IOUtil::assertFileIsReadable(path)?;
        if let Some(p) = mate {
            IOUtil::assertFileIsReadable(p)?;
        }
        IOUtil::assertFileIsWritable(self.output)?;
        // Create the writer before probing the first record. Failures must leave the same partial output as Picard.
        let mut writer = io.writer(self.createSamFileHeader()?, false, self.output)?;
        let mut first = self.fileToFastqReader(path)?;
        if first.hasNext() {
            if regular {
                let mut second = mate.map(|p| self.fileToFastqReader(p)).transpose()?;
                self.quality = Some(Self::determineQualityFormat(
                    &mut first,
                    second.as_mut(),
                    self.quality,
                )?);
            }
        } else if self.allow_empty {
            Log::getInstance("FastqToSam").warnLazy(|| {
                "Input FASTQ is empty, will write out SAM/BAM file with no reads.".to_owned()
            });
        } else {
            return Err("Input fastq is empty. Set ALLOW_EMPTY_FASTQ if you still want to write out a file with no reads.".into());
        }
        let mut left = Vec::new();
        let mut right = Vec::new();
        if self.sequential {
            for p in Self::getSequentialFileList(path)? {
                left.push(self.fileToFastqReader(&p)?);
            }
            if let Some(p) = mate {
                for q in Self::getSequentialFileList(p)? {
                    right.push(self.fileToFastqReader(&q)?);
                }
                if left.len() != right.len() {
                    return Err(format!(
                        "Found {} files for FASTQ and {} files for FASTQ2.",
                        left.len(),
                        right.len()
                    )
                    .into());
                }
            }
        } else {
            left.push(if regular {
                self.fileToFastqReader(path)?
            } else {
                first
            });
            if let Some(p) = mate {
                right.push(self.fileToFastqReader(p)?);
            }
        }
        for (i, l) in left.iter_mut().enumerate() {
            self.makeItSo(l, right.get_mut(i), writer.as_mut())?;
        }
        for reader in left.iter_mut().chain(&mut right) {
            reader.close();
        }
        writer.close()?;
        Ok(0)
    }
    pub fn makeItSo(
        &self,
        a: &mut Reader,
        b: Option<&mut Reader>,
        writer: &mut dyn SAMFileWriter,
    ) -> NativeResult<()> {
        let header = Arc::new(
            writer
                .getFileHeader()
                .ok_or("Missing SAM header")?
                .tryClone()?,
        );
        let n = if let Some(b) = b {
            self.doPaired(a, b, writer, &header)?
        } else {
            self.doUnpaired(a, writer, &header)?
        };
        Log::getInstance("FastqToSam").infoLazy(|| format!("Processed {n} fastq reads"));
        Ok(())
    }
    pub fn createSamFileHeader(&self) -> NativeResult<SAMFileHeader> {
        let mut rg = SAMReadGroupRecord::new(self.rg);
        rg.setSample(Some(self.sample));
        rg.setLibrary(self.library);
        rg.setPlatform(self.platform);
        rg.setPlatformUnit(self.unit);
        rg.setSequencingCenter(self.center);
        rg.setPredictedMedianInsertSize(self.insert);
        rg.setDescription(self.description);
        rg.setRunDate(self.date);
        rg.setPlatformModel(self.model);
        rg.setProgramGroup(self.program);
        let mut header = SAMFileHeader::new();
        header.addReadGroup(rg)?;
        for s in self.comments {
            header.addComment(s);
        }
        header.setSortOrder(self.order);
        Ok(header)
    }
    fn convertQuality(&self, quals: &mut [u8], version: Option<Quality>) -> NativeResult<()> {
        match version{
 Some(Quality::Standard)=>SAMUtils::fastqToPhredInPlace(quals)?,
 Some(Quality::Solexa)=>SolexaQualityConverter::getSingleton().convertSolexaQualityCharsToPhredBinary(quals)?,
 Some(Quality::Illumina)=>SolexaQualityConverter::getSingleton().convertSolexa_1_3_QualityCharsToPhredBinary(quals),
 None=>return Err("java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.util.FastqQualityFormat.ordinal()\" because \"version\" is null".into())}
        Ok(())
    }
    fn record_qualities(&self, read: &FastqRecord) -> NativeResult<Vec<u8>> {
        let raw = read.getBaseQualityString().unwrap_or_default();
        if matches!(self.quality, Some(Quality::Standard))
            && self.min == 0
            && self.max == SAMUtils::MAX_PHRED_SCORE
        {
            // Only bytes 33 through 126 can map into the full Phred range.
            // A control byte wraps above 93. Every non-ASCII UTF-8 byte
            // also fails and takes the original UTF-16 conversion path.
            let scores: Vec<_> = raw.bytes().map(|q| q.wrapping_sub(33)).collect();
            if scores.iter().copied().max().unwrap_or(0) <= SAMUtils::MAX_PHRED_SCORE as u8 {
                return Ok(scores);
            }
        }
        // Decode the entire string before checking the requested range so
        // a later bad character still precedes an earlier range violation.
        let mut quals = StringUtil::stringToBytes(raw);
        self.convertQuality(&mut quals, self.quality)?;
        for &q in &quals {
            if !(self.min..=self.max).contains(&i32::from(q)) {
                return Err(format!(
                    "Base quality {q} is not in the range {}..{} for read {}",
                    self.min,
                    self.max,
                    read.getReadName().unwrap_or("null")
                )
                .into());
            }
        }
        Ok(quals)
    }
    fn createSamRecord(
        &self,
        header: &Arc<SAMFileHeader>,
        name: &str,
        read: &FastqRecord,
        paired: bool,
    ) -> NativeResult<SAMRecord> {
        let mut rec = SAMRecord::new(header.clone());
        rec.setReadName(name);
        rec.setReadString(read.getReadString());
        rec.setReadUnmappedFlag(true);
        rec.setAttribute(SAMTag::RG, SAMTagValue::String(self.rg.to_owned()))?;
        let quals = self.record_qualities(read)?;
        rec.setBaseQualities(quals);
        if paired {
            rec.setReadPairedFlag(true);
            rec.setMateUnmappedFlag(true);
        }
        Ok(rec)
    }

    fn error(&self, reader: &Reader, message: String) -> NativeResult<String> {
        // fileToFastqReader passes a null file label. Preserve the original error path.
        let file = reader.getFile().ok_or(concat!(
            "java.lang.NullPointerException: Cannot invoke ",
            "\"java.io.File.getAbsolutePath()\" because the return value of ",
            "\"htsjdk.samtools.fastq.FastqReader.getFile()\" is null"
        ))?;
        Ok(format!(
            "{message} at line {} in file {}",
            reader.getLineNumber(),
            std::env::current_dir()?.join(file).display()
        ))
    }
    fn getReadNameTokens<'a>(
        &self,
        name: &'a str,
        pair: i32,
        reader: &Reader,
    ) -> NativeResult<(&'a str, Option<&'a str>)> {
        if name.is_empty() {
            return Err(self
                .error(
                    reader,
                    format!("Pair read name {pair} cannot be empty: {name}"),
                )?
                .into());
        }
        Ok(match name.rsplit_once('/') {
            Some((base, num @ ("1" | "2"))) => (base, Some(num)),
            _ => (name, None),
        })
    }
    fn getBaseName<'a>(
        &self,
        name1: &'a str,
        name2: &str,
        reader1: &Reader,
        reader2: &Reader,
    ) -> NativeResult<&'a str> {
        let (base1, num1) = self.getReadNameTokens(name1, 1, reader1)?;
        let (base2, num2) = self.getReadNameTokens(name2, 2, reader2)?;
        if base1 != base2 {
            return Err(format!(
                "In paired mode, read name 1 ({base1}) does not match read name 2 ({base2})"
            )
            .into());
        }
        // Picard reports the mate with a number in the missing-number diagnostic.
        let failure = match (num1, num2) {
            (Some(_), None) => Some((
                reader1,
                format!(
                    "Pair 1 number is missing ({name1}). Both pair numbers must be present or neither."
                ),
            )),
            (None, Some(_)) => Some((
                reader2,
                format!(
                    "Pair 2 number is missing ({name2}). Both pair numbers must be present or neither."
                ),
            )),
            (Some(a), Some(_)) if a != "1" => {
                Some((reader1, format!("Pair 1 number must be 1 ({name1})")))
            }
            (Some(_), Some(b)) if b != "2" => {
                Some((reader2, format!("Pair 2 number must be 2 ({name2})")))
            }
            _ => None,
        };
        if let Some((reader, message)) = failure {
            return Err(self.error(reader, message)?.into());
        }
        Ok(base1)
    }
    fn sam_read_name(read: &FastqRecord) -> NativeResult<&str> {
        let raw=read.getReadName().ok_or("java.lang.NullPointerException: Cannot invoke \"String.indexOf(String)\" because \"fastqHeader\" is null")?;
        Ok(SequenceUtil::getSamReadNameFromFastqHeader(raw))
    }
    fn doUnpaired(
        &self,
        reader: &mut Reader,
        writer: &mut dyn SAMFileWriter,
        header: &Arc<SAMFileHeader>,
    ) -> NativeResult<i32> {
        let mut count = 0_i32;
        while reader.hasNext() {
            let read = reader.nextRecord()?;
            let name = Self::sam_read_name(&read)?;
            let mut rec = self.createSamRecord(header, name, &read, false)?;
            rec.setReadPairedFlag(false);
            writer.addAlignment(rec)?;
            count = count.wrapping_add(1);
        }
        Ok(count)
    }
    fn doPaired(
        &self,
        reader1: &mut Reader,
        reader2: &mut Reader,
        writer: &mut dyn SAMFileWriter,
        header: &Arc<SAMFileHeader>,
    ) -> NativeResult<i32> {
        let mut count = 0_i32;
        while reader1.hasNext() && reader2.hasNext() {
            let read1 = reader1.nextRecord()?;
            let read2 = reader2.nextRecord()?;
            let name1 = Self::sam_read_name(&read1)?;
            let name2 = Self::sam_read_name(&read2)?;
            let base = self.getBaseName(name1, name2, reader1, reader2)?;
            let mut rec1 = self.createSamRecord(header, base, &read1, true)?;
            rec1.setFirstOfPairFlag(true);
            rec1.setSecondOfPairFlag(false);
            writer.addAlignment(rec1)?;
            let mut rec2 = self.createSamRecord(header, base, &read2, true)?;
            rec2.setFirstOfPairFlag(false);
            rec2.setSecondOfPairFlag(true);
            writer.addAlignment(rec2)?;
            count = count.wrapping_add(1);
        }
        if reader1.hasNext() || reader2.hasNext() {
            return Err("Input paired fastq files must be the same length".into());
        }
        Ok(count)
    }
}
