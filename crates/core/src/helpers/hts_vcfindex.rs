//! VariantContextWriterBuilder's file sinks. Index offsets are taken before
//! each formatted row. Only complete BGZF blocks leave Rust before close.
use super::{hts_records::exception, hts_vcf::unmapped, hts_vcf2};
use crate::picard::{cmdline::command_line_program::CommonArguments, picard_exception::throwable};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        util::{BlockCompressedFilePointerUtil as Pointer, BlockCompressedStreamConstants as Bgzf},
    },
    tribble::{
        SimpleFeature,
        index::{
            Index, IndexCreator,
            tabix::{TabixFormat, TabixIndexCreator},
        },
        util::LittleEndianOutputStream,
    },
    variant::{
        variantcontext::writer::{VCFWriter, VariantContextWriter},
        vcf::VCFHeader,
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::{bgzf, bytes, runtime};
use std::{
    fs::File,
    io::{self, BufWriter, Write},
};

const BLOCK: usize = Bgzf::DEFAULT_UNCOMPRESSED_BLOCK_SIZE;
const CLOSE: &str = "Unable to close index for ";
const WRITE: &str = "Unable to write the VCF object to ";

struct Blocks {
    stream: bgzf::Stream,
    pending: Vec<u8>,
    address: i64,
    level: i32,
}

impl Blocks {
    fn open<T: Transport>(ch: &mut Channel<T>, level: i32) -> Result<Self, Fault> {
        Ok(Self {
            stream: bgzf::Stream::open(ch, level)?,
            pending: Vec::with_capacity(BLOCK),
            address: 0,
            level,
        })
    }

    fn drain<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        file: &mut impl Write,
    ) -> Result<(), Fault> {
        if !self.pending.is_empty() {
            let bytes = self.stream.compress(ch, &self.pending)?;
            file.write_all(bytes).map_err(unmapped)?;
            self.address += bytes.len() as i64;
            self.pending.clear();
        }
        Ok(())
    }

    fn write<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        file: &mut impl Write,
        mut raw: &[u8],
    ) -> Result<(), Fault> {
        while !raw.is_empty() {
            let n = (BLOCK - self.pending.len()).min(raw.len());
            self.pending.extend_from_slice(&raw[..n]);
            raw = &raw[n..];
            if self.pending.len() == BLOCK {
                self.drain(ch, file)?;
            }
        }
        Ok(())
    }

    fn position(&self) -> Result<i64, Fault> {
        Pointer::makeFilePointer(self.address, self.pending.len() as i32).map_err(unmapped)
    }

    // The terminator is not included in BlockCompressedOutputStream.getPosition().
    fn close<T: Transport>(
        mut self,
        ch: &mut Channel<T>,
        file: &mut impl Write,
    ) -> Result<i64, Fault> {
        let result = self.drain(ch, file).and_then(|()| self.position());
        self.stream.close(ch)?;
        let position = result?;
        file.write_all(&Bgzf::EMPTY_GZIP_BLOCK).map_err(unmapped)?;
        Ok(position)
    }
}

pub(crate) struct Output<'a> {
    path: &'a JavaString,
    pub(super) file: BufWriter<File>,
    blocks: Option<Blocks>,
    tabix: Option<Box<TabixIndexCreator<'static>>>,
    tribble: Option<Box<Tribble>>,
}

pub(crate) fn output(path: &JavaString) -> Result<Output<'_>, Fault> {
    let file = File::create(path.to_string_lossy()).map_err(unmapped)?;
    Ok(Output {
        path,
        file: BufWriter::with_capacity(128 * 1024, file),
        blocks: None,
        tabix: None,
        tribble: None,
    })
}

pub(crate) fn writer<'a, T: Transport>(
    ch: &mut Channel<T>,
    path: &'a JavaString,
    opts: &CommonArguments,
    dict: Option<SAMSequenceDictionary>,
) -> Result<Output<'a>, Fault> {
    let mut out = hts_vcf2::output(ch, path)?;
    if path.to_string_lossy().ends_with(".vcf.gz") {
        out.blocks = Some(Blocks::open(ch, opts.compression_level)?);
        if opts.create_index {
            out.tabix = Some(Box::new(TabixIndexCreator::withOwnedDictionary(
                dict,
                TabixFormat::VCF,
            )));
        }
    } else if opts.create_index {
        let dict = dict.ok_or_else(|| {
            exception(
                ch,
                "java.lang.IllegalArgumentException",
                Some(
                    "A reference dictionary is required for creating Tribble indices on the fly"
                        .into(),
                ),
            )
        })?;
        out.tribble = Some(Box::new(Tribble::new(path, dict)));
    }
    Ok(out)
}

impl Output<'_> {
    pub(crate) fn header<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        header: &VCFHeader,
    ) -> Result<(), Fault> {
        let mut buf = Vec::new();
        {
            let mut writer = VCFWriter::new(None, &mut buf, None, false, false, true, false)
                .map_err(unmapped)?;
            writer.writeHeader(header).map_err(unmapped)?;
        }
        self.write(ch, &buf)
    }

    fn write<T: Transport>(&mut self, ch: &mut Channel<T>, bytes: &[u8]) -> Result<(), Fault> {
        if let Some(blocks) = &mut self.blocks {
            blocks.write(ch, &mut self.file, bytes)
        } else {
            if let Some(t) = &mut self.tribble {
                t.position += bytes.len() as i64;
            }
            self.file
                .write_all(bytes)
                .map_err(|e| output_error(ch, self.path, WRITE, e))
        }
    }

    pub(super) fn record<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        feature: &SimpleFeature,
        bytes: &[u8],
    ) -> Result<(), Fault> {
        self.index(ch, feature)?;
        self.write(ch, bytes)
    }

    pub(super) fn index<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        feature: &SimpleFeature,
    ) -> Result<(), Fault> {
        if let (Some(creator), Some(blocks)) = (&mut self.tabix, &self.blocks) {
            creator
                .addFeature(feature, blocks.position()?)
                .map_err(|e| {
                    let text = e.to_string();
                    if text.starts_with("Features added out of order:") {
                        exception(ch, "java.lang.IllegalArgumentException", Some(text))
                    } else if text.starts_with(
                        "Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()",
                    ) {
                        exception(ch, "java.lang.NullPointerException", Some(text))
                    } else {
                        unmapped(e)
                    }
                })?;
        }
        if let Some(t) = &mut self.tribble {
            t.add(feature)?;
        }
        Ok(())
    }

    pub(crate) fn finish<T: Transport>(
        mut self,
        ch: &mut Channel<T>,
        result: Result<(), Fault>,
    ) -> Result<(), Fault> {
        // An exception before Picard calls close leaves the buffered tail unwritten.
        if let Err(error) = result {
            let _ = self.file.into_parts();
            if let Some(blocks) = self.blocks {
                blocks.stream.release(ch)?;
            }
            return Err(error);
        }
        let level = self.blocks.as_ref().map(|b| b.level);
        let position = self.blocks.map(|b| b.close(ch, &mut self.file)).transpose();
        let flush = position.and_then(|p| {
            self.file
                .flush()
                .map(|()| p)
                .map_err(|e| output_error(ch, self.path, CLOSE, e))
        });
        drop(self.file.into_parts());
        if let (Some(mut creator), Some(end), Some(level)) = (self.tabix, flush?, level) {
            let index = creator.finalizeIndex(end).map_err(unmapped)?;
            let mut raw = Vec::new();
            index
                .write(&mut LittleEndianOutputStream::new(&mut raw))
                .map_err(unmapped)?;
            let mut file = index_file(ch, self.path, ".tbi")?;
            let mut blocks = Blocks::open(ch, level)?;
            blocks.write(ch, &mut file, &raw)?;
            blocks.close(ch, &mut file)?;
        } else if let Some(t) = self.tribble {
            t.finish(ch, self.path)?;
        }
        Ok(())
    }
}

fn index_file<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    suffix: &str,
) -> Result<File, Fault> {
    let name = format!(
        "{}{suffix}",
        runtime::file_absolute_path(ch, path)?.to_string_lossy()
    );
    File::create(&name).map_err(|e| {
        match bytes::write_text(
            ch,
            bytes::Write::BufferedWriter,
            &JavaString::of(&name),
            &[],
        ) {
            Err(f) => with_cause(ch, path, CLOSE, f),
            Ok(()) => unmapped(e),
        }
    })
}
fn output_error<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    prefix: &str,
    error: io::Error,
) -> Fault {
    if error.kind() != io::ErrorKind::FileTooLarge {
        return unmapped(error);
    }
    let cause = throwable(
        ch,
        "java.io.IOException",
        Some(&JavaString::of("File too large")),
        None,
    );
    with_cause(ch, path, prefix, cause)
}

fn with_cause<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    prefix: &str,
    cause: Fault,
) -> Fault {
    let uri = match runtime::hts_path_uri_string(ch, path) {
        Ok(Some(s)) => s,
        Ok(None) => return Fault::Internal("missing output URI".into()),
        Err(f) => return f,
    };
    let mut message = JavaString::of(prefix);
    message.0.extend(uri.0);
    match cause {
        Fault::Thrown(t) => throwable(
            ch,
            "htsjdk.samtools.util.RuntimeIOException",
            Some(&message),
            Some(&t),
        ),
        other => other,
    }
}

use ruhtsjdk::htsjdk::{
    samtools::util::Locatable,
    tribble::{
        index::{DynamicIndexCreator, IndexBalanceApproach, LoadedIndex, MutableIndex},
        util::RunningStat,
    },
};
use rupicard_boundary::value::Value;

// Preflight has excluded equal scores. Keep the library's builders,
// optimization, size, timestamp and serialization. Ask the JVM for all
// statistics text (DynamicIndexCreator pushes the running maximum span).
struct Tribble {
    creator: DynamicIndexCreator,
    dictionary: SAMSequenceDictionary,
    position: i64,
    stats: RunningStat,
    longest: i32,
}
impl Tribble {
    fn new(path: &JavaString, dictionary: SAMSequenceDictionary) -> Self {
        Self {
            creator: DynamicIndexCreator::new(
                path.to_string_lossy(),
                IndexBalanceApproach::FOR_SEEK_TIME,
            ),
            dictionary,
            position: 0,
            stats: RunningStat::new(),
            longest: 0,
        }
    }
    fn add(&mut self, feature: &SimpleFeature) -> Result<(), Fault> {
        self.longest = self.longest.max(feature.getEnd() - feature.getStart() + 1);
        self.stats.push(f64::from(self.longest));
        self.creator
            .addFeature(feature, self.position)
            .map_err(unmapped)
    }
    fn finish<T: Transport>(mut self, ch: &mut Channel<T>, path: &JavaString) -> Result<(), Fault> {
        self.creator.setIndexSequenceDictionary(&self.dictionary);
        let mut index = self
            .creator
            .finalizeIndex(self.position)
            .map_err(unmapped)?;
        let text = runtime::format(
            ch,
            "%s\t%s\t%s\t%s",
            &[
                Value::Double(self.stats.mean().to_bits()),
                Value::Double(self.stats.standardDeviation().to_bits()),
                Value::Double(self.stats.variance().to_bits()),
                Value::Long(self.stats.numDataValues()),
            ],
        )?
        .to_string_lossy();
        let fields = [
            "FEATURE_LENGTH_MEAN",
            "FEATURE_LENGTH_STD_DEV",
            "MEAN_FEATURE_VARIANCE",
            "FEATURE_COUNT",
        ]
        .into_iter()
        .zip(text.split('\t'));
        match &mut index {
            LoadedIndex::Linear(i) => i.addProperties(fields),
            LoadedIndex::IntervalTree(i) => i.addProperties(fields),
            LoadedIndex::Tabix(_) => {
                return Err(Fault::Internal("unexpected Tabix for plain VCF".into()));
            }
        }
        let file = index_file(ch, path, ".idx")?;
        let mut stream = LittleEndianOutputStream::new(BufWriter::new(file));
        index
            .write(&mut stream)
            .and_then(|()| stream.close())
            .map_err(|e| output_error(ch, path, CLOSE, e))
    }
}

// Input admission runs in the launcher, before the JVM or any output.
// Require an unbroken sequence of BGZF members with one final terminator.
// The ordinary VCF reader alone would also accept some plain gzip streams,
// stop at a premature terminator or skip CRC verification.
use ruhtsjdk::htsjdk::{
    samtools::util::{GzipCodec, zip::LibdeflateInflater},
    tribble::readers::{LineIteratorImpl, SynchronousLineReader},
    variant::{variantcontext::VariantContext, vcf::VCFCodec},
};
use std::io::{BufRead, BufReader, Read};

struct CheckedBgzf {
    file: BufReader<File>,
    gunzip: GzipCodec,
    prefix: LibdeflateInflater,
    member: Vec<u8>,
    decoded: Vec<u8>,
    offset: usize,
    done: bool,
}

impl CheckedBgzf {
    fn new(file: File) -> Self {
        let mut gunzip = GzipCodec::new();
        gunzip.setCheckCrcs(true);
        Self {
            file: BufReader::new(file),
            gunzip,
            prefix: LibdeflateInflater::new(true),
            member: vec![0; Bgzf::MAX_COMPRESSED_BLOCK_SIZE],
            decoded: vec![],
            offset: 0,
            done: false,
        }
    }

    fn next_block(&mut self) -> io::Result<()> {
        let h = Bgzf::BLOCK_HEADER_LENGTH;
        self.file.read_exact(&mut self.member[..h])?;
        let size = 1 + usize::from(u16::from_le_bytes([self.member[16], self.member[17]]));
        if self.member[..4] != Bgzf::GZIP_BLOCK_PREAMBLE[..4]
            || self.member[10..16] != Bgzf::GZIP_BLOCK_PREAMBLE[10..16]
            || size < 28
        {
            return Err(io::Error::other("not a BGZF member"));
        }
        self.file.read_exact(&mut self.member[h..size])?;
        let block = &self.member[..size];
        if block == Bgzf::EMPTY_GZIP_BLOCK {
            if !self.file.fill_buf()?.is_empty() {
                return Err(io::Error::other("trailing bytes after BGZF terminator"));
            }
            self.done = true;
            return Ok(());
        }
        // BlockGunzipper can report ISIZE even after a short inflate.
        // GzipCodec checks the actual length and CRC. Its decoder accepts
        // a prefix, so also reject a payload complete one byte early.
        let n = u32::from_le_bytes(block[size - 4..].try_into().unwrap()) as usize;
        if !(1..=65536).contains(&n) {
            return Err(io::Error::other("invalid uncompressed BGZF size"));
        }
        self.decoded.resize(n, 0);
        if self
            .prefix
            .inflate(
                &block[h..size - Bgzf::BLOCK_FOOTER_LENGTH - 1],
                &mut self.decoded,
            )
            .is_ok()
        {
            return Err(io::Error::other("trailing bytes inside BGZF member"));
        }
        self.gunzip.decompressInto(block, &mut self.decoded)?;
        self.offset = 0;
        Ok(())
    }
}

impl Read for CheckedBgzf {
    fn read(&mut self, mut dst: &mut [u8]) -> io::Result<usize> {
        if self.offset == self.decoded.len() && !self.done {
            self.next_block()?;
        }
        let n = dst.write(&self.decoded[self.offset..])?;
        self.offset += n;
        Ok(n)
    }
}

#[derive(Default)]
struct Score {
    count: i64,
    bases: i64,
    last: i32,
    max: i32,
    longest: i32,
    sum: i64,
    contig: Option<String>,
    multiple: bool,
}

impl Score {
    fn add(&mut self, vc: &VariantContext) -> Result<(), String> {
        let start = vc.getStart();
        if !(1..=2_147_482_000).contains(&start) || vc.getEnd() < start {
            return Err("unsupported Tribble coordinates".into());
        }
        self.multiple |=
            self.contig.get_or_insert_with(|| vc.getContig().to_owned()) != vc.getContig();
        self.count += 1;
        self.bases = self
            .bases
            .checked_add(i64::from(if start >= self.last {
                start - self.last
            } else {
                start
            }))
            .ok_or("Tribble coordinate sum overflow")?;
        self.last = start;
        self.max = self.max.max(start);
        self.longest = self.longest.max(vc.getEnd() - start + 1);
        self.sum = self
            .sum
            .checked_add(i64::from(start))
            .ok_or("Tribble start sum overflow")?;
        Ok(())
    }

    // DynamicIndexCreator.java:145-154,197-205. For any permutation
    // max(start) <= basesSeen <= sum(start). Find the first integer
    // in that interval with score <= 75. The positive binary64
    // operations are monotone, including plateaus from rounding.
    fn check(&self, sorted: bool, reordered: bool) -> Result<(), String> {
        if self.count == 0 {
            return Ok(());
        }
        let score = |bases: i64| {
            2000.0 * (self.count as f64 / bases as f64) * (self.longest as f64 / 2000.0).ceil()
        };
        let mut bases = self.bases;
        if sorted || reordered {
            bases = i64::from(self.max);
            // Sorting one contig telescopes exactly to its maximum.
            let mut upper = if sorted && !self.multiple {
                bases
            } else {
                self.sum
            };
            while bases < upper {
                let mid = bases + (upper - bases) / 2;
                if score(mid) > 75.0 {
                    bases = mid + 1;
                } else {
                    upper = mid;
                }
            }
        }
        if score(bases) == 75.0 {
            return Err("cannot exclude a Tribble index score tie".into());
        }
        Ok(())
    }
}

/// Check all input members before a native route can start. The launcher
/// supplies descriptors opened through its existing regular-file checks.
pub fn preflight<'a>(
    tool: &str,
    args: impl Iterator<Item = (&'a str, &'a str)>,
    open: impl Fn(&str) -> Result<File, String>,
) -> Result<(), String> {
    if !matches!(
        tool,
        "SortVcf"
            | "MergeVcfs"
            | "GatherVcfs"
            | "SplitVcfs"
            | "MakeSitesOnlyVcf"
            | "VcfFormatConverter"
            | "FilterVcf"
    ) {
        return Ok(());
    }
    let args: Vec<_> = args.collect();
    let plain = |field: &str| {
        !args.contains(&("CREATE_INDEX", "false"))
            && args.iter().any(|&(k, v)| k == field && v.ends_with(".vcf"))
    };
    let outputs = if tool == "SplitVcfs" {
        [plain("SNP_OUTPUT"), plain("INDEL_OUTPUT")]
    } else {
        [plain("OUTPUT"), false]
    };
    let mut scores = [Score::default(), Score::default()];
    let err = |e: io::Error| format!("VCF preflight: {e}");
    for &(_, path) in args.iter().filter(|(k, _)| *k == "INPUT") {
        let file = open(path)?;
        let gz = path.ends_with(".vcf.gz");
        let mut input: Box<dyn Read> = if gz {
            Box::new(CheckedBgzf::new(file))
        } else {
            Box::new(file)
        };
        const MAGIC: &[u8] = b"##fileformat=VCFv4.";
        let mut prefix = [0; MAGIC.len()];
        input.read_exact(&mut prefix).map_err(err)?;
        if prefix != MAGIC {
            return Err("expected a VCF header matching the file name".into());
        }
        if !gz && !outputs.contains(&true) {
            continue;
        }
        let mut lines =
            LineIteratorImpl::new(SynchronousLineReader::new(prefix.as_slice().chain(input)));
        let mut codec = VCFCodec::new();
        codec
            .readActualHeader(&mut lines)
            .map_err(|_| "unsupported VCF header")?;
        while lines.hasNext().map_err(err)? {
            let line = lines.nextLine().map_err(err)?;
            let vc = codec
                .decode(&line)
                .map_err(|_| "unsupported VCF record")?
                .ok_or("unexpected header inside VCF")?;
            let which = if tool != "SplitVcfs" {
                0
            } else if vc.isIndel() {
                1
            } else if vc.isSNP() {
                0
            } else {
                continue;
            };
            if outputs[which] {
                scores[which].add(&vc)?;
                // FilterVcf alone closes in finally, possibly on a prefix.
                if tool == "FilterVcf" {
                    scores[which].check(false, false)?;
                }
            }
        }
    }
    for score in scores {
        score.check(
            matches!(tool, "SortVcf" | "MergeVcfs"),
            tool == "GatherVcfs" && args.contains(&("REORDER_INPUT_BY_FIRST_VARIANT", "true")),
        )?;
    }
    Ok(())
}

/// GatherVcfs only. The first input keeps its header. In subsequent
/// inputs only the member containing the first data byte is recompressed.
/// Preflight checked every member, including the single final terminator.
pub(crate) fn copy_blocks<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    out: &mut File,
    first: bool,
    level: i32,
) -> Result<(), Fault> {
    use std::io::Seek;
    let file = File::open(path.to_string_lossy()).map_err(unmapped)?;
    let end = file
        .metadata()
        .map_err(unmapped)?
        .len()
        .saturating_sub(Bgzf::EMPTY_GZIP_BLOCK.len() as u64);
    let mut blocks = CheckedBgzf::new(file);
    if !first {
        let mut line_start = true;
        loop {
            blocks.next_block().map_err(unmapped)?;
            if blocks.done {
                return Ok(());
            }
            let first_data = blocks.decoded.iter().position(|&b| {
                let newline = matches!(b, b'\r' | b'\n');
                let data = line_start && !newline && b != b'#';
                line_start = newline;
                data
            });
            if let Some(i) = first_data {
                let mut stream = bgzf::Stream::open(ch, level)?;
                let result = stream
                    .compress(ch, &blocks.decoded[i..])
                    .and_then(|bytes| out.write_all(bytes).map_err(unmapped));
                stream.close(ch)?;
                result?;
                break;
            }
        }
    }
    let start = blocks.file.stream_position().map_err(unmapped)?;
    io::copy(&mut blocks.file.take(end.saturating_sub(start)), out).map_err(unmapped)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::Score;

    #[test]
    fn seek_time_tie_and_neighbors() {
        assert!(Score::default().check(false, false).is_ok());
        for bases in [79, 80, 81] {
            let score = Score {
                bases,
                count: 3,
                longest: 1,
                max: bases as i32,
                sum: 70 + bases,
                ..Score::default()
            };
            assert_eq!(score.check(false, false).is_err(), bases == 80);
            assert_eq!(score.check(true, false).is_err(), bases == 80);
            assert_eq!(score.check(false, true).is_err(), bases <= 80);
        }
    }

    #[test]
    fn running_span_can_create_a_tie() {
        let mut score = Score {
            count: 3,
            bases: 160,
            longest: 2000,
            ..Score::default()
        };
        assert!(score.check(false, false).is_ok());
        score.longest += 1;
        assert!(score.check(false, false).is_err());
    }
}
