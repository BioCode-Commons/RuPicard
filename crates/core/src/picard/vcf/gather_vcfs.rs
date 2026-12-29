//! Port of `picard/vcf/GatherVcfs.java` (owner: T05).

use crate::helpers::paths::absolute_path;
use crate::helpers::progress::position_logger;
use crate::helpers::{
    exceptions::{self, throwable},
    lifecycle,
};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        SAMSequenceDictionary,
        util::{
            BlockCompressedInputStream, BlockCompressedOutputStream,
            BlockCompressedStreamConstants, FileExtensions, FileTermination, IOUtil,
        },
    },
    variant::{
        variantcontext::{
            VariantContext, VariantContextComparator,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{VCFFileReader, VCFHeader, VCFHeaderLine, VCFHeaderLineError, VCFReader},
    },
};
use rupicard_jdk::java::util::arrays;
use std::{
    fmt,
    fs::{self, File},
    io::{Read, Seek, Write},
    path::{Path, PathBuf},
};

/// MergeVcfs has the inputs from `PicardHtsPath.toPath()`, which is `absolute`.
pub(super) fn unroll_vcf_paths(inputs: &[String], absolute: bool) -> NativeResult<Vec<PathBuf>> {
    let mut paths = Vec::with_capacity(inputs.len());
    for value in inputs {
        let path = HtsPath::new(value)?;
        let path = path.toPath()?;
        paths.push(if absolute {
            IOUtil::absolutePath(path)?
        } else {
            path.to_owned()
        });
    }
    Ok(IOUtil::unrollPaths(paths, FileExtensions::VCF_LIST)?)
}

pub(super) fn add_comments(
    header: &mut VCFHeader,
    key: &str,
    comments: &[String],
) -> NativeResult<()> {
    for comment in comments {
        header.addMetaDataLine(VCFHeaderLine::new(key, comment)?);
    }
    Ok(())
}

#[derive(Clone)]
struct FirstVariantInVcf {
    vcf_file: PathBuf,
    first_variant: Option<VariantContext>,
}

impl FirstVariantInVcf {
    fn new(vcf_file: PathBuf) -> Self {
        Self {
            vcf_file,
            first_variant: None,
        }
    }
}

// AssertionError escapes GatherVcfs' catch(RuntimeException). Preserve an
// existing output in that case, just as for failures before the try block.
#[derive(Debug)]
struct DictionaryAssertion(String);

impl fmt::Display for DictionaryAssertion {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "java.lang.AssertionError: {}", self.0)
    }
}

impl std::error::Error for DictionaryAssertion {}

fn first_record(reader: &mut VCFFileReader) -> NativeResult<Option<VariantContext>> {
    let mut iterator = reader.iterator()?;
    let first = iterator.next().transpose();
    iterator.close();
    Ok(first?)
}

fn unique_samples(left: &VCFHeader, right: &VCFHeader) -> String {
    left.getSampleNamesInOrder()
        .unwrap_or_default()
        .iter()
        .filter(|name| !right.getGenotypeSamples().contains(name))
        .cloned()
        .collect::<Vec<_>>()
        .join(", ")
}

pub struct GatherVcfs {
    pub create_index: bool,
}

impl Default for GatherVcfs {
    fn default() -> Self {
        Self::new()
    }
}

#[allow(non_snake_case)]
impl GatherVcfs {
    pub fn new() -> Self {
        Self { create_index: true }
    }

    pub fn doWork(
        &self,
        inputs: NativeResult<&[String]>,
        output: &str,
        comments: &[String],
        reorder: bool,
    ) -> NativeResult<i32> {
        let log = lifecycle::log("GatherVcfs");
        log.info(["Checking inputs."]);
        let paths = unroll_vcf_paths(inputs?, false)?;
        let names = paths
            .iter()
            .map(|p| p.to_str().ok_or("Non-UTF8 file name"))
            .collect::<Result<Vec<_>, _>>()?;
        check_files(&names, Some(output))?;
        let first = paths.first().ok_or_else(|| {
            exceptions::error(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        let dictionary = VCFFileReader::getSequenceDictionary(first)?;
        if self.create_index && dictionary.is_none() {
            return Err(exceptions::error(
                "picard.PicardException",
                "In order to index the resulting VCF input VCFs must contain ##contig lines.",
            )
            .into());
        }

        log.info(["Checking file headers and first records to ensure compatibility."]);
        let result = (|| -> NativeResult<()> {
            let paths = Self::assertSameSamplesAndValidOrdering(paths, reorder)?;
            if Self::areAllBlockCompressed(&paths)
                && Self::areAllBlockCompressed(&[Path::new(output)])
            {
                log.info(["Gathering by copying gzip blocks. Will not be able to validate position non-overlap of files."]);
                if self.create_index {
                    log.warn(["Index creation not currently supported when gathering block compressed VCFs."]);
                }
                Self::gatherWithBlockCopying(&paths, output)
            } else {
                log.info(["Gathering by conventional means."]);
                Self::gatherConventionally(dictionary, self.create_index, &paths, output, comments)
            }
        })();
        match result {
            Ok(()) => Ok(0),
            // Picard catches a RuntimeException. An Error leaves the command, and OUTPUT stays.
            Err(error)
                if error.is::<DictionaryAssertion>()
                    || exceptions::is_instance(&*error, "java.lang.Error") =>
            {
                Err(error)
            }
            Err(error) => {
                // The logger puts toString() of the exception behind the text.
                let cause = throwable(error.as_ref());
                let cause = cause.map_or_else(|| error.to_string(), |cause| cause.to_string());
                log.error(["There was a problem with gathering the INPUT.", &cause]);
                // Delete only the named file. Picard leaves any sidecar index in place.
                if fs::symlink_metadata(output).is_ok_and(|m| m.is_file() || m.is_symlink()) {
                    let _ = fs::remove_file(output);
                }
                Ok(1)
            }
        }
    }

    fn areAllBlockCompressed(paths: &[impl AsRef<Path>]) -> bool {
        paths
            .iter()
            .all(|p| !VCFFileReader::isBCF(p) && IOUtil::hasBlockCompressedExtensionPath(p))
    }

    fn assertSameSamplesAndValidOrdering(
        mut paths: Vec<PathBuf>,
        reorder: bool,
    ) -> NativeResult<Vec<PathBuf>> {
        // The reference dictionary and samples come from the original first
        // path, even when sorting subsequently moves it to the end.
        let mut reader = super::vcf_format_converter::open_variant_reader(&paths[0], false)?;
        let header = reader.getFileHeader().clone();
        reader.close()?;
        let dictionary = header.getSequenceDictionary()?.ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"dictionary\" is null"))?;
        let comparator = VariantContextComparator::fromDictionary(&dictionary)?;
        if reorder {
            let mut files = Vec::with_capacity(paths.len());
            for path in paths {
                let mut file = FirstVariantInVcf::new(path);
                let mut reader =
                    super::vcf_format_converter::open_variant_reader(&file.vcf_file, false)?;
                file.first_variant = first_record(&mut reader)?;
                if file.first_variant.is_none() {
                    lifecycle::log("GatherVcfs")
                        .infoLazy(|| format!("No variant in {}", file.vcf_file.display()));
                }
                reader.close()?;
                files.push(file);
            }
            // A stable sort keeps the original relative order of empty files.
            arrays::sort_by(&mut files, |a, b| {
                match (&a.first_variant, &b.first_variant) {
                    (None, None) => Ok(0),
                    (Some(_), None) => Ok(-1),
                    (None, Some(_)) => Ok(1),
                    (Some(a), Some(b)) => {
                        let failed = |e: VCFHeaderLineError| {
                            exceptions::error(e.className(), e.getMessage())
                        };
                        comparator.compare(a, b).map_err(failed)
                    }
                }
            })?;
            paths = files.into_iter().map(|file| file.vcf_file).collect();
        }

        let mut previous: Option<(&Path, VariantContext)> = None;
        for path in &paths {
            let mut reader = super::vcf_format_converter::open_variant_reader(path, false)?;
            let other = reader.getFileHeader();
            let other_dictionary = other.getSequenceDictionary()?.ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    "Cannot read field \"mSequences\" because \"that\" is null",
                )
            })?;
            if let Err(reason) = dictionary.assertSameDictionary(&other_dictionary) {
                if reason.starts_with("SAM dictionaries are not the same:") {
                    let log = lifecycle::log("GatherVcfs");
                    log.errorLazy(|| format!("File #1: {}", paths[0].display()));
                    log.errorLazy(|| format!("File #2: {}", path.display()));
                    return Err(DictionaryAssertion(reason).into());
                }
                return Err(reason.into());
            }
            if header.getGenotypeSamples() != other.getGenotypeSamples() {
                return Err(exceptions::error("java.lang.IllegalArgumentException", format!("VCFs do not have identical sample lists. Samples unique to first file: [{}]. Samples unique to {}: [{}].", unique_samples(&header, other), absolute_path(path).display(), unique_samples(other, &header))).into());
            }
            if let Some(current) = first_record(&mut reader)? {
                if let Some((old, last)) = &previous
                    && comparator.compare(last, &current)? >= 0
                {
                    return Err(exceptions::error(
                        "java.lang.IllegalArgumentException",
                        format!(
                            "First record in file {} is not after first record in previous file {}",
                            absolute_path(path).display(),
                            absolute_path(old).display()
                        ),
                    )
                    .into());
                }
                previous = Some((path, current));
            }
            reader.close()?;
        }
        Ok(paths)
    }

    fn gatherConventionally(
        dictionary: Option<SAMSequenceDictionary>,
        create_index: bool,
        paths: &[PathBuf],
        output: &str,
        comments: &[String],
    ) -> NativeResult<()> {
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOptions(VariantContextWriterBuilder::defaultOptions())
            .modifyOption(Options::INDEX_ON_THE_FLY, create_index)
            .setOutputFile(output)?
            .setReferenceDictionary(dictionary);
        let mut writer = builder.build()?;
        let mut last: Option<VariantContext> = None;
        let mut last_file: Option<&Path> = None;
        let mut comparator = None;
        let log = lifecycle::log("GatherVcfs");
        let mut progress = position_logger("GatherVcfs", 10_000, "Processed", "records");
        for path in paths {
            let shown = absolute_path(path);
            log.debugLazy(|| format!("Gathering from file: {}", shown.display()));
            let mut reader = super::vcf_format_converter::open_variant_reader(path, false)?;
            let header = comparator.is_none().then(|| reader.getFileHeader().clone());
            let mut it = reader.streamingIterator()?;
            let mut head = it.next().transpose()?;
            if let Some(mut header) = header {
                add_comments(&mut header, "GatherVcfs.comment", comments)?;
                writer.writeHeader(&header)?;
                comparator = Some(header.getVCFRecordComparator()?);
            }
            if let (Some(prev), Some(old), Some(vc), Some(cmp)) =
                (&last, last_file, &head, &comparator)
                && cmp.compare(vc, prev)? <= 0
            {
                return Err(exceptions::error("java.lang.IllegalArgumentException", format!("First variant in file {} is at {}:{} but last variant in earlier file {} is at {}:{}", absolute_path(path).display(), vc.getContig(), vc.getStart(),
                    absolute_path(old).display(), prev.getContig(), prev.getStart())).into());
            }
            // PeekableIterator advances before returning the current record.
            while let Some(record) = head {
                head = it.next().transpose()?;
                if head.is_none() {
                    last = Some(record.clone());
                }
                let place = progress.place(&record);
                writer.add(record)?;
                place.record();
            }
            last_file = Some(path);
            it.close();
            drop(it);
            reader.close()?;
        }
        writer.close()?;
        Ok(())
    }

    fn gatherWithBlockCopying(paths: &[PathBuf], output: &str) -> NativeResult<()> {
        let log = lifecycle::log("GatherVcfs");
        let mut out = File::create(output)?;
        for (i, path) in paths.iter().enumerate() {
            let shown = absolute_path(path);
            log.info([format!("Gathering {}", shown.display())]);
            let mut file = File::open(path)?;
            let term = BlockCompressedInputStream::checkTermination(path)?;
            if term == FileTermination::DEFECTIVE {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!(
                        "{} does not have a valid GZIP block at the end of the file.",
                        absolute_path(path).display()
                    ),
                )
                .into());
            }
            if i != 0 {
                // Disable read-ahead so the raw stream cursor remains exactly
                // at the beginning of the first block we can copy verbatim.
                let mut input = BlockCompressedInputStream::withBuffering(&mut file, false);
                let mut newline = true;
                let mut bytes = Vec::new();
                while input.available()? > 0 {
                    let length = input.available()? as usize;
                    bytes.resize(length, 0);
                    if length == 0 || Read::read(&mut input, &mut bytes)? != length {
                        return Err(exceptions::error(
                            "java.lang.IllegalStateException",
                            "Could not read available bytes from BlockCompressedInputStream.",
                        )
                        .into());
                    }
                    let first_data = bytes.iter().position(|&byte| {
                        let end = matches!(byte, b'\n' | b'\r');
                        let data = newline && !end && byte != b'#';
                        newline = end;
                        data
                    });
                    if let Some(start) = first_data {
                        let mut block = BlockCompressedOutputStream::new(&mut out, None)?;
                        block.write(&bytes[start..])?;
                        block.flush()?;
                        break;
                    }
                }
            }
            let position = i64::try_from(file.stream_position()?)?;
            let length = i64::try_from(fs::metadata(path)?.len())?;
            let skip = if term == FileTermination::HAS_TERMINATOR_BLOCK {
                BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK.len() as i64
            } else {
                0
            };
            IOUtil::transferByStream(&mut file, &mut out, length - skip - position)?;
        }
        out.write_all(&BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK)?;
        out.flush()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_merge_vcfs_names_absolute_paths() {
        let inputs = ["a.vcf".to_owned(), "b/c.vcf.gz".to_owned()];
        let given = unroll_vcf_paths(&inputs, false).unwrap();
        assert_eq!(given, ["a.vcf", "b/c.vcf.gz"].map(PathBuf::from));
        let here = std::env::current_dir().unwrap();
        let absolute = unroll_vcf_paths(&inputs, true).unwrap();
        assert_eq!(
            absolute,
            ["a.vcf", "b/c.vcf.gz"].map(|name| here.join(name))
        );
    }
}
