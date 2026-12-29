//! SAM, BAM and CRAM input and output shared by the commands.

use ruhtsjdk::htsjdk::samtools::util::{
    BlockCompressedOutputStream, BlockCompressedStreamConstants as Bgzf, IOUtil,
    Md5CalculatingOutputStream,
};
use ruhtsjdk::htsjdk::samtools::{
    BAMFileWriter, Defaults, FactorySamReader, SAMRecord, SamInputResource, SamReaderFactory,
    SortOrder, ValidationStringency,
};
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;

/// Buffered BAM file. An abandoned one keeps what the buffer has passed on.
pub(super) struct Blocks {
    out: BufWriter<File>,
    digest: Option<Md5CalculatingOutputStream<io::Sink>>,
}

impl Blocks {
    fn new(file: File, output: &str, md5: bool) -> Self {
        let out = BufWriter::with_capacity(Defaults::BUFFER_SIZE as usize, file);
        let digest = md5.then(|| {
            Md5CalculatingOutputStream::new(io::sink(), Some(Path::new(&format!("{output}.md5"))))
        });
        Self { out, digest }
    }
}

impl Write for Blocks {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let last = bytes == Bgzf::EMPTY_GZIP_BLOCK;
        self.out.write_all(bytes)?;
        if last {
            self.out.flush()?;
        }
        if let Some(md5) = self.digest.as_mut() {
            md5.write(bytes)?;
            if last {
                md5.close()?;
            }
        }
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.out.flush()
    }
}

// Shared file options for standalone tools. A writer owns its stream and any
// sorting runs. Request the index on this writer so offsets refer to the output.
use crate::helpers::{arguments::local_path, exceptions, lifecycle, paths::display_uri};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, refuse_input};
use ruhtsjdk::htsjdk::io::{HtsPath, IOPath};
use ruhtsjdk::htsjdk::samtools::{
    SAMFileHeader, SAMFileWriter, SAMFileWriterFactory, SamReaderType,
};

/// The path of a reference argument as `ReferenceArgumentCollection.getFileSafe` gives it. The
/// library names it in its messages as it gets it.
pub(crate) fn absolute_reference(
    path: Option<&std::path::Path>,
) -> std::io::Result<Option<std::path::PathBuf>> {
    let absolute = |path: &std::path::Path| {
        let uri = path.to_str().and_then(|name| HtsPath::new(name).ok());
        // Any other URI is an unusual name of a file.
        if uri.is_some_and(|uri| !uri.getScheme().eq_ignore_ascii_case("file")) {
            return Ok(path.to_owned());
        }
        IOUtil::absolutePath(path)
    };
    path.map(absolute).transpose()
}

#[derive(Clone, Debug)]
pub struct AlignmentIo {
    pub reference: Option<std::path::PathBuf>,
    pub policy: String,
    pub index: bool,
    pub md5: bool,
    pub compression: i32,
    pub max_records: Option<i32>,
    pub tmp: Option<std::path::PathBuf>,
    /// The files that are read while a writer is open, see [`AlignmentIo::refuse_input`].
    pub inputs: std::sync::Arc<std::sync::Mutex<Vec<std::path::PathBuf>>>,
}
impl Default for AlignmentIo {
    fn default() -> Self {
        Self {
            reference: None,
            policy: "STRICT".to_owned(),
            index: false,
            md5: false,
            compression: 5,
            max_records: Some(500_000),
            tmp: None,
            inputs: Default::default(),
        }
    }
}
impl AlignmentIo {
    pub fn check(&self, input: &str, output: &str) -> NativeResult<()> {
        check_files(&[input], Some(output))?;
        // Picard looks at the reference when it opens the reader.
        let reference = self.reference.as_deref();
        self.refuse_input([Path::new(input)].into_iter().chain(reference), output)?;
        if let Some(dir) = &self.tmp {
            let _ = std::fs::create_dir_all(dir);
        }
        Ok(())
    }
    /// Fails if `output` is one of the inputs. A writer that this object opens later fails if its
    /// index is one of them. It empties both when it opens them. The MD5 file comes at the end,
    /// when the inputs have been read.
    pub fn refuse_input(
        &self,
        inputs: impl IntoIterator<Item = impl AsRef<Path>> + Clone,
        output: impl AsRef<Path>,
    ) -> NativeResult<()> {
        refuse_input(inputs.clone(), output)?;
        let mut known = self.inputs.lock().unwrap_or_else(|e| e.into_inner());
        for path in inputs {
            if !known.iter().any(|known| known == path.as_ref()) {
                known.push(path.as_ref().to_owned());
            }
        }
        Ok(())
    }
    /// Fails if the index of `output` is one of the inputs. A CRAM writer opens it before it looks
    /// at the order, a BAM writer has one for coordinate order only.
    pub fn refuse_index(
        &self,
        header: &SAMFileHeader,
        output: &str,
        may_be_cram: bool,
    ) -> NativeResult<()> {
        let cram = may_be_cram && SamReaderType::CRAM_TYPE.hasValidFileExtension(Some(output));
        let index = self.index && (cram || header.getSortOrder() == SortOrder::coordinate);
        if !index || output.ends_with(".sam") {
            return Ok(());
        }
        let stem = output.strip_suffix(".bam").unwrap_or(output);
        let known = self.inputs.lock().unwrap_or_else(|e| e.into_inner());
        refuse_input(known.iter(), format!("{stem}.bai"))
    }
    /// What `getReferencePath` throws for a URI that names no local file. The commands that call
    /// `getReferenceFile` take it for the name of a file.
    pub fn assert_local_reference(&self) -> NativeResult<()> {
        if let Some(name) = self.reference.as_deref().and_then(Path::to_str) {
            local_path(name)?;
        }
        Ok(())
    }
    /// The stringency, or `None` for "null", which HTSJDK rejects when it reads a SAM header.
    pub fn stringency(&self) -> NativeResult<Option<ValidationStringency>> {
        Ok(match self.policy.as_str() {
            "null" => None,
            name => Some(ValidationStringency::valueOf(name)?),
        })
    }
    pub fn reader(&self, input: impl AsRef<Path>) -> NativeResult<FactorySamReader<'static>> {
        Ok(self.reader_factory()?.open(input)?)
    }
    /// The same for `SamInputResource.of(String)`: a URL stays one, also that of a local file.
    pub fn reader_of(&self, input: &str) -> NativeResult<FactorySamReader<'static>> {
        let resource = SamInputResource::of(input);
        Ok(self.reader_factory()?.openResource(resource)?)
    }
    fn reader_factory(&self) -> NativeResult<SamReaderFactory> {
        let mut factory = SamReaderFactory::makeDefault();
        factory.setValidationStringency(self.stringency()?);
        factory
            .referenceSequenceNullable(absolute_reference(self.reference.as_deref())?.as_deref())?;
        Ok(factory)
    }
    pub fn writer(
        &self,
        header: impl Into<std::sync::Arc<SAMFileHeader>>,
        presorted: bool,
        output: &str,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        self.choose_writer(header.into(), presorted, output, true)
    }
    pub(crate) fn sam_or_bam_writer(
        &self,
        header: std::sync::Arc<SAMFileHeader>,
        presorted: bool,
        output: &str,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        self.choose_writer(header, presorted, output, false)
    }
    // Equivalence: EQP-MATE-PAIRS
    /// A coordinate re-sort after fixing mates uses a private BAM spill
    /// codec. Keep ordinary sort settings, including the user RAM limit.
    pub(crate) fn mate_sort_writer(
        &self,
        header: SAMFileHeader,
        output: &str,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        if header.getSortOrder() != SortOrder::coordinate
            || !output.ends_with(".bam")
            || !std::fs::symlink_metadata(output)
                .is_err_and(|e| e.kind() == io::ErrorKind::NotFound)
        {
            return self.writer(header, false, output);
        }
        self.refuse_index(&header, output, false)?;
        let mut writer = self.open_bam(header.into(), false, output)?;
        if std::fs::symlink_metadata(output).is_ok_and(|m| m.is_file()) {
            writer.prepare_mate_spills();
        }
        Ok(Box::new(writer))
    }
    fn open_bam(
        &self,
        header: std::sync::Arc<SAMFileHeader>,
        presorted: bool,
        output: &str,
    ) -> NativeResult<BAMFileWriter<'static>> {
        let path = Path::new(output);
        let regular = IOUtil::isRegularPath(path);
        let leave_out = |product: &str| {
            lifecycle::log("SAMFileWriterFactory").warn([format!(
                "Cannot create {product} for BAM because output file is not a regular file: {}",
                display_uri(path)
            )]);
        };
        if self.md5 && !regular {
            leave_out("MD5 file");
        }
        let file = create(output)?;
        let index = self.index && regular && header.getSortOrder() == SortOrder::coordinate;
        let blocks = Blocks::new(file, output, self.md5 && regular);
        let mut w = BAMFileWriter::withPath(
            PendingBam(Some(blocks)),
            path,
            self.compression,
            BlockCompressedOutputStream::getDefaultDeflaterFactory(),
        )?;
        if self.index && !regular {
            leave_out("index");
        }
        w.setSortOrder(header.getSortOrder(), presorted)?;
        if let Some(n) = self.max_records {
            w.setMaxRecordsInRam(n)?;
        }
        if let Some(tmp) = self.tmp.as_deref() {
            w.setTempDirectory(Some(tmp));
        }
        w.setSharedHeader(header)?;
        if index {
            w.enableBamIndexConstruction()?;
        }
        Ok(w)
    }
    // Equivalence: EQP-WRITE-RECORDS
    /// Write the records that `produce` emits to a presorted file. `settle` comes before an error of
    /// `produce` is returned: in Java an earlier write fails first.
    pub(crate) fn write_records<T>(
        &self,
        header: std::sync::Arc<SAMFileHeader>,
        output: &str,
        on_error: OnInputError,
        produce: impl FnOnce(&mut EmitRecord<'_>) -> NativeResult<T>,
    ) -> NativeResult<T> {
        let mut writer = self.writer(header, true, output)?;
        let mut body = produce(&mut |row| Ok(writer.addAlignment(row)?));
        if body.is_err()
            && let Err(earlier) = writer.settle()
        {
            body = Err(earlier.into());
        }
        let close = if body.is_ok() || matches!(on_error, OnInputError::Close) {
            writer.close()
        } else {
            Ok(())
        };
        let value = body?;
        close?;
        Ok(value)
    }
    fn choose_writer(
        &self,
        header: std::sync::Arc<SAMFileHeader>,
        presorted: bool,
        output: &str,
        allow_cram: bool,
    ) -> NativeResult<Box<dyn SAMFileWriter>> {
        self.refuse_index(&header, output, allow_cram)?;
        let path = Path::new(output);
        let name = path.file_name().and_then(|s| s.to_str());
        if !SamReaderType::SAM_TYPE.hasValidFileExtension(name)
            && !(allow_cram && SamReaderType::CRAM_TYPE.hasValidFileExtension(name))
        {
            // The factory selects BAM for unrecognized file names too.
            if !SamReaderType::BAM_TYPE.hasValidFileExtension(name) {
                lifecycle::log("SAMFileWriterFactory").info([format!(
                    "Unknown file extension, assuming BAM format when writing file: {}",
                    display_uri(path)
                )]);
            }
            return Ok(Box::new(self.open_bam(header, presorted, output)?));
        }
        let mut factory = SAMFileWriterFactory::new();
        factory
            .setCreateIndex(self.index)
            .setCreateMd5File(self.md5)
            .setCompressionLevel(self.compression)
            .setTempDirectory(self.tmp.as_deref());
        if let Some(n) = self.max_records {
            factory.setMaxRecordsInRam(n);
        }
        if SamReaderType::SAM_TYPE.hasValidFileExtension(name) {
            return Ok(Box::new(factory.makeSAMWriter(header, presorted, output)?));
        }
        Ok(Box::new(factory.makeWriter(
            header,
            presorted,
            output,
            self.reference.as_deref(),
        )?))
    }
}

// Equivalence: EQP-WRITE-RECORDS
/// What happens to the output if the records end with an error.
pub(crate) enum OnInputError {
    /// The writer is closed, as by try-with-resources. The file is complete up to there.
    Close,
    /// The writer is dropped. The file lacks the bytes that are still in a buffer.
    Abandon,
}
type EmitRecord<'a> = dyn FnMut(SAMRecord) -> NativeResult<()> + 'a;

/// `java.io.File.getName()`. Unlike `Path::file_name` it knows `.` and `..`.
pub(crate) fn file_name(path: &str) -> &str {
    path.trim_end_matches('/').rsplit('/').next().unwrap_or("")
}

/// `Path.toUri()`, which ends the name of a directory with a slash.
pub(crate) fn output_uri(output: &str) -> String {
    HtsPath::new(output).map_or_else(|_| output.into(), |p| p.getURI().to_owned())
}

/// The output of `SAMFileWriterFactory.makeSAMWriter` and `makeBAMWriter`.
fn create(output: &str) -> NativeResult<File> {
    File::create(output).map_err(|e| {
        let text = format!("Error opening file: {}", output_uri(output));
        let error = exceptions::error("htsjdk.samtools.util.RuntimeIOException", text);
        exceptions::caused(error, exceptions::nio_file(output, &e)).into()
    })
}

// HTSJDK leaves buffered bytes unwritten when parsing aborts before close.
// A normal close explicitly flushes the BGZF terminator in Blocks::write.
// See BioCode-Commons/RuHTSJDK#14.
struct PendingBam(Option<Blocks>);

impl Write for PendingBam {
    fn write(&mut self, b: &[u8]) -> io::Result<usize> {
        self.0.as_mut().expect("active BAM stream").write(b)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.0.as_mut().expect("active BAM stream").flush()
    }
}

impl Drop for PendingBam {
    fn drop(&mut self) {
        if let Some(blocks) = self.0.take() {
            // Close the file without BufWriter's implicit flush on drop.
            drop(blocks.out.into_parts());
        }
    }
}
#[cfg(test)]
#[test]
fn a_file_name_is_that_of_java() {
    let names = [
        ("a/b.bam", "b.bam"),
        ("a/.", "."),
        ("..", ".."),
        ("a//b//", "b"),
        ("/", ""),
    ];
    for (path, name) in names {
        assert_eq!(file_name(path), name);
    }
}
#[cfg(test)]
#[test]
fn another_uri_is_an_unusual_name_of_a_reference() {
    let directory = std::env::current_dir().unwrap();
    let local = directory.join("x.fa");
    let names = [
        ("x.fa", local.to_str().unwrap(), None),
        ("/r/x.fa", "/r/x.fa", None),
        ("http:/h/x.fa", "http:/h/x.fa", Some("http")),
    ];
    for (given, expected, provider) in names {
        let named = absolute_reference(Some(Path::new(given))).unwrap().unwrap();
        assert_eq!(named, Path::new(expected));
        let io = AlignmentIo {
            reference: Some(given.into()),
            ..Default::default()
        };
        let error = io.assert_local_reference().err();
        let error = error.map(|e| crate::helpers::uncaught::describe(&*e));
        let class = "java.nio.file.ProviderNotFoundException";
        let message = provider.map(|name| format!("{class}: Provider \"{name}\" not found"));
        assert_eq!(error, message);
    }
}

#[test]
fn the_uri_of_a_directory_ends_with_a_slash() {
    let directory = std::env::current_dir().unwrap().display().to_string();
    assert_eq!(output_uri(&directory), format!("file://{directory}/"));
    assert_eq!(output_uri("/none/a b.fq"), "file:///none/a%20b.fq");
}

#[test]
fn a_missing_directory_is_reported_for_both_formats() {
    for name in ["/none/x.sam", "/none/x.bam"] {
        let header = SAMFileHeader::new();
        let done = AlignmentIo::default().writer(header, true, name).map(drop);
        assert_eq!(
            super::uncaught::describe(&*done.unwrap_err()),
            format!(
                "htsjdk.samtools.util.RuntimeIOException: Error opening file: file://{name}\n\
                 Caused by: java.nio.file.NoSuchFileException: {name}"
            )
        );
    }
}
#[cfg(test)]
#[test]
fn failed_bam_copy_discards_only_pending_bytes() -> NativeResult<()> {
    use crate::picard::sam::sam_format_converter::SamFormatConverter;
    use std::fs;
    let root = std::env::temp_dir().join(format!(
        "rupicard-writer-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos()
    ));
    fs::create_dir(&root)?;
    let input = root.join("in.sam");
    let out = root.join("out.bam");
    let copy = || {
        SamFormatConverter::doWork(
            input.to_str().unwrap(),
            out.to_str().unwrap(),
            &AlignmentIo::default(),
        )
    };
    let mut file = File::create_new(&input)?;
    writeln!(file, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:t\tLN:5000")?;
    let (seq, qual) = ("A".repeat(100), "I".repeat(100));
    for n in 0..1000 {
        writeln!(
            file,
            "q{n}\t0\tt\t{}\t60\t100M\t*\t0\t0\t{seq}\t{qual}",
            n + 1
        )?;
    }
    file.flush()?;
    copy()?;
    let good = fs::read(&out)?;
    assert!(good.len() > Bgzf::EMPTY_GZIP_BLOCK.len() && good.ends_with(&Bgzf::EMPTY_GZIP_BLOCK));
    writeln!(file, "bad\t4\t*\t0\t20\t*\t*\t0\t0\tG\tI")?;
    drop(file);
    assert!(copy().is_err());
    assert_eq!(fs::metadata(&out)?.len(), 0);
    let mut stream = PendingBam(Some(Blocks::new(
        File::create(&out)?,
        out.to_str().unwrap(),
        false,
    )));
    let len = usize::from(u16::from_le_bytes([good[16], good[17]])) + 1;
    let member = &good[..len];
    stream.write_all(member)?;
    stream.flush()?;
    stream.write_all(member)?;
    drop(stream);
    assert_eq!(fs::read(&out)?, member);
    fs::remove_file(input)?;
    fs::remove_file(out)?;
    fs::remove_dir(root)?;
    Ok(())
}

#[test]
fn failed_sam_gather_keeps_flushed_header_only() -> NativeResult<()> {
    use crate::picard::sam::gather_bam_files::GatherBamFiles;
    let dir = std::env::temp_dir().join(format!(
        "rupicard-text-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_nanos()
    ));
    std::fs::create_dir(&dir)?;
    let input = dir.join("part.sam");
    let output = dir.join("out.sam");
    let header = "@HD\tVN:1.6\tSO:queryname\n";
    std::fs::write(
        &input,
        format!("{header}A\t4\t*\t0\t0\t*\t*\t0\t0\tA\tI\nB\t4\t*\t0\t0\t*\t*\t0\t0\tT\tI\n"),
    )?;
    let src = input.to_str().unwrap().to_owned();
    let config = AlignmentIo {
        md5: true,
        ..Default::default()
    };
    let gather =
        |parts: &[String]| GatherBamFiles::doWork(parts, output.to_str().unwrap(), &config);
    let err = gather(&[src.clone(), src.clone()]).unwrap_err();
    assert!(err.to_string().contains("out of order"));
    assert_eq!(std::fs::read_to_string(&output)?, header);
    assert!(!dir.join("out.sam.md5").exists());
    gather(&[src])?;
    assert_eq!(std::fs::read(&input)?, std::fs::read(&output)?);
    assert_eq!(std::fs::metadata(dir.join("out.sam.md5"))?.len(), 32);
    std::fs::remove_dir_all(&dir)?;
    Ok(())
}

#[cfg(test)]
#[test]
fn a_failed_command_leaves_a_closed_or_an_abandoned_file() -> NativeResult<()> {
    use ruhtsjdk::htsjdk::samtools::SAMSequenceRecord;
    use std::{fs, sync::Arc};
    let root = std::env::temp_dir().join(format!("rupicard-abandoned-{}", std::process::id()));
    fs::create_dir(&root)?;
    let output = root.join("out.bam");
    let output = output.to_str().unwrap();
    let mut header = SAMFileHeader::new();
    header.setSortOrder(SortOrder::coordinate);
    header.addSequence(SAMSequenceRecord::new("t", 10_000_000)?)?;
    let header = Arc::new(header);
    let io = AlignmentIo {
        index: true,
        md5: true,
        ..Default::default()
    };
    // `count` good records and then a record out of order, an error of the producer or neither.
    let run = |count: i32, on_error, bad: bool, fail: bool| {
        let bases = "ACGTTGCA".repeat(1000);
        let error = io
            .write_records(header.clone(), output, on_error, |emit| {
                for i in (1..=count).chain(bad.then_some(1)) {
                    let mut row = SAMRecord::new(header.clone());
                    row.setReadName(format!("q{i}").as_str());
                    row.setReferenceIndex(0)?;
                    let bases = &bases[i as usize % 97..];
                    row.setReadString(bases);
                    row.setCigarString(format!("{}M", bases.len()).as_str());
                    row.setAlignmentStart(i);
                    emit(row)?;
                }
                if fail {
                    return Err("producer failed".into());
                }
                Ok(())
            })
            .err()
            .map(|e| e.to_string());
        let files = ["out.bam", "out.bai", "out.bam.md5"].map(|name| {
            let path = root.join(name);
            let bytes = fs::read(&path).ok();
            let _ = fs::remove_file(path);
            bytes
        });
        (error, files)
    };
    // The last count is long enough for the pool of threads.
    for count in [2, 500] {
        let (error, complete) = run(count, OnInputError::Close, false, false);
        assert_eq!(error, None);
        assert!(
            complete[0]
                .as_ref()
                .unwrap()
                .ends_with(&Bgzf::EMPTY_GZIP_BLOCK)
        );
        for (bad, fail, message) in [(true, false, "out of order"), (false, true, "producer")] {
            let (error, closed) = run(count, OnInputError::Close, bad, fail);
            assert!(error.unwrap().contains(message));
            assert!(closed == complete);
            let (error, left) = run(count, OnInputError::Abandon, bad, fail);
            assert!(error.unwrap().contains(message));
            let bam = left[0].as_ref().unwrap();
            assert!(bam.len() < complete[0].as_ref().unwrap().len());
            assert!(complete[0].as_ref().unwrap().starts_with(bam));
            assert_eq!(left[2], None);
        }
    }
    fs::remove_dir(root)?;
    Ok(())
}
