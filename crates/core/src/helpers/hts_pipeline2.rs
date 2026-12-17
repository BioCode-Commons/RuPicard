//! Options for one foreground BAM traversal, including readers that need
//! a reference, eager decoding or the resource overload of open().
use super::hts_records;
use ruhtsjdk::htsjdk::samtools::util::{RuntimeIOException, SortingError};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SamFiles, SamInputResource, SamReaderFactory, filter::FilteringIteratorError,
    util::SortingCollectionCodec,
};
use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContext, vcf::VCFRecordCodec};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::token::Token;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime::{self, Arguments};
use std::{error::Error, io, path::Path};

/// Keep header parsing, validation and iterator advancement on the caller.
/// Only the BGZF member decoder runs ahead. Use one such factory per pass.
pub fn factory() -> SamReaderFactory {
    let mut factory = SamReaderFactory::makeDefault();
    factory.setUseAsyncIo(hts_records::threads() > 1);
    factory
}

/// SamReaderFactory.open(File) attaches the local index before format
/// detection. Use its warning hook so Log timestamps and filters a
/// canonical-path warning at that same point in the open.
pub fn open_file<T: Transport>(
    ch: &mut Channel<T>,
    factory: &SamReaderFactory,
    input: &str,
) -> Result<FactorySamReader<'static>, Fault> {
    let mut resource = SamInputResource::ofFile(input);
    let mut warning = None;
    let index = SamFiles::findIndexWithWarning(input, |text| warning = Some(text.to_owned()));
    if let Some(message) = warning {
        runtime::log(
            ch,
            "htsjdk.samtools.SamFiles",
            runtime::Level::Warning,
            None,
            &[rupicard_boundary::value::Value::str(&message)],
        )?;
        ch.flush()?;
    }
    if let Some(path) = index {
        resource.indexFile(path);
    }
    factory
        .openResource(resource)
        .map_err(|e| hts_records::factory_error(ch, e))
}

const IO: &str = "java.io.IOException";
const RUNTIME: &str = "htsjdk.samtools.util.RuntimeIOException";
const BINARY: &str =
    "Write error; BinaryCodec in writemode; streamed file (filename not available)";

/// Different codecs intercept the same spill failure at different levels.
/// SortingCollection.spillToDisk wraps RuntimeIOException only. A plain
/// IOException from flush is handled by the enclosing catch instead.
#[derive(Clone, Copy)]
pub enum Codec<'a> {
    Binary,
    ReadEnds,
    ReadPairs,
    Vcf,
    Gff(&'a str),
}

// ea2a041 wraps the original OS error in RuntimeIOException at SpillOutput.
// Recover the actual file (even with colons in the directory), never a
// generated name. Require the typed OS cause to exclude arbitrary messages.
fn context<'a>(mut error: &'a (dyn Error + 'static)) -> Option<(&'a str, bool)> {
    let mut binary = false;
    loop {
        if let Some(io) = error.downcast_ref::<io::Error>()
            && let Some(wrapped) = io.get_ref()?.downcast_ref::<RuntimeIOException>()
        {
            let message = wrapped.getMessage()?;
            binary |= message == BINARY;
            let cause = wrapped.getCause()?.downcast_ref::<io::Error>()?;
            if cause.raw_os_error().is_some() && cause.kind() == io::ErrorKind::FileTooLarge {
                let path = message.strip_suffix(&format!(": {cause}"))?;
                let name = Path::new(path).file_name()?.to_str()?;
                return (name.starts_with("sortingcollection.") && name.ends_with(".tmp"))
                    .then_some((path, binary));
            }
        }
        error = error.source()?;
    }
}

fn wrap<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    message: Option<&str>,
    cause: Token,
) -> Result<Token, Fault> {
    let token = runtime::new_throwable(
        ch,
        class,
        match message.map(JavaString::of).as_ref() {
            Some(text) => Arguments::MessageAndCause(Some(text), cause.id),
            None => Arguments::Cause(cause.id),
        },
    );
    runtime::token_release(ch, cause.id)?;
    token
}

fn failure<T: Transport>(
    ch: &mut Channel<T>,
    codec: Codec<'_>,
    path: &str,
    binary: bool,
) -> Result<Token, Fault> {
    // Observed with prlimit on the pinned installation. The close of
    // the unfinished Snappy stream encounters a second IOException.
    let file_limit = |ch: &mut Channel<T>| {
        runtime::new_throwable(
            ch,
            IO,
            Arguments::Message(Some(&JavaString::of("File too large"))),
        )
    };
    let io = file_limit(ch)?;
    let inner = match codec {
        Codec::Binary if binary => wrap(ch, RUNTIME, Some(BINARY), io)?,
        Codec::ReadEnds => wrap(
            ch,
            "picard.PicardException",
            Some("Exception writing ReadEnds to file."),
            io,
        )?,
        Codec::ReadPairs => wrap(
            ch,
            "picard.PicardException",
            Some("Error write out read pair."),
            io,
        )?,
        Codec::Gff(message) => wrap(ch, "htsjdk.tribble.TribbleException", Some(message), io)?,
        Codec::Binary | Codec::Vcf => io,
    };
    let close = file_limit(ch)?;
    runtime::token_suppress(ch, inner.id, close.id)?;
    runtime::token_release(ch, close.id)?;
    match codec {
        Codec::Binary if binary => {
            let uri = runtime::hts_path_uri_string(ch, &JavaString::of(path))?
                .ok_or_else(|| Fault::Internal("missing spill URI".into()))?;
            let text = format!(
                "Problem writing temporary file {uri}.  Try setting TMP_DIR to a file system with lots of space."
            );
            wrap(ch, RUNTIME, Some(&text), inner)
        }
        Codec::ReadEnds | Codec::ReadPairs | Codec::Gff(_) => Ok(inner),
        Codec::Binary | Codec::Vcf => wrap(ch, RUNTIME, None, inner),
    }
}

/// Recognize only a measured spill failure. Keep all unrelated error
/// handling (including final BAM output limits) in the original caller.
pub fn spill<T: Transport>(
    ch: &mut Channel<T>,
    error: &(dyn Error + 'static),
    codec: Codec<'_>,
) -> Option<Fault> {
    let (path, binary) = context(error)?;
    Some(match failure(ch, codec, path, binary) {
        Ok(t) => Fault::Thrown(t),
        Err(f) => f,
    })
}

/// A standalone BAM sorter has no output writer to translate its errors.
pub fn bam_sort_error<T: Transport>(ch: &mut Channel<T>, e: SortingError) -> Fault {
    spill(ch, &e, Codec::Binary)
        .unwrap_or_else(|| hts_records::exception(ch, e.className(), e.getMessage()))
}

/// Preserve the source error inside a filtering or locus iterator.
pub fn filter_error<T: Transport>(ch: &mut Channel<T>, e: FilteringIteratorError) -> Fault {
    match e {
        FilteringIteratorError::Reader(e) => hts_records::read_error(ch, *e),
        e => hts_records::exception(ch, e.className(), e.getMessage()),
    }
}

/// The locus iterator hands on the failure of the reader below it.
pub(crate) fn locus_error<T: Transport>(
    ch: &mut Channel<T>,
    err: ruhtsjdk::htsjdk::samtools::util::LocusIteratorError,
) -> Fault {
    use ruhtsjdk::htsjdk::samtools::util::LocusIteratorError as E;
    match err {
        E::Input(e) => filter_error(ch, e),
        e => hts_records::exception(ch, e.className(), e.getMessage()),
    }
}

/// VCFRecordCodec maps write failures into VCFCodecError, losing the
/// typed OS cause. Encode into reusable memory, then write to the spill
/// stream directly so SortingCollection sees the original I/O error.
#[derive(Clone)]
pub struct VcfSpill(VCFRecordCodec, Vec<u8>);
impl VcfSpill {
    pub fn new(codec: VCFRecordCodec) -> Self {
        Self(codec, Vec::new())
    }
}
impl SortingCollectionCodec<VariantContext> for VcfSpill {
    fn encode(&mut self, row: &VariantContext, stream: &mut dyn io::Write) -> io::Result<()> {
        self.1.clear();
        self.0.encode(row, &mut self.1)?;
        stream.write_all(&self.1)
    }
    fn decode(&mut self, stream: &mut dyn io::Read) -> io::Result<Option<VariantContext>> {
        self.0.decode(stream)
    }
}
