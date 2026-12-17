//! Port of `picard/vcf/GatherVcfs.java` (owner: T05).

use crate::helpers::{
    hts_records::{common, exception, field},
    hts_vcf::{self, read_error, unmapped},
    hts_vcf2::{self, Progress, header_error},
};
use crate::picard::cmdline::command_line_program::{Clp, CommonArguments, Program};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{VariantContext, VariantContextComparator},
    vcf::{VCFFileReader, VCFHeader, VCFHeaderLine, VCFReader},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Level},
};

const CLASS: &str = "picard.vcf.GatherVcfs";
const ARG: &str = "java.lang.IllegalArgumentException";
const NPE: &str = "java.lang.NullPointerException";
const NO_DICT: &str = r#"Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.getSequences()" because "dictionary" is null"#;

fn log<T: Transport>(ch: &mut Channel<T>, level: Level, text: &str) -> Result<(), Fault> {
    runtime::log(ch, CLASS, level, None, &[Value::Str(JavaString::of(text))])?;
    ch.flush()
}

fn open<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<VCFFileReader, Fault> {
    VCFFileReader::withRequirement(path.to_string_lossy(), false)
        .map_err(|e| read_error(ch, path, e))
}

fn first<T: Transport>(
    ch: &mut Channel<T>,
    r: &mut VCFFileReader,
    path: &JavaString,
) -> Result<Option<VariantContext>, Fault> {
    r.iterator()
        .and_then(|mut it| it.next().transpose())
        .map_err(|e| read_error(ch, path, e))
}

// VCFHeader supplies the names in sorted order. A difference in sample
// order alone is still an error even if both differences are empty.
fn unique(left: &VCFHeader, right: &VCFHeader) -> String {
    left.getSampleNamesInOrder()
        .unwrap_or_default()
        .iter()
        .filter(|name| !right.getGenotypeSamples().contains(name))
        .cloned()
        .collect::<Vec<_>>()
        .join(", ")
}

fn check<T: Transport>(
    ch: &mut Channel<T>,
    paths: &mut [JavaString],
    reorder: bool,
) -> Result<(), Fault> {
    let mut reader = open(ch, &paths[0])?;
    let header = reader.getFileHeader().clone();
    reader.close().map_err(unmapped)?;
    let Some(dict) = header.getSequenceDictionary().map_err(unmapped)? else {
        return Err(exception(ch, NPE, Some(NO_DICT.into())));
    };
    let cmp = VariantContextComparator::fromDictionary(&dict).map_err(|e| header_error(ch, e))?;
    if reorder {
        let mut keys = Vec::new();
        for path in paths.iter() {
            let mut r = open(ch, path)?;
            let key = first(ch, &mut r, path)?;
            if key.is_none() {
                log(
                    ch,
                    Level::Info,
                    &format!("No variant in {}", path.to_string_lossy()),
                )?;
            }
            r.close().map_err(unmapped)?;
            keys.push((key, path.clone()));
        }
        // Stable ordering, with empty files last. Propagate a missing
        // contig at comparison time.
        for i in 1..keys.len() {
            let mut j = i;
            while j > 0 {
                let before = match (&keys[j].0, &keys[j - 1].0) {
                    (None, _) => false,
                    (Some(_), None) => true,
                    (Some(a), Some(b)) => cmp.compare(a, b).map_err(|e| header_error(ch, e))? < 0,
                };
                if !before {
                    break;
                }
                keys.swap(j - 1, j);
                j -= 1;
            }
        }
        for (path, (_, p)) in paths.iter_mut().zip(keys) {
            *path = p;
        }
    }
    let mut previous: Option<(VariantContext, String)> = None;
    for path in paths.iter() {
        let name = path.to_string_lossy();
        let mut r = open(ch, path)?;
        let other = r.getFileHeader();
        let Some(d) = other.getSequenceDictionary().map_err(unmapped)? else {
            return Err(exception(
                ch,
                NPE,
                Some(r#"Cannot read field "mSequences" because "that" is null"#.into()),
            ));
        };
        if let Err(message) = dict.assertSameDictionary(&d) {
            log(
                ch,
                Level::Error,
                &format!("File #1: {}", paths[0].to_string_lossy()),
            )?;
            log(ch, Level::Error, &format!("File #2: {name}"))?;
            // AssertionError escapes Picard's catch(RuntimeException).
            return Err(unmapped(message));
        }
        if header.getGenotypeSamples() != other.getGenotypeSamples() {
            let msg = format!(
                "VCFs do not have identical sample lists. Samples unique to first file: [{}]. Samples unique to {name}: [{}].",
                unique(&header, other),
                unique(other, &header)
            );
            return Err(exception(ch, ARG, Some(msg)));
        }
        if let Some(vc) = first(ch, &mut r, path)? {
            if let Some((last, old)) = &previous
                && cmp.compare(last, &vc).map_err(|e| header_error(ch, e))? >= 0
            {
                let msg = format!(
                    "First record in file {name} is not after first record in previous file {old}"
                );
                return Err(exception(ch, ARG, Some(msg)));
            }
            previous = Some((vc, name));
        }
        r.close().map_err(unmapped)?;
    }
    Ok(())
}

fn gather<T: Transport>(
    ch: &mut Channel<T>,
    paths: &[JavaString],
    output: &JavaString,
    comments: Vec<VCFHeaderLine>,
    opts: &CommonArguments,
    dict: Option<ruhtsjdk::htsjdk::samtools::SAMSequenceDictionary>,
) -> Result<(), Fault> {
    let strict = opts.validation_stringency == "STRICT";
    let mut out = crate::helpers::hts_vcfindex::writer(ch, output, opts, dict)?;
    let result = (|| {
        let mut progress = Progress::new(ch, CLASS, 10000, "Processed")?;
        let mut last: Option<VariantContext> = None;
        let mut old = String::new();
        let mut first_header = None;
        for path in paths {
            let name = path.to_string_lossy();
            log(ch, Level::Debug, &format!("Gathering from file: {name}"))?;
            let mut reader = open(ch, path)?;
            let new_header = first_header
                .is_none()
                .then(|| reader.getFileHeader().clone());
            let mut it = reader.iterator().map_err(|e| read_error(ch, path, e))?;
            let mut head = it.next().transpose().map_err(|e| read_error(ch, path, e))?;
            if let Some(mut h) = new_header {
                for line in &comments {
                    h.addMetaDataLine(line.clone());
                }
                out.header(ch, &h)?;
                let cmp = h
                    .getVCFRecordComparator()
                    .map_err(|e| header_error(ch, e))?;
                first_header = Some((h, cmp));
            }
            let (header, cmp) = first_header
                .as_ref()
                .ok_or_else(|| Fault::Internal("no header".into()))?;
            if let (Some(prev), Some(vc)) = (&last, &head)
                && cmp.compare(vc, prev).map_err(|e| header_error(ch, e))? <= 0
            {
                let msg = format!(
                    "First variant in file {name} is at {}:{} but last variant in earlier file {old} is at {}:{}",
                    vc.getContig(),
                    vc.getStart(),
                    prev.getContig(),
                    prev.getStart()
                );
                return Err(exception(ch, ARG, Some(msg)));
            }
            // Picard's PeekableIterator advances before returning each row.
            while head.is_some() {
                let mut batch = Vec::new();
                let mut failure = None;
                while batch.len() < progress.remaining().min(512) {
                    let Some(vc) = head.take() else { break };
                    match it.next().transpose() {
                        Ok(next) => head = next,
                        Err(e) => {
                            failure = Some(e);
                            break;
                        }
                    }
                    batch.push(vc);
                }
                if let Some(vc) = batch.last() {
                    let n = batch.len();
                    let chrom = vc.getContig().to_owned();
                    let pos = vc.getStart();
                    if head.is_none() {
                        last = Some(vc.clone());
                    }
                    let mut rows = batch.into_iter().map(Ok);
                    if strict {
                        hts_vcf2::records(ch, path, &mut rows, header, &mut out, None)?;
                    } else {
                        hts_vcf::records(ch, path, &mut rows, header, &mut out, None, Ok)?;
                    }
                    progress.advance(ch, n, &chrom, pos)?;
                }
                if let Some(e) = failure {
                    return Err(read_error(ch, path, e));
                }
            }
            old = name;
            drop(it);
            reader.close().map_err(unmapped)?;
        }
        Ok(())
    })();
    out.finish(ch, result)
}

#[derive(Default)]
pub struct GatherVcfs;
impl<T: Transport> Program<T> for GatherVcfs {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        log(clp.ch, Level::Info, "Checking inputs.")?;
        let mut paths = hts_vcf2::inputs(clp, CLASS)?;
        let output = hts_vcf::file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let input = paths
            .first()
            .ok_or_else(|| Fault::Internal("empty INPUT".into()))?;
        let opts = common(clp)?;
        let dict = VCFFileReader::getSequenceDictionary(input.to_string_lossy())
            .map_err(|e| read_error(clp.ch, input, e))?;
        if opts.create_index && dict.is_none() {
            return Err(exception(
                clp.ch,
                "picard.PicardException",
                Some(
                    "In order to index the resulting VCF input VCFs must contain ##contig lines."
                        .into(),
                ),
            ));
        }
        log(
            clp.ch,
            Level::Info,
            "Checking file headers and first records to ensure compatibility.",
        )?;
        let Value::Bool(reorder) = field(clp, CLASS, "REORDER_INPUT_BY_FIRST_VARIANT")? else {
            return Err(Fault::Internal("missing reorder flag".into()));
        };
        let result = (|| {
            check(clp.ch, &mut paths, reorder)?;
            if output.to_string_lossy().ends_with(".vcf.gz")
                && paths
                    .iter()
                    .all(|p| p.to_string_lossy().ends_with(".vcf.gz"))
            {
                log(
                    clp.ch,
                    Level::Info,
                    "Gathering by copying gzip blocks. Will not be able to validate position non-overlap of files.",
                )?;
                if opts.create_index {
                    log(
                        clp.ch,
                        Level::Warning,
                        "Index creation not currently supported when gathering block compressed VCFs.",
                    )?;
                }
                use ruhtsjdk::htsjdk::samtools::util::BlockCompressedStreamConstants;
                use std::io::Write;
                let mut out = std::fs::File::create(output.to_string_lossy()).map_err(unmapped)?;
                for (i, path) in paths.iter().enumerate() {
                    let absolute = runtime::file_absolute_path(clp.ch, path)?;
                    log(clp.ch, Level::Info, &format!("Gathering {absolute}"))?;
                    crate::helpers::hts_vcfindex::copy_blocks(
                        clp.ch,
                        path,
                        &mut out,
                        i == 0,
                        opts.compression_level,
                    )?;
                }
                return out
                    .write_all(&BlockCompressedStreamConstants::EMPTY_GZIP_BLOCK)
                    .map_err(unmapped);
            }
            log(clp.ch, Level::Info, "Gathering by conventional means.")?;
            let comments = hts_vcf2::comments(clp, CLASS, "GatherVcfs.comment")?;
            gather(clp.ch, &paths, &output, comments, &opts, dict)
        })();
        match result {
            Ok(()) => Ok(0),
            Err(Fault::Thrown(t))
                if runtime::token_instanceof(clp.ch, t.id, "java.lang.RuntimeException")? =>
            {
                let msg = JavaString::of("There was a problem with gathering the INPUT.");
                runtime::log(
                    clp.ch,
                    CLASS,
                    Level::Error,
                    None,
                    &[Value::Str(msg), Value::Token(t.id)],
                )?;
                clp.ch.flush()?;
                let _ = std::fs::remove_file(output.to_string_lossy());
                runtime::token_release(clp.ch, t.id)?;
                Ok(1)
            }
            Err(f) => Err(f),
        }
    }
}
