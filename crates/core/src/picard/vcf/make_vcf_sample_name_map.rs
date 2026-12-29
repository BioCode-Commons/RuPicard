//! Port of `picard/vcf/MakeVcfSampleNameMap.java` (owner: T05).

use crate::helpers::hts_fingerprint::path_uri;
use crate::helpers::{exceptions, lifecycle, paths::display_uri};
use crate::picard::cmdline::command_line_program::{
    NativeResult, any_path, check_files_read_before,
};
use ruhtsjdk::htsjdk::{
    samtools::util::IOUtil,
    tribble::{AbstractFeatureReader, FeatureReader, TribbleException},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFCodec, VCFHeader},
    },
};
use rupicard_jdk::java::util::hash_map::JavaHashMap;
use std::{
    collections::HashMap,
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

type Reader = Box<dyn FeatureReader<Record = VariantContext, Header = Arc<VCFHeader>>>;

#[derive(Default)]
pub struct MakeVcfSampleNameMap;

#[allow(non_snake_case)]
impl MakeVcfSampleNameMap {
    pub fn doWork(inputs: Vec<&str>, output: &str) -> NativeResult<i32> {
        IOUtil::assertFileIsWritable(output)?;
        let count = inputs.len();
        let mut path_to_name =
            JavaHashMap::with_initial_capacity(i32::try_from(count)?).map_err(|e| e.to_string())?;
        let mut name_to_path = HashMap::with_capacity(count);
        for original in inputs {
            let path = Self::getVariantPath(original)?;
            let header = Self::getHeaderFromPath(&path)?;
            let n = header.getNGenotypeSamples();
            if n != 1 {
                return Err(exceptions::error("picard.PicardException", format!("Input: {original} was expected to contain a single sample but actually contained {n} samples.")).into());
            }
            if Path::new(output).exists() {
                check_files_read_before(&[path.to_str().ok_or("Non-UTF8 file name")?], output)?;
            }
            let sample = &header.getGenotypeSamples()[0];
            // Keep the caller's spelling, including a file URI.
            path_to_name.put(original, sample.clone());
            if let Some(previous) = name_to_path.insert(sample.clone(), original) {
                lifecycle::log("MakeVcfSampleNameMap").warnLazy(|| format!(
                    "Duplicate sample: {sample}. Sample was found in both {previous} and in {original}"
                ));
            }
        }
        // Files.write emits plain UTF-8 lines even if OUTPUT ends with .gz.
        let write = || -> io::Result<()> {
            let mut output = BufWriter::new(File::create(output)?);
            for (path, sample) in &path_to_name {
                writeln!(output, "{path}\t{sample}")?;
            }
            output.flush()
        };
        write().map_err(|e| {
            exceptions::error(
                "picard.PicardException",
                format!("Error while writing output: {e}"),
            )
        })?;
        Ok(0)
    }

    fn getVariantPath(raw: &str) -> NativeResult<PathBuf> {
        match any_path(raw) {
            Err(e) if exceptions::is_subclass(e.className(), "java.io.IOException") => {
                Err(exceptions::error(
                    "picard.PicardException",
                    format!("Error while converting input {raw} to Path: {e}"),
                )
                .into())
            }
            other => Ok(other?),
        }
    }

    fn getHeaderFromPath(path: &Path) -> NativeResult<Arc<VCFHeader>> {
        let mut reader = Self::getReaderFromPath(path)?;
        let header = reader.getHeader().cloned();
        let closed = reader.close();
        let Some(header) = header else {
            return Err(exceptions::error(
                "picard.PicardException",
                format!("Null header found in {}.", display_uri(path)),
            )
            .into());
        };
        if let Err(e) = closed {
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "Error while reading VCF header from {}: {e}",
                    display_uri(path)
                ),
            )
            .into());
        }
        Ok(header)
    }

    fn getReaderFromPath(path: &Path) -> NativeResult<Reader> {
        // Picard always uses the text codec here, even for a .bcf suffix.
        // No record iterator is opened for this header-only operation.
        let uri = path_uri(path)?;
        match AbstractFeatureReader::getFeatureReaderWithOptions(&uri, None, VCFCodec::new(), false)
        {
            Ok(reader) => Ok(reader),
            Err(e)
                if e.get_ref()
                    .is_some_and(|cause| cause.is::<TribbleException>()) =>
            {
                let text = format!("Failed to create reader from {uri}");
                Err(exceptions::caused(exceptions::picard_error(text), e).into())
            }
            Err(e) => {
                let text = format!("Error while reading VCF header from {uri}");
                Err(exceptions::caused(exceptions::picard_error(text), e).into())
            }
        }
    }
}
