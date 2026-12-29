//! Port of picard.arrays.illumina.BpmToNormalizationManifestCsv.
#![allow(non_snake_case)]

use super::{illumina_bpm_file::IlluminaBPMFile, infinium_egt_file::InfiniumEGTFile};
use crate::helpers::exceptions;
use crate::helpers::{exceptions::caused, exceptions::picard_error};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::text::decimal_format::{self, DecimalFormat, with_pattern};
use std::sync::LazyLock;
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::absolute,
};

pub struct BpmToNormalizationManifestCsv;

fn io_context<T>(result: NativeResult<T>, action: &str, path: &str) -> NativeResult<T> {
    result.map_err(|error| {
        if exceptions::is_instance(&*error, "java.io.IOException") {
            let path = absolute(path).unwrap_or_else(|_| path.into());
            caused(
                picard_error(format!("Error {action} file '{}'", path.display())),
                error,
            )
            .into()
        } else {
            error
        }
    })
}

/// `new DecimalFormat("0.0000")`
static SCORE_FORMAT: LazyLock<DecimalFormat> = LazyLock::new(|| with_pattern("0.0000"));

fn score(value: f32) -> String {
    decimal_format::format(&SCORE_FORMAT, f64::from(value))
}

impl BpmToNormalizationManifestCsv {
    pub fn doWork(input: &str, cluster_file: &str, output: &str) -> NativeResult<i32> {
        for path in [input, cluster_file] {
            IOUtil::assertFileIsReadable(path)?;
        }
        IOUtil::assertFileIsWritable(output)?;
        let clusters = io_context(
            InfiniumEGTFile::new(cluster_file),
            "reading cluster",
            cluster_file,
        )?;
        let manifest = io_context(IlluminaBPMFile::new(input), "reading bpm", input)?;
        let write = || -> NativeResult<()> {
            let mut writer = BufWriter::new(File::create(output)?);
            writeln!(
                writer,
                "Index,Name,Chromosome,Position,GenTrain Score,SNP,ILMN Strand,Customer Strand,NormID"
            )?;
            for locus in manifest.getLocusEntries() {
                // Picard indexes by manifest position even if the EGT names disagree.
                let Some(&value) = clusters.totalScore.get(locus.index as usize) else {
                    // Java closes the writer on a failed lookup, preserving earlier rows.
                    let _ = writer.flush();
                    return Err(exceptions::error(
                        "java.lang.ArrayIndexOutOfBoundsException",
                        format!(
                            "Index {} out of bounds for length {}",
                            locus.index,
                            clusters.totalScore.len()
                        ),
                    )
                    .into());
                };
                writeln!(
                    writer,
                    "{},{},{},{},{},{},{},{},{}",
                    locus.index + 1,
                    locus.name,
                    locus.chrom,
                    locus.mapInfo,
                    score(value),
                    locus.snp,
                    locus.ilmnStrand,
                    locus.customerStrand,
                    locus.normalizationId
                )?;
            }
            writer.flush()?;
            Ok(())
        };
        io_context(write(), "writing bpm.csv", output)?;
        Ok(0)
    }
}
