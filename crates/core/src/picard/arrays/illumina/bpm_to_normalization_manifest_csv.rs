//! Port of picard.arrays.illumina.BpmToNormalizationManifestCsv.
#![allow(non_snake_case)]

use super::{illumina_bpm_file::IlluminaBPMFile, infinium_egt_file::InfiniumEGTFile};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use std::{
    fs::File,
    io::{BufWriter, Write},
    path::absolute,
};

pub struct BpmToNormalizationManifestCsv;

fn io_context<T>(result: NativeResult<T>, action: &str, path: &str) -> NativeResult<T> {
    result.map_err(|error| {
        if error.is::<std::io::Error>() || error.to_string().starts_with("java.io.") {
            let path = absolute(path).unwrap_or_else(|_| path.into());
            format!(
                "picard.PicardException: Error {action} file '{}'\nCaused by: {error}",
                path.display()
            )
            .into()
        } else {
            error
        }
    })
}

fn score(value: f32) -> String {
    match value {
        f32::INFINITY => "∞".into(),
        f32::NEG_INFINITY => "-∞".into(),
        // DecimalFormat expands the significant digits of the widened double.
        // Beyond 2^53 its shortest representation can omit low integer digits.
        x if x.is_finite() && f64::from(x.abs()) >= 9_007_199_254_740_992.0 => {
            let text = rupicard_jdk::java::lang::double::toString(f64::from(x.abs()));
            let (mantissa, exponent) = text.split_once('E').expect("large finite double");
            let width = exponent.parse::<usize>().expect("positive exponent") + 1;
            let digits = mantissa.replace('.', "");
            let sign = if x.is_sign_negative() { "-" } else { "" };
            format!("{sign}{digits:0<width$}.0000")
        }
        _ => format!("{:.4}", f64::from(value)),
    }
}

impl BpmToNormalizationManifestCsv {
    pub fn doWork(input: &str, cluster_file: &str, output: &str) -> NativeResult<i32> {
        for path in [input, cluster_file] {
            IOUtil::assertFileIsReadable(path).map_err(|e| format!("{}: {e}", e.className()))?;
        }
        IOUtil::assertFileIsWritable(output).map_err(|e| format!("{}: {e}", e.className()))?;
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
                    return Err(format!("java.lang.ArrayIndexOutOfBoundsException: Index {} out of bounds for length {}",locus.index,clusters.totalScore.len()).into());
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
