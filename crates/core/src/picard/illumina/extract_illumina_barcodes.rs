//! Port of `picard/illumina/ExtractIlluminaBarcodes.java` (owner: T33C).

use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::{io::Write, path::Path};

use super::{
    barcode_extractor::Extractor,
    barcode_metric::{self, Metric},
};
use crate::helpers::{
    hts_fastq,
    hts_illumina::{EXTRACT, Lane, info, read, text},
    hts_records::{field, file},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.illumina.ExtractIlluminaBarcodes";

#[derive(Default)]
pub struct ExtractIlluminaBarcodes {
    metrics: Vec<Metric>,
}

pub(super) fn sheet<T: Transport>(
    clp: &mut Clp<'_, T>,
    path: &JavaString,
) -> Result<Vec<Metric>, Fault> {
    // Preflight bounds this to the three-column, single-index TSV.
    let data = read(clp.ch, Path::new(&path.to_string_lossy()))?;
    let data = std::str::from_utf8(&data).map_err(|e| Fault::Internal(e.to_string()))?;
    let mut rows = Vec::new();
    for line in data.lines().skip(1) {
        let fields: Vec<_> = line.split('\t').collect();
        let [sequence, name, library] = fields.as_slice() else {
            return Err(Fault::Internal("barcode sheet changed".into()));
        };
        if !sequence.bytes().all(|b| b == b'N') {
            rows.push(Metric {
                sequence: sequence.to_string(),
                name: name.to_string(),
                library: library.to_string(),
                ..Metric::default()
            });
        }
    }
    Ok(rows)
}

impl<T: Transport> Program<T> for ExtractIlluminaBarcodes {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let mut errors = Vec::new();
        if let Value::File(path) = field(clp, CLASS, "BARCODE_FILE")? {
            self.metrics = sheet(clp, &path)?;
        } else if let Value::List(list) = field(clp, CLASS, "BARCODE")? {
            for item in list {
                let Value::Str(s) = item else {
                    return Err(Fault::Internal("non-string barcode".into()));
                };
                let sequence = s.to_string_lossy();
                if self.metrics.iter().any(|m| m.sequence == sequence) {
                    errors.push(Some(JavaString::of(&format!(
                        "Barcode {sequence} specified more than once."
                    ))));
                } else {
                    self.metrics.push(Metric {
                        sequence,
                        ..Metric::default()
                    });
                }
            }
        }
        Ok((!errors.is_empty()).then_some(errors))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let metrics_file = JavaString::of(&file(clp, EXTRACT, "METRICS_FILE")?);
        bytes::assert_file_is_writable(clp.ch, &metrics_file)?;
        let out = match field(clp, CLASS, "OUTPUT_DIR")? {
            Value::File(path) => path.to_string_lossy(),
            Value::Null => file(clp, EXTRACT, "BASECALLS_DIR")?,
            _ => return Err(Fault::Internal("invalid OUTPUT_DIR".into())),
        };
        bytes::assert_directory_is_writable(clp.ch, &JavaString::of(&out))?;
        info(
            clp.ch,
            CLASS,
            "Processing with 1 PerTileBarcodeExtractor(s).",
        )?;
        let matcher = Extractor::new(clp, &self.metrics)?;
        let dual =
            hts_fastq::text(clp, EXTRACT, "READ_STRUCTURE")?.as_deref() == Some("25T8B8B25T");
        let len = if dual { 16 } else { 8 };
        let unmatched = self.metrics.len();
        self.metrics.push(Metric {
            sequence: "N".repeat(len),
            ..Metric::default()
        });
        let lane = Lane::new(&file(clp, EXTRACT, "BASECALLS_DIR")?)?;
        let mut failed = false;
        for &tile in &lane.tiles {
            let name = runtime::format(clp.ch, "s_1_%04d_barcode.txt", &[Value::Int(tile as i32)])?;
            let path = Path::new(&out).join(name.to_string_lossy());
            info(
                clp.ch,
                CLASS,
                &format!("Extracting barcodes for tile {tile}"),
            )?;
            let pf = lane.filter(clp.ch, tile)?;
            let calls = lane.cycles(clp.ch, tile, 26..=25 + len, pf.len())?;
            let mut writer = match IOUtil::openFileForBufferedWriting(&path) {
                Ok(w) => w,
                Err(_) => {
                    let fault = bytes::failed_io_util_open(
                        clp.ch,
                        &JavaString::of(&path.to_string_lossy()),
                        true,
                    );
                    let Fault::Thrown(token) = fault else {
                        return Err(fault);
                    };
                    runtime::log(
                        clp.ch,
                        CLASS,
                        runtime::Level::Error,
                        Some(token.id),
                        &[text(&format!("Error processing tile {tile}"))],
                    )?;
                    clp.ch.flush()?;
                    runtime::token_release(clp.ch, token.id)?;
                    failed = true;
                    continue;
                }
            };
            let io = |e: std::io::Error| Fault::Internal(format!("barcode writer: {e}"));
            for (index, pass) in pf.into_iter().enumerate() {
                let (bases, mut q) = calls.cluster(index);
                for (b, qualities) in bases
                    .as_chunks::<8>()
                    .0
                    .iter()
                    .zip(q.as_chunks_mut::<8>().0)
                {
                    crate::helpers::hts_illumina::eamss(b, qualities);
                }
                let hit = matcher.find(&self.metrics, &bases, &q);
                self.metrics[hit.index.unwrap_or(unmatched)]
                    .count(pass == 1, hit.index.map(|_| hit.distance));
                let flag = if hit.index.is_some() { "Y" } else { "N" };
                writer.write_all(&bases).map_err(io)?;
                writeln!(
                    writer,
                    "\t{flag}\t{}\t{}\t{}",
                    hit.label, hit.distance, hit.second
                )
                .map_err(io)?;
            }
            writer.flush().map_err(io)?;
            writer.get_mut().close().map_err(io)?;
        }
        info(
            clp.ch,
            CLASS,
            &format!("Processed {} tiles.", lane.tiles.len()),
        )?;
        if failed {
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Error,
                None,
                &[text(
                    "Abandoning metrics calculation because one or more PerTileBarcodeExtractors failed.",
                )],
            )?;
            return Ok(4);
        }
        barcode_metric::report(&self.metrics, dual).write(
            clp,
            &metrics_file,
            "picard.illumina.BarcodeMetric",
            barcode_metric::COLUMNS,
            "",
        )?;
        Ok(0)
    }
}
