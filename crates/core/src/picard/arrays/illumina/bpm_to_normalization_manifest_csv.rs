//! Port of `picard/arrays/illumina/BpmToNormalizationManifestCsv.java` (owner: T32B).

use super::{
    illumina_bpm_file::{self, Locus},
    infinium_data_file::{self as data, Error, Input},
    infinium_egt_file,
};
use crate::{
    helpers::hts_vcf::file,
    picard::cmdline::command_line_program::{Clp, Program},
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

const CLASS: &str = "picard.arrays.illumina.BpmToNormalizationManifestCsv";
#[derive(Default)]
pub struct BpmToNormalizationManifestCsv;

fn write_csv<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    loci: &[Locus],
    scores: &[f32],
) -> Result<(), Fault> {
    let file = File::create(path.to_string_lossy()).map_err(|_| {
        bytes::write_text(ch, bytes::Write::BufferedWriter, path, &[])
            .err()
            .unwrap_or_else(|| Fault::Internal("CSV opened after native failure".into()))
    })?;
    let mut out = BufWriter::new(file);
    let io = |e| Fault::Internal(format!("CSV write failed: {e}"));
    writeln!(
        out,
        "Index,Name,Chromosome,Position,GenTrain Score,SNP,ILMN Strand,Customer Strand,NormID"
    )
    .map_err(io)?;
    for block in loci[..scores.len().min(loci.len())].chunks(256) {
        let values: Vec<_> = block
            .iter()
            .map(|l| scores[l.index as usize] as f64)
            .collect();
        let scores = runtime::decimal_batch(ch, "0.0000", &values)?;
        let mut args = Vec::with_capacity(block.len() * 9);
        for (l, score) in block.iter().zip(scores) {
            args.extend([
                Value::Int(l.index + 1),
                Value::str(&l.name),
                Value::str(&l.chrom),
                Value::Int(l.position),
                Value::Str(score),
                Value::str(&l.snp),
                Value::str(&l.strand),
                Value::str(&l.customer),
                Value::Int(l.norm),
            ]);
        }
        let text = runtime::format(
            ch,
            &"%d,%s,%s,%d,%s,%s,%s,%s,%d%n".repeat(block.len()),
            &args,
        )?;
        out.write_all(text.to_string_lossy().as_bytes())
            .map_err(io)?;
    }
    out.flush().map_err(io)?;
    if scores.len() < loci.len() {
        return Err(Error::Bounds(scores.len() as i32, scores.len()).fault(ch));
    }
    Ok(())
}

impl<T: Transport> Program<T> for BpmToNormalizationManifestCsv {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let cluster = file(clp, CLASS, "CLUSTER_FILE")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        let ch = &mut *clp.ch;
        bytes::assert_file_is_readable(ch, &input)?;
        bytes::assert_file_is_readable(ch, &cluster)?;
        bytes::assert_file_is_writable(ch, &output)?;
        let result = data::read(ch, &cluster)
            .and_then(|b| infinium_egt_file::scores(Input(&b)).map_err(|e| e.fault(ch)));
        let scores = data::wrap_io(ch, &cluster, "reading cluster", result)?;
        let loci = illumina_bpm_file::load(ch, &input)?;
        let result = write_csv(ch, &output, &loci, &scores);
        data::wrap_io(ch, &output, "writing bpm.csv", result)?;
        Ok(0)
    }
}
