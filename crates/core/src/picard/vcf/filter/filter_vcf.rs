//! Port of `picard/vcf/filter/FilterVcf.java` (owner: T28).

use super::filter_applying_variant_iterator::Filters;
use crate::{
    helpers::{
        hts_records::field,
        hts_vcf::{self, file, read_error, unmapped},
        hts_vcf2::output,
        hts_vcf3::Progress,
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        picard_exception::picard_exception,
    },
};
use ruhtsjdk::htsjdk::variant::vcf::{
    VCFFileReader, VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeaderLineCount, VCFHeaderLineType,
    VCFReader,
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::bytes;

const CLASS: &str = "picard.vcf.filter.FilterVcf";
#[derive(Default)]
pub struct FilterVcf;
impl<T: Transport> Program<T> for FilterVcf {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let mut progress = Progress::new(clp.ch, CLASS, 100_000, "Processed", "Variants")?;
        let input = file(clp, CLASS, "INPUT")?;
        let path = file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &path)?;
        let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
            .map_err(|e| read_error(clp.ch, &input, e))?;
        let (
            Value::Double(ab),
            Value::Int(min_dp),
            Value::Int(min_gq),
            Value::Double(fs),
            Value::Double(qd),
        ) = (
            field(clp, CLASS, "MIN_AB")?,
            field(clp, CLASS, "MIN_DP")?,
            field(clp, CLASS, "MIN_GQ")?,
            field(clp, CLASS, "MAX_FS")?,
            field(clp, CLASS, "MIN_QD")?,
        )
        else {
            return Err(Fault::Internal("invalid filter arguments".into()));
        };
        let filters = Filters {
            min_ab: f64::from_bits(ab),
            min_dp,
            min_gq,
            max_fs: f64::from_bits(fs),
            min_qd: f64::from_bits(qd),
        };
        let mut header = reader.getFileHeader().clone();
        let mut rows = reader
            .iterator()
            .map_err(|e| read_error(clp.ch, &input, e))?;
        // Picard requires a dictionary for .vcf even with CREATE_INDEX=false.
        if header.getSequenceDictionary().map_err(unmapped)?.is_none() {
            return Err(picard_exception(
                clp.ch,
                &JavaString::of(
                    "The input vcf must have a sequence dictionary in order to create indexed vcf or bcfs.",
                ),
            ));
        }
        let mut out = output(clp.ch, &path)?;
        header.addMetaDataLine(
            VCFFilterHeaderLine::new(
                "AllGtsFiltered",
                "Site filtered out because all genotypes are filtered out.",
            )
            .map_err(unmapped)?,
        );
        header.addMetaDataLine(
            VCFFormatHeaderLine::new(
                "FT",
                VCFHeaderLineCount::UNBOUNDED,
                VCFHeaderLineType::String,
                "Genotype filters.",
            )
            .map_err(unmapped)?,
        );
        for (id, description) in [
            (
                "AlleleBalance",
                "Heterozygote allele balance below required threshold.",
            ),
            (
                "StrandBias",
                "Site exhibits excessive allele/strand correlation.",
            ),
            ("LowQD", "Site exhibits QD value below a hard limit."),
        ] {
            header.addMetaDataLine(VCFFilterHeaderLine::new(id, description).map_err(unmapped)?);
        }
        let ch = &mut *clp.ch;
        let result: Result<(), Fault> = (|| {
            hts_vcf::write_header(&mut out, &header)?;
            loop {
                let mut batch = Vec::with_capacity(512);
                let result = (|| {
                    for _ in 0..512 {
                        let Some(row) = rows.next() else {
                            return Ok(true);
                        };
                        let vc = row.map_err(|e| read_error(ch, &input, e))?;
                        let v = filters.apply(ch, vc)?;
                        progress.record(ch, v.getContig(), v.getStart())?;
                        batch.push(Ok(v));
                    }
                    Ok::<_, Fault>(false)
                })();
                hts_vcf::records(
                    ch,
                    &input,
                    &mut batch.into_iter(),
                    &header,
                    &mut out,
                    None,
                    Ok,
                )?;
                if result? {
                    break;
                }
            }
            Ok(())
        })();
        // FilterVcf closes the writer in finally, including after a bad row.
        out.finish(ch, Ok(()))?;
        drop(rows);
        reader.close().map_err(|e| read_error(ch, &input, e))?;
        result?;
        Ok(0)
    }
}
