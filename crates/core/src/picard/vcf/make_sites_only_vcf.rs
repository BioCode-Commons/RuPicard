//! Port of `picard/vcf/MakeSitesOnlyVcf.java` (owner: T05).

use ruhtsjdk::htsjdk::variant::{variantcontext::VariantContextBuilder, vcf::VCFHeader};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::arguments::{self, Target};
use rupicard_spi::bytes;

use crate::helpers::hts_vcf::{self, Progress, file, read_error, unmapped};
use crate::helpers::{hts_records, hts_vcfindex};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.vcf.MakeSitesOnlyVcf";

#[derive(Default)]
pub struct MakeSitesOnlyVcf;

impl<T: Transport> Program<T> for MakeSitesOnlyVcf {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let mut reader = hts_vcf::input(clp, &input, false, true)?;
        let metadata = VCFHeader::fromMetaData(
            reader
                .getHeader()
                .ok_or_else(|| Fault::Internal("missing VCF header".into()))?
                .getMetaDataInInputOrder(),
        );
        let opts = hts_records::common(clp)?;
        let dict = metadata.getSequenceDictionary().map_err(unmapped)?;
        if opts.create_index && dict.is_none() {
            return Err(hts_records::exception(
                clp.ch, "picard.PicardException",
                Some("A sequence dictionary must be available (either through the input file or by setting it explicitly) when creating indexed output.".into()),
            ));
        }
        let progress = Progress::new(clp.ch, CLASS, 10_000)?;
        let mut out = hts_vcfindex::writer(clp.ch, &output, &opts, dict)?;
        // Barclay populated Picard's TreeSet. Keep its order including names
        // absent from the input, just as the header constructor does.
        let Value::List(names) =
            arguments::field_get(clp.ch, Target::Object(clp.carrier), CLASS, "SAMPLE")?
        else {
            return Err(Fault::Internal("missing SAMPLE collection".into()));
        };
        let samples = names
            .into_iter()
            .map(|n| match n {
                Value::Str(s) => Ok(s.to_string_lossy()),
                _ => Err(Fault::Internal("non-string sample".into())),
            })
            .collect::<Result<Vec<_>, _>>()?;
        let header =
            VCFHeader::fromMetaDataAndSamples(metadata.getMetaDataInInputOrder(), samples.clone())
                .map_err(unmapped)?;
        let result = (|| {
            out.header(clp.ch, &header)?;
            let mut it = reader
                .iterator()
                .map_err(|e| read_error(clp.ch, &input, e))?;
            hts_vcf::ordered_records(
                clp.ch,
                &input,
                &mut it,
                &header,
                &mut out,
                Some(progress),
                |vc| {
                    // An already sites-only record has the original annotations
                    // and an empty subset. Keep the owned, validated record.
                    if !vc.hasGenotypes() && !vc.getGenotypes().isLazyWithData() {
                        return Ok(vc);
                    }
                    let mut builder = VariantContextBuilder::fromVariant(&vc);
                    let kept = vc
                        .getGenotypes()
                        .subsetToSamples(samples.iter())
                        .map_err(unmapped)?;
                    builder
                        .alleles(vc.getAlleles().to_vec())
                        .genotypes(kept)
                        .make()
                        .map_err(unmapped)
                },
            )?;
            it.close();
            drop(it);
            reader.close().map_err(|e| read_error(clp.ch, &input, e))
        })();
        out.finish(clp.ch, result).map(|()| 0)
    }
}
