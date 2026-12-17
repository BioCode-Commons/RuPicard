//! Port of `picard/vcf/SplitVcfs.java` (owner: T05).

use crate::helpers::{hts_records, hts_vcf, hts_vcf2, hts_vcfindex};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::variant::vcf::{VCFFileReader, VCFReader};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;

const CLASS: &str = "picard.vcf.SplitVcfs";
#[derive(Default)]
pub struct SplitVcfs;

impl<T: Transport> Program<T> for SplitVcfs {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let Value::HtsPath { raw, .. } = hts_records::field(clp, CLASS, "INPUT")? else {
            return Err(Fault::Internal("missing INPUT".into()));
        };
        let input = PicardHtsPath::new(raw).to_file(clp.ch)?;
        let snps = hts_vcf::file(clp, CLASS, "SNP_OUTPUT")?;
        let indels = hts_vcf::file(clp, CLASS, "INDEL_OUTPUT")?;
        let Value::Bool(strict) = hts_records::field(clp, CLASS, "STRICT")? else {
            return Err(Fault::Internal("missing STRICT".into()));
        };
        let mut progress = hts_vcf2::Progress::new(clp.ch, CLASS, 10000, "Processed")?;
        let mut reader = VCFFileReader::withRequirement(input.to_string_lossy(), false)
            .map_err(|e| hts_vcf::read_error(clp.ch, &input, e))?;
        let header = &reader.getFileHeader().clone();
        // The reference dictionary is read even without indexing. Neither
        // output header is replaced with it.
        let opts = hts_records::common(clp)?;
        let dict = match hts_vcf2::dictionary(clp, CLASS)? {
            Some(d) => Some(d),
            None => header.getSequenceDictionary().map_err(hts_vcf::unmapped)?,
        };
        if opts.create_index && dict.is_none() {
            return Err(hts_records::exception(
                clp.ch,
                "picard.PicardException",
                Some("A sequence dictionary must be available (either through the input file or by setting it explicitly) when creating indexed output.".into()),
            ));
        }
        let mut snp = hts_vcfindex::writer(clp.ch, &snps, &opts, dict.clone())?;
        let mut indel = match hts_vcfindex::writer(clp.ch, &indels, &opts, dict) {
            Ok(indel) => indel,
            Err(e) => return snp.finish(clp.ch, Err(e)).map(|()| 0),
        };
        let result = (|| {
            snp.header(clp.ch, header)?;
            indel.header(clp.ch, header)?;
            let mut skipped = 0i32;
            let mut it = reader
                .iterator()
                .map_err(|e| hts_vcf::read_error(clp.ch, &input, e))?
                .peekable();
            // Keep consecutive rows for the same writer together, stopping at
            // progress boundaries. Neither stream can overtake the other.
            while let Some(row) = it.next() {
                let vc = row.map_err(|e| hts_vcf::read_error(clp.ch, &input, e))?;
                let indel_row = vc.isIndel();
                let mut chrom = vc.getContig().to_owned();
                let mut pos = vc.getStart();
                let mut n = 1;
                if indel_row || vc.isSNP() {
                    let out = if indel_row { &mut indel } else { &mut snp };
                    let mut rows = vec![Ok(vc)];
                    while rows.len() < 512
                        && rows.len() < progress.remaining()
                        && it.peek().is_some_and(|r| {
                            r.as_ref()
                                .is_ok_and(|v| if indel_row { v.isIndel() } else { v.isSNP() })
                        })
                    {
                        let Some(Ok(next)) = it.next() else {
                            unreachable!()
                        };
                        chrom.clear();
                        chrom.push_str(next.getContig());
                        pos = next.getStart();
                        rows.push(Ok(next));
                    }
                    n = rows.len();
                    hts_vcf2::records(clp.ch, &input, &mut rows.into_iter(), header, out, None)?;
                } else if strict {
                    let msg = JavaString::of(&format!("Found a record with type {}", vc.getType()));
                    return Err(throwable(
                        clp.ch,
                        "java.lang.IllegalStateException",
                        Some(&msg),
                        None,
                    ));
                } else {
                    skipped = skipped.wrapping_add(1);
                }
                progress.advance(clp.ch, n, &chrom, pos)?;
            }
            if skipped > 0 {
                let text = JavaString::of(&format!(
                    "Found {skipped} records that didn't match SNP or INDEL"
                ));
                runtime::log(
                    clp.ch,
                    CLASS,
                    runtime::Level::Debug,
                    None,
                    &[Value::Str(text)],
                )?;
            }
            drop(it);
            reader
                .close()
                .map_err(|e| hts_vcf::read_error(clp.ch, &input, e))
        })();
        let result = snp.finish(clp.ch, result);
        indel.finish(clp.ch, result)?;
        Ok(0)
    }
}
