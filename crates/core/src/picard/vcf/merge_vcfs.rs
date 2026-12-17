//! Port of `picard/vcf/MergeVcfs.java` (owner: T05).

use crate::helpers::{
    hts_records::{common, exception},
    hts_vcf::{self, file, read_error, unmapped},
    hts_vcf2::{self, header_error},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use ruhtsjdk::htsjdk::variant::{
    variantcontext::{VariantContext, VariantContextComparator},
    vcf::{VCFFileReader, VCFHeaderLineError, VCFReader},
};
use rupicard_boundary::channel::{Fault, Transport};
use std::io;

const CLASS: &str = "picard.vcf.MergeVcfs";
const REQUIRED: &str = "A sequence dictionary must be available (either through the input file or by setting it explicitly).";
const UNSORTED: &str = "The elements of the input Iterators are not sorted according to the comparator htsjdk.variant.variantcontext.VariantContextComparator";
const ARG: &str = "java.lang.IllegalArgumentException";

enum MergeError {
    Read(usize, io::Error),
    Compare(VCFHeaderLineError),
    Unsorted,
}

// Picard uses a PeekableIterator per input. In two-input stock runs a tie
// goes to the waiting input, initially the first. In particular, a run of
// equal positions alternates. Larger merges have a separate stock route.
fn merge<I: Iterator<Item = io::Result<VariantContext>>>(
    mut streams: Vec<I>,
    cmp: VariantContextComparator,
) -> impl Iterator<Item = Result<VariantContext, MergeError>> {
    let mut heads = [None, None];
    let mut first = true;
    let mut waiting = 0;
    let mut last = None;
    std::iter::from_fn(move || {
        let next = (|| {
            if first {
                for (i, stream) in streams.iter_mut().enumerate() {
                    heads[i] = stream
                        .next()
                        .transpose()
                        .map_err(|e| MergeError::Read(i, e))?;
                }
                first = false;
            }
            let i = match (&heads[0], &heads[1]) {
                (None, None) => return Ok(None),
                (Some(_), None) => 0,
                (None, Some(_)) => 1,
                (Some(a), Some(b)) => match cmp.compare(a, b).map_err(MergeError::Compare)?.cmp(&0)
                {
                    std::cmp::Ordering::Less => 0,
                    std::cmp::Ordering::Greater => 1,
                    std::cmp::Ordering::Equal => waiting,
                },
            };
            let vc = heads[i].take().expect("selected a nonempty stream");
            heads[i] = streams[i]
                .next()
                .transpose()
                .map_err(|e| MergeError::Read(i, e))?;
            if let Some(prev) = &last
                && cmp.compare(prev, &vc).map_err(MergeError::Compare)? > 0
            {
                return Err(MergeError::Unsorted);
            }
            waiting = 1 - i;
            last = Some(vc.clone());
            Ok(Some(vc))
        })();
        next.transpose()
    })
}

#[derive(Default)]
pub struct MergeVcfs;
impl<T: Transport> Program<T> for MergeVcfs {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let progress = hts_vcf::Progress::new(clp.ch, CLASS, 10000)?;
        let inputs = hts_vcf2::inputs(clp, CLASS)?;
        if !(1..=2).contains(&inputs.len()) {
            return Err(Fault::Internal("unsupported input count".into()));
        }
        let output = file(clp, CLASS, "OUTPUT")?;
        let opts = common(clp)?;
        let strict = opts.validation_stringency == "STRICT";
        let mut comments = hts_vcf2::comments(clp, CLASS, "MergeVcfs.comment")?;
        let mut dict = hts_vcf2::dictionary(clp, CLASS)?;
        let mut readers = [None, None];
        let mut streams = Vec::new();
        let mut headers = Vec::new();
        let mut samples = Vec::new();
        let mut comparator: Option<VariantContextComparator> = None;
        for (path, slot) in inputs.iter().zip(&mut readers) {
            let name = path.to_string_lossy();
            let reader = slot.insert(
                VCFFileReader::withRequirement(&name, false)
                    .map_err(|e| read_error(clp.ch, path, e))?,
            );
            let mut header = reader.getFileHeader().clone();
            if header.getContigLines().is_empty() {
                let Some(ref dictionary) = dict else {
                    return Err(exception(clp.ch, ARG, Some(REQUIRED.into())));
                };
                header.setSequenceDictionary(dictionary).map_err(unmapped)?;
            }
            if let Some(ref cmp) = comparator {
                if !cmp.isCompatible(header.getContigLines()) {
                    return Err(exception(
                        clp.ch,
                        ARG,
                        Some(format!(
                            "The contig entries in input path {name} are not compatible with the others."
                        )),
                    ));
                }
            } else {
                comparator = Some(
                    header
                        .getVCFRecordComparator()
                        .map_err(|e| header_error(clp.ch, e))?,
                );
            }
            if dict.is_none() {
                dict = header.getSequenceDictionary().map_err(unmapped)?;
            }
            let names = header.getSampleNamesInOrder().unwrap_or_default();
            if samples.is_empty() {
                samples.extend_from_slice(names);
            } else if samples != names {
                return Err(exception(
                    clp.ch,
                    ARG,
                    Some(format!(
                        "Input path {name} has sample entries that don't match the other files."
                    )),
                ));
            }
            for line in comments.drain(..) {
                header.addMetaDataLine(line);
            }
            headers.push(header);
            streams.push(reader.iterator().map_err(|e| read_error(clp.ch, path, e))?);
        }
        if opts.create_index && dict.is_none() {
            return Err(exception(
                clp.ch,
                "picard.PicardException",
                Some(format!("Index creation failed. {REQUIRED}")),
            ));
        }
        let mut out = crate::helpers::hts_vcfindex::writer(clp.ch, &output, &opts, dict)?;
        let result = (|| {
            let header = hts_vcf2::merged(clp.ch, &mut headers, samples)?;
            out.header(clp.ch, &header)?;
            let mut failed = None;
            let mut records = merge(
                streams,
                comparator.ok_or_else(|| Fault::Internal("no comparator".into()))?,
            )
            .map_while(|r| match r {
                Ok(vc) => Some(Ok(vc)),
                Err(e) => {
                    failed = Some(e);
                    None
                }
            });
            if strict {
                hts_vcf2::records(
                    clp.ch,
                    &inputs[0],
                    &mut records,
                    &header,
                    &mut out,
                    Some(progress),
                )?;
            } else {
                hts_vcf::records(
                    clp.ch,
                    &inputs[0],
                    &mut records,
                    &header,
                    &mut out,
                    Some(progress),
                    Ok,
                )?;
            }
            drop(records);
            match failed {
                None => Ok(()),
                Some(MergeError::Read(i, e)) => Err(read_error(clp.ch, &inputs[i], e)),
                Some(MergeError::Compare(e)) => Err(header_error(clp.ch, e)),
                Some(MergeError::Unsorted) => Err(exception(
                    clp.ch,
                    "java.lang.IllegalStateException",
                    Some(UNSORTED.into()),
                )),
            }
        })();
        out.finish(clp.ch, result)?;
        Ok(0)
    }
}
