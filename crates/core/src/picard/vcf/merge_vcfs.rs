//! Port of `picard/vcf/MergeVcfs.java` (owner: T05).

use crate::helpers::{
    hts_records::{common, exception},
    hts_vcf::{self, file, read_error, unmapped},
    hts_vcf2::{self, header_error},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::tribble::SimpleFeature;
use ruhtsjdk::htsjdk::variant::variantcontext::{VariantContext, VariantContextComparator};
use rupicard_boundary::{
    batch,
    channel::{Channel, Fault, Transport},
    wire::JavaString,
};
use rupicard_spi::{functions::PriorityOrder, runtime};
use std::{
    collections::{BTreeMap, VecDeque},
    io,
};

const CLASS: &str = "picard.vcf.MergeVcfs";
const REQUIRED: &str = "A sequence dictionary must be available (either through the input file or by setting it explicitly).";
const UNSORTED: &str = "The elements of the input Iterators are not sorted according to the comparator htsjdk.variant.variantcontext.VariantContextComparator";
const ARG: &str = "java.lang.IllegalArgumentException";

// VariantContextComparator only reads Locatable coordinates. Keep these
// across queue steps without cloning alleles, attributes or genotypes.
fn location(row: &VariantContext) -> SimpleFeature {
    SimpleFeature::new(row.getContig(), row.getStart(), row.getEnd())
}

// A buffer ends at EOF or at the first failed read. Report that failure
// only when HTSJDK's PeekableIterator would advance to it.
struct Source<'a, I> {
    path: &'a JavaString,
    stream: I,
    rows: VecDeque<VariantContext>,
    error: Option<io::Error>,
}

impl<I: Iterator<Item = io::Result<VariantContext>>> Source<'_, I> {
    fn fill<T: Transport>(&mut self, ch: &mut Channel<T>, limit: usize) -> Result<(), Fault> {
        if let Some(e) = self.error.take() {
            return Err(read_error(ch, self.path, e));
        }
        for row in self.stream.by_ref().take(limit) {
            match row {
                Ok(vc) => self.rows.push_back(vc),
                Err(e) => {
                    self.error = Some(e);
                    break;
                }
            }
        }
        if self.rows.is_empty()
            && let Some(e) = self.error.take()
        {
            return Err(read_error(ch, self.path, e));
        }
        Ok(())
    }

    fn keys(&self, ranks: &BTreeMap<String, i32>) -> Vec<(i32, i32)> {
        // A lone head can be returned without comparing its contig.
        // Before accepting a choice with competitors we check the real
        // comparator, including an unlisted contig, in Rust.
        self.rows
            .iter()
            .map(|v| {
                (
                    ranks.get(v.getContig()).copied().unwrap_or(-1),
                    v.getStart(),
                )
            })
            .collect()
    }
}

#[derive(Default)]
pub struct MergeVcfs;
impl<T: Transport> Program<T> for MergeVcfs {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let progress = hts_vcf::Progress::new(clp.ch, CLASS, 10000)?;
        let inputs = hts_vcf2::inputs(clp, CLASS)?;
        let output = file(clp, CLASS, "OUTPUT")?;
        let opts = common(clp)?;
        let strict = opts.validation_stringency == "STRICT";
        let mut comments = hts_vcf2::comments(clp, CLASS, "MergeVcfs.comment")?;
        let mut dict = hts_vcf2::dictionary(clp, CLASS)?;
        let mut readers = Vec::new();
        readers.resize_with(inputs.len(), || None);
        let mut streams = Vec::new();
        let mut headers = Vec::new();
        let mut samples = Vec::new();
        let mut comparator: Option<VariantContextComparator> = None;
        for (path, slot) in inputs.iter().zip(&mut readers) {
            let name = path.to_string_lossy();
            let reader = slot.insert(hts_vcf::Variants::open(clp.ch, path)?);
            let mut header = reader.header().clone();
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
        let mut queue = PriorityOrder::default();
        let result = (|| {
            let cmp = comparator.ok_or_else(|| Fault::Internal("no comparator".into()))?;
            let ranks = headers[0]
                .getContigLines()
                .into_iter()
                .map(|h| (h.getID().to_owned(), h.getContigIndex()))
                .collect::<BTreeMap<_, _>>();
            let header = hts_vcf2::merged(clp.ch, &mut headers, samples)?;
            out.header(clp.ch, &header)?;
            let var = std::env::var_os(batch::ENV);
            let req = batch::requested(&var.as_deref().into_iter().collect::<Vec<_>>())
                .map_err(Fault::Internal)?;
            let caps = batch::caps(req, runtime::memory(clp.ch)?.max as u64);
            let limit = caps.records.min(512).min(caps.bytes / 16).max(1) as usize;
            let chunk = (limit / streams.len()).clamp(1, 128);
            let mut sources = Vec::new();
            let mut first = None;
            let mut active = 0;
            for (i, stream) in streams.into_iter().enumerate() {
                let mut src = Source {
                    path: &inputs[i],
                    stream,
                    rows: VecDeque::new(),
                    error: None,
                };
                src.fill(clp.ch, chunk)?;
                if let Some(head) = src.rows.front() {
                    if let Some(other) = &first {
                        cmp.compare(head, other)
                            .map_err(|e| header_error(clp.ch, e))?;
                    } else {
                        first = Some(location(head));
                    }
                    queue.step(clp.ch, i, &src.keys(&ranks), 0)?;
                    active += 1;
                }
                sources.push(src);
            }
            drop(first);
            let mut order = VecDeque::new();
            let mut last = None;
            let mut refill: Option<(usize, Vec<(i32, i32)>)> = None;
            // MergingIterator polls, advances the winner, checks order
            // against the previous record, then offers the winner again.
            let next = |ch: &mut Channel<T>| {
                if order.is_empty() {
                    let (id, keys) = refill.take().unwrap_or_default();
                    order = VecDeque::from(queue.step(ch, id, &keys, limit)?);
                }
                let Some(id) = order.pop_front() else {
                    return Ok(None);
                };
                let src = sources
                    .get_mut(id)
                    .ok_or_else(|| Fault::Internal("invalid queue source".into()))?;
                let row = src
                    .rows
                    .pop_front()
                    .ok_or_else(|| Fault::Internal("empty queue source".into()))?;
                if src.rows.is_empty() {
                    src.fill(ch, chunk)?;
                    if src.rows.is_empty() {
                        active -= 1;
                    } else {
                        refill = Some((id, src.keys(&ranks)));
                    }
                }
                if let Some(prev) = &last
                    && cmp.compare(prev, &row).map_err(|e| header_error(ch, e))? > 0
                {
                    return Err(exception(
                        ch,
                        "java.lang.IllegalStateException",
                        Some(UNSORTED.into()),
                    ));
                }
                if active > 1
                    && let Some(head) = src.rows.front()
                    && !ranks.contains_key(head.getContig())
                {
                    cmp.compare(head, head).map_err(|e| header_error(ch, e))?;
                }
                last = Some(location(&row));
                Ok(Some(row))
            };
            hts_vcf::encode(clp.ch, next, &header, &mut out, Some(progress), |ch, vc| {
                if strict && let Some(s) = hts_vcf2::missing(&vc, &header)? {
                    return Err(throwable(
                        ch,
                        "java.lang.IllegalStateException",
                        Some(&s),
                        None,
                    ));
                }
                Ok((vc, Ok(())))
            })
        })();
        queue.release(clp.ch)?;
        out.finish(clp.ch, result)?;
        Ok(0)
    }
}
