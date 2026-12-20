//! Port of `picard/sam/SamAlignmentMerger.java` (owner: T20).
use super::{
    abstract_alignment_merger::{AbstractAlignmentMerger, CLASS, mates, transfer},
    merge_bam_alignment::{MERGER, Options, log},
    multi_hit_aligned_read_iterator::Groups,
};
use crate::helpers::{
    hts_records as hts,
    hts_records2::{record_error, sam_error},
    hts_records3::Progress,
    hts_sort::{Sorter, info},
};
use ruhtsjdk::htsjdk::samtools::{
    MergingSamRecordIterator, SAMFileHeader, SAMRecord as Read, SAMRecordQueryNameComparator,
    SAMSequenceDictionary as Dictionary, SAMSequenceRecord, SAMTagValue, SamFileHeaderMerger,
    SamPairUtil, SamReader, SortOrder, reference::ReferenceSequenceFileWalker,
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    functions::{Container, JavaRandom, Key, Order, Step},
    runtime::Level,
};
use std::sync::Arc;

fn bad<T: Transport>(ch: &mut Channel<T>, message: String) -> Fault {
    hts::exception(ch, "java.lang.IllegalArgumentException", Some(message))
}
fn picard<T: Transport>(ch: &mut Channel<T>, message: String) -> Fault {
    hts::exception(ch, "picard.PicardException", Some(message))
}

// SAMSequenceDictionary.mergeDictionaries visits each union in HashSet order.
fn dictionary<T: Transport>(
    ch: &mut Channel<T>,
    first: &Dictionary,
    second: &Dictionary,
) -> Result<Dictionary, Fault> {
    let caps = hts::order_caps(ch)?;
    let (a, b) = (first.getSequences(), second.getSequences());
    if !a
        .iter()
        .map(SAMSequenceRecord::getSequenceName)
        .eq(b.iter().map(SAMSequenceRecord::getSequenceName))
    {
        return Dictionary::mergeDictionaries(
            first,
            second,
            Dictionary::DEFAULT_DICTIONARY_EQUAL_TAG,
        )
        .map_err(|e| bad(ch, e));
    }
    let mut output = Dictionary::new();
    for (left, right) in a.iter().zip(b) {
        let name = left.getSequenceName().unwrap_or_default();
        let (x, y) = (left.getSequenceLength(), right.getSequenceLength());
        let mut seq = SAMSequenceRecord::new(name, if x == 0 { y } else { x })
            .map_err(|e| sam_error(ch, &e))?;
        let tags: Vec<_> = left
            .getAttributes()
            .iter()
            .chain(right.getAttributes())
            .map(|(k, _)| k.as_str())
            .collect();
        let steps: Vec<_> = tags
            .iter()
            .map(|k| Step::Put(Key::Value(Value::Str(JavaString::of(k)))))
            .collect();
        let mut set = Order::new(Container::HashSet(None));
        let order = set.after(ch, &caps, &steps)?;
        set.release(ch)?;
        for i in order {
            let key = tags[i as usize];
            let (l, r) = (left.getAttribute(key), right.getAttribute(key));
            if let (Some(v), Some(w)) = (l, r)
                && v != w
            {
                let msg = format!(
                    "Found sequence entry for which tags differ: {name} and tag {key} has the two values: {v} and {w}."
                );
                let class = "htsjdk.samtools.SAMSequenceDictionary";
                if Dictionary::DEFAULT_DICTIONARY_EQUAL_TAG.contains(&key) {
                    let msg = format!("Cannot merge dictionaries. {msg}");
                    log(ch, class, Level::Error, &msg)?;
                    return Err(bad(ch, msg));
                }
                log(ch, class, Level::Warning, &format!("{msg} Using {v}"))?;
            }
            seq.setAttribute(key, l.or(r));
        }
        if x != 0 && y != 0 && x != y {
            return Err(bad(
                ch,
                format!(
                    "Cannot merge the two dictionaries. Found sequence entry for which lengths differ: {name} has lengths {x} and {y}"
                ),
            ));
        }
        output.addSequence(seq).map_err(|e| bad(ch, e))?;
    }
    Ok(output)
}

pub(super) fn merge<T: Transport>(
    ch: &mut Channel<T>,
    o: &Options,
    rng: &mut JavaRandom,
    retry: bool,
) -> Result<(i32, i32), Fault> {
    let mut walker =
        ReferenceSequenceFileWalker::fromFile(&o.reference).map_err(|e| sam_error(ch, &e))?;
    if !retry {
        bytes::assert_file_is_readable(ch, &JavaString::of(&o.aligned))?;
        info(
            ch,
            MERGER,
            &format!("Processing SAM file(s): [{}]", o.aligned),
        )?;
    }
    let mut source = hts::open(ch, &o.unmapped, &o.common.validation_stringency)?;
    let src = source
        .getSharedFileHeader()
        .ok_or_else(|| Fault::Internal("missing unmapped header".into()))?;
    let mut reads = source.iterator().map_err(|e| hts::read_error(ch, e))?;
    let mut header = SAMFileHeader::new();
    header.setSortOrder(SortOrder::coordinate);
    header.setReadGroups(src.getReadGroups().iter().cloned());
    let mut aligned = hts::pipeline_reader(ch, &o.aligned, &o.common.validation_stringency)?;
    let ah = aligned
        .getSharedFileHeader()
        .ok_or_else(|| Fault::Internal("missing aligned header".into()))?;
    let pg = if let [pg] = ah.getProgramRecords() {
        header
            .addProgramRecord(pg.clone())
            .map_err(|e| bad(ch, e))?;
        pg.getId()
    } else {
        None
    };
    let merger = SamFileHeaderMerger::new(SortOrder::queryname, [ah.clone()], false)
        .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
    let input =
        MergingSamRecordIterator::fromReaders(&merger, std::slice::from_mut(&mut aligned), true)
            .map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?;
    let stream: Box<dyn Iterator<Item = _> + '_> = if retry {
        let mut records = Vec::new();
        for item in input {
            records.push(item.map_err(|e| hts::exception(ch, e.className(), e.getMessage()))?);
            if records.len() % 1_000_000 == 0 {
                info(
                    ch,
                    MERGER,
                    &format!("Read {} records from alignment SAM/BAM.", records.len()),
                )?;
            }
        }
        info(
            ch,
            MERGER,
            &format!(
                "Finished reading {} total records from alignment SAM/BAM.",
                records.len()
            ),
        )?;
        use ruhtsjdk::htsjdk::samtools::SAMRecordComparator;
        let mut err = None;
        records.sort_by(|a, b| {
            SAMRecordQueryNameComparator
                .compare(a, b)
                .unwrap_or_else(|e| {
                    err = Some(e);
                    0
                })
                .cmp(&0)
        });
        if let Some(e) = err {
            return Err(record_error(ch, e));
        }
        Box::new(records.into_iter().map(Ok))
    } else {
        Box::new(input)
    };
    let mut groups = Groups {
        source: stream,
        look: None,
        gaps: o.gaps,
    };
    let mut hits = groups.next(ch, rng, &o.mode)?;
    let reference=walker.getSequenceDictionary().ok_or_else(||picard(ch,format!("No sequence dictionary found for {}.  Use Picard's CreateSequenceDictionary to create a sequence dictionary.",o.reference)))?;
    header.setSequenceDictionary(dictionary(ch, ah.getSequenceDictionary(), reference)?);
    let mut look = groups.next(ch, rng, &o.mode)?;
    if pg.is_some() && src.getProgramRecords().iter().any(|r| r.getId() == pg) {
        return Err(picard(
            ch,
            "Program Record ID already in use in unmapped BAM file.".into(),
        ));
    }
    let header = Arc::new(header);
    let mut sorter = Sorter::new(ch, header.clone(), &o.common)?;
    let mut progress = hts::Progress::new(ch)?;
    let (mut mapped, mut unmapped) = (0i32, 0i32);
    while let Some(item) = reads.next() {
        let mut a = item.map_err(|e| hts::read_error(ch, e))?;
        let name = a.getReadName().unwrap_or_default().to_string();
        let mut b = if a.getReadPairedFlag() {
            let mate = reads
                .next()
                .ok_or_else(|| hts::exception(ch, "java.util.NoSuchElementException", None))?
                .map_err(|e| hts::read_error(ch, e))?;
            let other = mate.getReadName().unwrap_or_default();
            if other != name {
                return Err(picard(
                    ch,
                    format!("Second read from pair not found in unmapped bam: {name}, {other}"),
                ));
            }
            if !a.getFirstOfPairFlag().map_err(|e| record_error(ch, e))? {
                return Err(picard(
                    ch,
                    format!("First record in unmapped bam is not first of pair: {name}"),
                ));
            }
            if !mate.getReadPairedFlag() {
                return Err(picard(
                    ch,
                    format!("Second record in unmapped bam is not marked as paired: {name}"),
                ));
            }
            if !mate
                .getSecondOfPairFlag()
                .map_err(|e| record_error(ch, e))?
            {
                return Err(picard(
                    ch,
                    format!("Second record in unmapped bam is not second of pair: {name}"),
                ));
            }
            Some(mate)
        } else {
            None
        };
        for r in std::iter::once(&mut a).chain(&mut b) {
            r.setHeader(header.clone())
                .map_err(|e| record_error(ch, e))?;
            if let Some(pg) = pg {
                r.setAttribute("PG", SAMTagValue::String(pg.into()))
                    .map_err(|e| record_error(ch, e.into()))?;
            }
        }
        let Some(group) = hits.as_ref().filter(|g| g.name == name) else {
            if let Some(g) = &hits
                && SAMRecordQueryNameComparator::compareReadNames(&name, &g.name) > 0
            {
                return Err(hts::exception(
                    ch,
                    "java.lang.IllegalStateException",
                    Some(format!(
                        "Aligned record iterator ({}) is behind the unmapped reads ({name})",
                        g.name
                    )),
                ));
            }
            if !o.only {
                for r in std::iter::once(a).chain(b) {
                    sorter
                        .add(r)
                        .map_err(|e| hts::write_error(ch, e, &o.output))?;
                    unmapped = unmapped.wrapping_add(1);
                }
            }
            continue;
        };
        let mut primary = [None, None];
        let mut emit =
            |ch: &mut Channel<T>, r: Read, keep: bool, count: bool| -> Result<(), Fault> {
                if !r.getReadUnmappedFlag() {
                    mapped = mapped.wrapping_add(1);
                } else if keep || count {
                    unmapped = unmapped.wrapping_add(1);
                }
                if (keep || !r.getReadUnmappedFlag()) && (o.secondary || !r.isSecondaryAlignment())
                {
                    sorter
                        .add(r.clone())
                        .map_err(|e| hts::write_error(ch, e, &o.output))?;
                    progress.record(ch, CLASS, "Merged", &r)?;
                }
                Ok(())
            };
        for pair in &group.pairs {
            let is_primary = pair
                .iter()
                .flatten()
                .any(|r| !r.isSecondaryOrSupplementary());
            let mut output = [Some(a.clone()), b.clone()];
            for (rec, hit) in output.iter_mut().zip(pair) {
                if let (Some(r), Some(h)) = (rec, hit) {
                    transfer(ch, r, h, o)?;
                }
            }
            if let [Some(first), Some(second)] = &mut output {
                mates(ch, first, second, o)?;
            }
            if is_primary {
                primary = output.clone();
            }
            for r in output.into_iter().flatten() {
                emit(ch, r, is_primary, b.is_none())?;
            }
        }
        for (end, r) in std::iter::once(a).chain(b).enumerate() {
            for supp in &group.extra[end] {
                let mut rec = r.clone();
                transfer(ch, &mut rec, supp, o)?;
                if let Some(mate) = &primary[1 - end] {
                    SamPairUtil::setMateInformationOnSupplementalAlignmentWithCigar(
                        &mut rec, mate, o.mc,
                    )
                    .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage().into())))?;
                }
                emit(ch, rec, false, true)?;
            }
        }
        hits = look.take();
        look = groups.next(ch, rng, &o.mode)?;
    }
    reads.close();
    drop(reads);
    if let Some(extra) = look {
        return Err(hts::exception(
            ch,
            "java.lang.IllegalStateException",
            Some(format!(
                "Reads remaining on alignment iterator: {}!",
                extra.name
            )),
        ));
    }
    drop(groups);
    let mut writer = hts::writer_with_header(ch, header, &o.output, &o.common)?;
    let mut progress = Progress::new(ch, CLASS, "Written in coordinate order to output")?;
    let result = writer.pipeline(ch, &o.output, &o.common, |ch, writer| {
        sorter.drain(ch, &o.output, |ch, mut rec| {
            if !rec.getReadUnmappedFlag() {
                AbstractAlignmentMerger::fixNmMdAndUq(&mut rec, &mut walker, o.bisulfite)
                    .map_err(|e| Fault::InvalidInput(e.to_string()))?;
            }
            writer.add(ch, &mut rec, &o.output)?;
            progress.sync_before_record(ch, writer, &o.output)?;
            progress.record(ch, &rec)
        })
    });
    if let Err(e) = result {
        writer.abandon(ch)?;
        return Err(e);
    }
    writer.close(ch, &o.output)?;
    let _ = source.close();
    Ok((mapped, unmapped))
}
