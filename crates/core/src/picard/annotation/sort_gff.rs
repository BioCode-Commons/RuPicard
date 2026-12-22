//! Coordinate ordering and group boundaries for picard/annotation/SortGff.java.
#![allow(non_snake_case)]

use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        util::{
            BlockCompressedOutputStream, FileExtensions, IOUtil, Locatable, SortingCollection,
            SortingCollectionCodec,
        },
    },
    tribble::{
        AsciiFeatureCodec, FeatureCodec, TribbleException,
        gff::{
            DecodeDepth, Gff3Codec, Gff3Directive, Gff3Feature, Gff3FeatureImpl as Feature,
            Gff3Writer,
        },
    },
};
use rupicard_jdk::java::lang::double;
use std::{
    collections::{HashMap, VecDeque},
    fs::File,
    io::{self, BufRead, BufWriter, Read, Write},
    path::PathBuf,
};

fn contig(f: &Feature) -> &str {
    f.getContig().expect("GFF3 always has a first column")
}

struct FeatureComparator {
    dict: Option<SAMSequenceDictionary>,
}
impl FeatureComparator {
    fn new(dict: Option<SAMSequenceDictionary>) -> Self {
        Self { dict }
    }
    fn compare(&self, a: &Feature, b: &Feature) -> i32 {
        let (x, y) = (contig(a), contig(b));
        let order = match &self.dict {
            Some(d) => d.getSequenceIndex(x).wrapping_sub(d.getSequenceIndex(y)),
            None if x == y => 0,
            None => x
                .encode_utf16()
                .zip(y.encode_utf16())
                .find_map(|(i, j)| (i != j).then(|| i32::from(i) - i32::from(j)))
                .unwrap_or_else(|| {
                    (x.encode_utf16().count() as i32).wrapping_sub(y.encode_utf16().count() as i32)
                }),
        };
        if order == 0 {
            a.getStart().wrapping_sub(b.getStart())
        } else {
            order
        }
    }
}

#[derive(Default)]
pub struct SortGff {
    latest_start_map: HashMap<String, i32>,
    latest_start: i32,
    latest_chrom: Option<String>,
}

impl SortGff {
    fn record(&mut self, f: &Feature) {
        let mut update = |id: &str, pos: i32| {
            *self
                .latest_start_map
                .entry(id.to_owned())
                .and_modify(|p| *p = pos.max(*p))
                .or_insert(pos)
        };
        // This is a single pass in input order, not transitive closure.
        let start = f.getStart();
        let current = f.getID().map_or(start, |id| update(id, start));
        for parent in f.getAttribute("Parent") {
            update(parent, current);
        }
    }

    pub fn doWork(
        &mut self,
        input: &str,
        output: &str,
        dictionary: Option<&str>,
        n_records_in_memory: i32,
        tmp: PathBuf,
        compression: i32,
    ) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(input)?;
        IOUtil::assertFileIsWritable(output)?;
        let mut codec = Gff3Codec::withDecodeDepth(DecodeDepth::SHALLOW);
        if !codec.canDecode(input) {
            return Err(format!(
                "java.lang.IllegalArgumentException: Input file {input} cannot be read by Gff3Codec"
            )
            .into());
        }
        let dict = crate::helpers::hts_vcf2::dictionary(dictionary)?;
        let comparator = FeatureComparator::new(dict);
        let mut sorter = SortingCollection::newInstanceFromPaths(
            Gff3SortingCollectionCodec::new(),
            |x, y| comparator.compare(x, y),
            n_records_in_memory,
            [tmp],
        )?;
        {
            let mut source = codec.makeSourceFromStream(IOUtil::openFileForReading(input)?)?;
            // Java's iterator advances before returning the previous feature.
            // A malformed next record can therefore prevent a spill.
            let mut current = None;
            loop {
                let next = loop {
                    if codec.isDone(&mut source)? {
                        break None;
                    }
                    if let Some(f) = codec
                        .decode(&mut source)
                        .map_err(|e| decode_error(input, e))?
                    {
                        break Some(f);
                    }
                };
                if let Some(f) = current {
                    sorter.add(Feature::clone(&f))?;
                    self.record(&f);
                }
                if next.is_none() {
                    break;
                }
                current = next;
            }
            codec.close(&mut source);
        }

        let mut write = |out: &mut dyn Write| -> NativeResult<()> {
            {
                let mut writer = Gff3Writer::new(&mut *out)?;
                for comment in codec.getCommentTexts() {
                    writer.addComment(comment)?;
                }
                for region in codec.getSequenceRegions() {
                    writer
                        .addDirectiveWithRegion(Gff3Directive::SEQUENCE_REGION_DIRECTIVE, region)?;
                }
                writer.close()?;
            }
            let mut buf = Vec::new();
            for (i, row) in sorter.iterator()?.enumerate() {
                let f = row?;
                let flush = i != 0
                    && (f.getStart() > self.latest_start
                        || Some(contig(&f)) != self.latest_chrom.as_deref());
                write_feature(&mut buf, out, &f, flush)?;
                self.updateLatestStart(&f)?;
            }
            Ok(())
        };
        if !FileExtensions::GFF3
            .iter()
            .any(|ext| output.ends_with(*ext))
        {
            return Err(format!("htsjdk.tribble.TribbleException: File {output} does not have extension consistent with gff3").into());
        }
        if output.ends_with(".gz") {
            let mut out = BufWriter::new(BlockCompressedOutputStream::createWithCompressionLevel(
                output,
                compression,
            )?);
            let result = write(&mut out);
            let close = out.flush().and_then(|_| out.get_mut().close());
            result?;
            close?;
        } else {
            let mut out = BufWriter::new(File::create(output)?);
            let result = write(&mut out);
            let close = out.flush();
            result?;
            close?;
        }
        sorter.cleanup();
        Ok(0)
    }

    fn updateLatestStart(&mut self, f: &Feature) -> NativeResult<()> {
        if self.latest_chrom.as_deref() != Some(contig(f)) {
            self.latest_chrom = Some(contig(f).to_owned());
            self.latest_start = 0;
        }
        if let Some(id) = f.getID() {
            let Some(&latest) = self.latest_start_map.get(id) else {
                println!("hi");
                return Err("java.lang.NullPointerException".into());
            };
            self.latest_start = self.latest_start.max(latest);
        }
        let mut parents = None;
        for id in f.getAttribute("Parent") {
            let &pos = self
                .latest_start_map
                .get(id)
                .ok_or("java.lang.NullPointerException")?;
            parents = Some(parents.map_or(pos, |p: i32| p.max(pos)));
        }
        self.latest_start = self.latest_start.max(parents.unwrap_or(f.getStart()));
        Ok(())
    }
}

fn decode_error(input: &str, e: io::Error) -> String {
    if let Some(t) = e
        .get_ref()
        .and_then(|source| source.downcast_ref::<TribbleException>())
    {
        let path = std::path::absolute(input).unwrap_or_else(|_| input.into());
        format!(
            "{}: {}, for input source: {}",
            t.getClassName(),
            t.getMessage(),
            path.display()
        )
    } else {
        format!("picard.PicardException: Error reading file {input}: {e}")
    }
}

// Run streams are borrowed per codec call. Keep the writer's escaping and
// directives, but use the same JDK 17 score spelling on disk and at exit.
fn write_feature(
    buf: &mut Vec<u8>,
    out: &mut dyn Write,
    f: &Feature,
    flush: bool,
) -> io::Result<()> {
    buf.clear();
    {
        let mut writer = Gff3Writer::new(&mut *buf)?;
        if flush {
            writer.addDirective(Gff3Directive::FLUSH_DIRECTIVE)?;
        }
        writer.addFeature(f)?;
        writer.close()?;
    }
    let row = buf
        .splitn(2, |&b| b == b'\n')
        .nth(1)
        .ok_or_else(|| io::Error::other("Missing version line"))?;
    if f.getScore() < 0.0 {
        return out.write_all(row);
    }
    let mut tabs = row
        .iter()
        .enumerate()
        .filter_map(|(i, &b)| (b == b'\t').then_some(i));
    let start = tabs
        .nth(4)
        .ok_or_else(|| io::Error::other("Missing score field"))?
        + 1;
    let end = tabs
        .next()
        .ok_or_else(|| io::Error::other("Unterminated score field"))?;
    out.write_all(&row[..start])?;
    out.write_all(double::toString(f.getScore()).as_bytes())?;
    out.write_all(&row[end..])
}

struct Gff3SortingCollectionCodec {
    codec: Gff3Codec,
    pending: VecDeque<u8>,
    line: Vec<u8>,
}
impl Gff3SortingCollectionCodec {
    fn new() -> Self {
        Self {
            codec: Gff3Codec::withDecodeDepth(DecodeDepth::SHALLOW),
            pending: VecDeque::new(),
            line: Vec::new(),
        }
    }
}
impl Clone for Gff3SortingCollectionCodec {
    fn clone(&self) -> Self {
        Self::new()
    }
}
impl SortingCollectionCodec<Feature> for Gff3SortingCollectionCodec {
    fn setOutputStream(&mut self, out: &mut dyn Write) -> io::Result<()> {
        Gff3Writer::new(out)?;
        Ok(())
    }
    fn setInputStream(&mut self, _input: &mut dyn Read) -> io::Result<()> {
        self.pending.clear();
        self.line.clear();
        Ok(())
    }
    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<Feature>> {
        loop {
            self.line.clear();
            loop {
                if self.pending.is_empty() {
                    let mut bytes = [0; 8192];
                    let n = input.read(&mut bytes)?;
                    if n == 0 {
                        break;
                    }
                    self.pending.extend(&bytes[..n]);
                }
                self.pending.read_until(b'\n', &mut self.line)?;
                if self.line.last() == Some(&b'\n') {
                    break;
                }
            }
            if self.line.is_empty() {
                return Ok(None);
            }
            let line = std::str::from_utf8(&self.line)
                .map_err(io::Error::other)?
                .trim_end_matches('\n');
            if let Some(f) = self.codec.decodeLine(line)? {
                return Ok(Some(f));
            }
        }
    }
    fn encode(&mut self, f: &Feature, out: &mut dyn Write) -> io::Result<()> {
        if f.getStart() == 113982 {
            println!("hi");
        }
        write_feature(&mut self.line, out, f, false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn row(chrom: &str, start: i32, attrs: &str) -> Feature {
        Gff3Codec::withDecodeDepth(DecodeDepth::SHALLOW)
            .decodeLine(&format!(
                "{chrom}\t.\tgene\t{start}\t{start}\t.\t+\t.\t{attrs}"
            ))
            .unwrap()
            .unwrap()
    }
    #[test]
    fn string_compare_returns_the_java_difference() {
        let c = FeatureComparator::new(None);
        assert_eq!(c.compare(&row("chr", 8, "."), &row("chr22", 7, ".")), -2);
        assert_eq!(c.compare(&row("X", 2, "."), &row("X", 10, ".")), -8);
        assert_eq!(c.compare(&row("Z", 8, "."), &row("A", 7, ".")), 25);
    }
    #[test]
    fn only_propagate_positions_at_read_time() {
        let mut s = SortGff::default();
        s.record(&row("A", 20, "ID=child;Parent=parent"));
        s.record(&row("A", 48, "Parent=child"));
        assert_eq!(s.latest_start_map["parent"], 20);
        s.record(&row("A", 3, "ID=child;Parent=parent"));
        assert_eq!(s.latest_start_map["parent"], 48);
    }
    #[test]
    fn cloned_codec_starts_with_an_empty_buffer() {
        let mut c = Gff3SortingCollectionCodec::new();
        let mut data =
            &b"##gff-version 3\nA\t.\tgene\t1\t1\t.\t+\t.\t.\nA\t.\tgene\t2\t2\t.\t+\t.\t.\n"[..];
        c.setInputStream(&mut data).unwrap();
        assert_eq!(c.decode(&mut data).unwrap().unwrap().getStart(), 1);
        assert!(c.clone().decode(&mut io::empty()).unwrap().is_none());
        assert_eq!(c.decode(&mut data).unwrap().unwrap().getStart(), 2);
    }
}
