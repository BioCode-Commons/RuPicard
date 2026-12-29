//! Coordinate ordering and group boundaries for picard/annotation/SortGff.java.
#![allow(non_snake_case)]

use crate::helpers::{exceptions, lifecycle, progress::position_logger};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        util::{
            BlockCompressedOutputStream, FileExtensions, IOUtil, Locatable, SortingCollection,
            SortingCollectionCodec, fast_hash::FastHashMap,
        },
    },
    tribble::{
        AbstractFeatureReader, FeatureCodec,
        gff::{DecodeDepth, Gff3BaseData as Feature, Gff3Codec, Gff3Directive, Gff3Writer},
    },
};
use rupicard_jdk::java::lang::double;
use std::{
    fs::File,
    io::{self, BufWriter, Read, Write},
    path::PathBuf,
};

const CLASS: &str = "SortGff";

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
        self.compare_places((contig(a), a.getStart()), (contig(b), b.getStart()))
    }
    fn compare_places(&self, (x, start): (&str, i32), (y, other): (&str, i32)) -> i32 {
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
            start.wrapping_sub(other)
        } else {
            order
        }
    }
}

#[derive(Default)]
pub struct SortGff {
    latest_start_map: FastHashMap<String, i32>,
    latest_start: i32,
    latest_chrom: Option<String>,
}

impl SortGff {
    fn record(&mut self, f: &Feature) {
        let mut update = |id: &str, pos: i32| {
            if let Some(latest) = self.latest_start_map.get_mut(id) {
                *latest = pos.max(*latest);
                return *latest;
            }
            self.latest_start_map.insert(id.to_owned(), pos);
            pos
        };
        // This is a single pass in input order, not transitive closure.
        let start = f.getStart();
        let current = f.getId().map_or(start, |id| update(id, start));
        for parent in f.getAttribute("Parent") {
            update(parent, current);
        }
    }

    // Equivalence: EQP-SORT-USERS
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
        if !codec.tryCanDecode(input)? {
            return Err(exceptions::error(
                "java.lang.IllegalArgumentException",
                format!("Input file {input} cannot be read by Gff3Codec"),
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
        )?
        // The difference of two starts overflows only if one is negative.
        .withJava17RunSortIf(|f| f.getStart() < 0);
        let mut progress = position_logger(CLASS, 10_000, "Read", "records");
        {
            let path = IOUtil::absolutePath(input)?;
            let path = path.to_string_lossy();
            // The factory of the readers refuses an index for a codec that is no AsciiFeatureCodec.
            // Such an index would no longer fit an output that replaces INPUT.
            if AbstractFeatureReader::isTabix(&path, None)? {
                let text = "Tabix indexed files only work with ASCII codecs, but received non-Ascii codec Gff3Codec, for input source: ";
                return Err(exceptions::error(
                    "htsjdk.tribble.TribbleException",
                    format!("{text}{path}"),
                )
                .into());
            }
            let mut source = codec.makeSourceFromStream(IOUtil::openFileForReading(input)?)?;
            // Java's iterator advances before returning the previous feature.
            // A malformed next record can therefore prevent a spill.
            let mut current: Option<Feature> = None;
            let mut place = String::new();
            loop {
                let next = loop {
                    if !source.hasNext()? {
                        break None;
                    }
                    let line = source.nextLine()?;
                    let feature = decode(&mut codec, &line)
                        .map_err(|e| decode_error(&path, current.as_ref(), e))?;
                    if feature.is_some() {
                        break feature;
                    }
                };
                if let Some(f) = current {
                    self.record(&f);
                    let start = f.getStart();
                    place.clear();
                    place.push_str(contig(&f));
                    sorter.add(f)?;
                    progress.recordPosition(Some(&place), start);
                }
                if next.is_none() {
                    break;
                }
                current = next;
            }
            codec.close(&mut source);
        }

        let mut progress = position_logger(CLASS, 10_000, "Wrote", "records");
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
            let mut lines = Vec::new();
            for (i, row) in sorter.iterator()?.enumerate() {
                let f = row?;
                lines.clear();
                if i != 0
                    && (f.getStart() > self.latest_start
                        || Some(contig(&f)) != self.latest_chrom.as_deref())
                {
                    lines.extend_from_slice(b"###\n");
                }
                write_feature(&mut lines, &f);
                out.write_all(&lines)?;
                self.updateLatestStart(&f)?;
                // Picard doesn't count the first feature.
                if i != 0 {
                    progress.recordPosition(f.getContig(), f.getStart());
                }
            }
            Ok(())
        };
        if !FileExtensions::GFF3
            .iter()
            .any(|ext| output.ends_with(*ext))
        {
            return Err(exceptions::error(
                "htsjdk.tribble.TribbleException",
                format!("File {output} does not have extension consistent with gff3"),
            )
            .into());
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
        if let Some(id) = f.getId() {
            let Some(&latest) = self.latest_start_map.get(id) else {
                let _ = writeln!(lifecycle::system_out(), "hi");
                return Err(exceptions::without_message("java.lang.NullPointerException").into());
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

/// What the iterator of Java's feature reader throws for a failure of the codec.
fn decode_error(path: &str, last: Option<&Feature>, e: io::Error) -> io::Error {
    AbstractFeatureReader::decodeError(path, e, || {
        let place = last.map_or_else(
            || "at the first record".into(),
            |f| {
                let (start, end) = (f.getStart(), f.getEnd());
                format!("just after record at: {}:{start}-{end}", contig(f))
            },
        );
        format!("Error parsing LineIteratorImpl(SynchronousLineReader) {place}")
    })
}

fn decode(codec: &mut Gff3Codec, line: &str) -> io::Result<Option<Feature>> {
    codec.decodeShallow(line, |number| Gff3Codec::parseLine(line, number, |_| false))
}

/// Append the line of a feature, with the spelling of a score in JDK 17.
fn write_feature(line: &mut Vec<u8>, f: &Feature) {
    Gff3Writer::encodeFeature(f, double::toString, line);
}

struct Gff3SortingCollectionCodec {
    codec: Gff3Codec,
    /// The line that is encoded, or the text of a run that has been read. `position` is the start
    /// of the next line.
    text: Vec<u8>,
    position: usize,
    /// The last line ended with a carriage return. A line feed behind it belongs to it.
    after_return: bool,
}
impl Gff3SortingCollectionCodec {
    fn new() -> Self {
        Self {
            codec: Gff3Codec::withDecodeDepth(DecodeDepth::SHALLOW),
            text: Vec::new(),
            position: 0,
            after_return: false,
        }
    }
    /// Read on if there is no text from `position` on that is longer than `known`.
    fn has_more(&mut self, input: &mut dyn Read, known: usize) -> io::Result<bool> {
        if self.position + known < self.text.len() {
            return Ok(true);
        }
        self.text.drain(..self.position);
        self.position = 0;
        self.text.resize(known + 8192, 0);
        let n = input.read(&mut self.text[known..])?;
        self.text.truncate(known + n);
        Ok(n != 0)
    }
    /// The length of the next line. The attribute keys are written as they are, so a line can end
    /// inside one, also with a carriage return.
    fn next_line(&mut self, input: &mut dyn Read) -> io::Result<Option<usize>> {
        if !self.has_more(input, 0)? {
            return Ok(None);
        }
        if std::mem::take(&mut self.after_return) && self.text[self.position] == b'\n' {
            self.position += 1;
            return self.next_line(input);
        }
        let mut length = 0;
        while self.has_more(input, length)? {
            let rest = &self.text[self.position + length..];
            match rest.iter().position(|b| matches!(b, b'\n' | b'\r')) {
                Some(n) => {
                    self.after_return = rest[n] == b'\r';
                    return Ok(Some(length + n));
                }
                None => length += rest.len(),
            }
        }
        Ok(Some(length))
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
        self.text.clear();
        self.position = 0;
        self.after_return = false;
        Ok(())
    }
    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<Feature>> {
        while let Some(length) = self.next_line(input)? {
            let line = &self.text[self.position..self.position + length];
            self.position = (self.position + length + 1).min(self.text.len());
            let line = std::str::from_utf8(line).map_err(io::Error::other)?;
            if let Some(f) = decode(&mut self.codec, line)? {
                return Ok(Some(f));
            }
        }
        Ok(None)
    }
    fn encode(&mut self, f: &Feature, out: &mut dyn Write) -> io::Result<()> {
        if f.getStart() == 113982 {
            let _ = writeln!(lifecycle::system_out(), "hi");
        }
        self.text.clear();
        write_feature(&mut self.text, f);
        out.write_all(&self.text)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::uncaught;
    fn row(chrom: &str, start: i32, attrs: &str) -> Feature {
        let line = format!("{chrom}\t.\tgene\t{start}\t{start}\t.\t+\t.\t{attrs}");
        Gff3Codec::parseLine(&line, 1, |_| false).unwrap()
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
    /// Gives the pieces of a text one after the other.
    struct Pieces<'a>(std::slice::Chunks<'a, u8>);
    impl Read for Pieces<'_> {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            let piece = self.0.next().unwrap_or_default();
            buffer[..piece.len()].copy_from_slice(piece);
            Ok(piece.len())
        }
    }
    #[test]
    fn the_lines_of_a_run_end_as_in_java() {
        let long = "v".repeat(20_000);
        let lines = |ends: [&str; 5]| {
            let texts = [
                "##gff-version 3.1.25".to_owned(),
                format!("A\t.\tgene\t1\t1\t.\t+\t.\tk={long}"),
                "A\t.\tgene\t2\t2\t.\t+\t.\t.".to_owned(),
                "#".to_owned(),
                "A\t.\tgene\t3\t3\t.\t+\t.\t.".to_owned(),
            ];
            texts
                .into_iter()
                .zip(ends)
                .map(|(a, b)| a + b)
                .collect::<String>()
        };
        for ends in [
            ["\n"; 5],
            ["\r"; 5],
            ["\r\n"; 5],
            ["\n", "\r\n", "\r", "\n", ""],
        ] {
            let text = lines(ends);
            for size in [1, 7, 8192] {
                let mut input = Pieces(text.as_bytes().chunks(size));
                let mut codec = Gff3SortingCollectionCodec::new();
                for start in 1..=3 {
                    let f = codec.decode(&mut input).unwrap().unwrap();
                    assert_eq!(f.getStart(), start, "{ends:?} {size}");
                }
                assert!(codec.decode(&mut input).unwrap().is_none());
            }
        }
        // An attribute key is written as it is.
        let mut codec = Gff3SortingCollectionCodec::new();
        let mut text = Vec::new();
        codec.encode(&row("A", 1, "k%0D=1"), &mut text).unwrap();
        assert_eq!(text, b"A\t.\tgene\t1\t1\t.\t+\t.\tk\r=1\n");
        let failure = codec.clone().decode(&mut text.as_slice()).unwrap_err();
        assert_eq!(failure.to_string(), "Attribute string k is invalid");
    }
    /// The orders are those of Picard. No order fits a comparator that contradicts itself.
    #[test]
    fn starts_that_are_too_far_apart_have_the_order_of_java() {
        let root = std::env::temp_dir().join(format!("rupicard-sort-gff-{}", std::process::id()));
        std::fs::create_dir_all(&root).unwrap();
        let path = |name: &str| root.join(name).to_str().unwrap().to_owned();
        for (starts, expected) in [
            (
                [2147483647, -2147483648, 1, -1, -2147483648],
                [-1, 1, 2147483647, -2147483648, -2147483648],
            ),
            (
                [2000000000, -1, -2000000000, 2147483647, 1],
                [1, 2147483647, -2000000000, -1, 2000000000],
            ),
        ] {
            let mut text = "##gff-version 3\n".to_owned();
            for start in starts {
                text += &format!("a\t.\tg\t{start}\t2147483647\t.\t+\t.\tID=i{start}\n");
            }
            std::fs::write(path("in.gff3"), text).unwrap();
            SortGff::default()
                .doWork(
                    &path("in.gff3"),
                    &path("out.gff3"),
                    None,
                    50,
                    root.clone(),
                    5,
                )
                .unwrap();
            let text = std::fs::read_to_string(path("out.gff3")).unwrap();
            let rows = text.lines().filter(|line| !line.starts_with('#'));
            let found: Vec<i32> = rows
                .map(|line| line.split('\t').nth(3).unwrap().parse().unwrap())
                .collect();
            assert_eq!(found, expected);
        }
        std::fs::remove_dir_all(root).unwrap();
    }
    /// The texts are those of Picard.
    #[test]
    fn failures_have_the_classes_and_causes_of_picard() {
        let root = std::env::temp_dir().join(format!("rupicard-bad-gff-{}", std::process::id()));
        std::fs::create_dir_all(&root).unwrap();
        let path = |name: &str| root.join(name).to_str().unwrap().to_owned();
        let row = "a\t.\tg\t1\t2\t.\t+\t.\tID=1\n";
        let source = format!(", for input source: {}", path("in.gff3"));
        let not_a_number = |place: &str, text: &str| {
            format!(
                "{place}{source}\nCaused by: java.lang.NumberFormatException: For input string: \"{text}\""
            )
        };
        let number = "htsjdk.tribble.TribbleException: Cannot read integer value for start/end position from line 3.  Line is: a\t.\tg\t1\t2x\t.\t+\t.\t.";
        let directive = "htsjdk.tribble.TribbleException$MalformedFeatureFile: Error parsing LineIteratorImpl(SynchronousLineReader)";
        let region = "##sequence-region c 1 2147483648\n";
        for (text, expected) in [
            (format!("{row}a\t.\tg\t1\t2x\t.\t+\t.\t.\n"), not_a_number(number, "2x")),
            (
                format!("{region}{row}"),
                not_a_number(&format!("{directive} at the first record"), "2147483648"),
            ),
            (
                format!("{row}{region}"),
                not_a_number(
                    &format!("{directive} just after record at: a:1-2"),
                    "2147483648",
                ),
            ),
            (
                format!("{row}a%4\t.\tg\t1\t2\t.\t+\t.\t.\n"),
                "java.lang.IllegalArgumentException: URLDecoder: Incomplete trailing escape (%) pattern".into(),
            ),
        ] {
            std::fs::write(path("in.gff3"), format!("##gff-version 3\n{text}")).unwrap();
            let (input, output) = (path("in.gff3"), path("out.gff3"));
            let error = SortGff::default()
                .doWork(&input, &output, None, 50, root.clone(), 5)
                .unwrap_err();
            assert_eq!(uncaught::describe(&*error), expected);
        }
        // What the check of the format does not catch, and what it does.
        let null = r#"Cannot invoke "java.lang.CharSequence.length()" because "this.text" is null"#;
        std::fs::write(path("empty.gff3"), "").unwrap();
        std::fs::write(path("cut.gff3.gz"), [31, 139, 8]).unwrap();
        for (input, expected) in [
            (
                path("empty.gff3"),
                format!("java.lang.NullPointerException: {null}"),
            ),
            (
                path("cut.gff3.gz"),
                format!(
                    "java.lang.IllegalArgumentException: Input file {} cannot be read by Gff3Codec",
                    path("cut.gff3.gz")
                ),
            ),
        ] {
            let error = SortGff::default()
                .doWork(&input, &path("out.gff3"), None, 50, root.clone(), 5)
                .unwrap_err();
            assert_eq!(uncaught::describe(&*error), expected);
        }
        std::fs::remove_dir_all(root).unwrap();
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
