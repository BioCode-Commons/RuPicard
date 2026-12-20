//! Port of `picard/annotation/SortGff.java` (owner: T34).

use crate::{
    helpers::{
        hts_pipeline2::{Codec, spill},
        hts_records::{exception, field},
        hts_vcf::file,
        hts_vcf2::{Progress, dictionary},
    },
    picard::{
        cmdline::command_line_program::{Clp, Program},
        picard_exception::throwable,
    },
};
use ruhtsjdk::htsjdk::{
    samtools::util::{Locatable, SortingCollection, SortingCollectionCodec, SortingError},
    tribble::{
        AsciiFeatureCodec, FeatureCodec, TribbleException,
        gff::{
            DecodeDepth, Gff3Codec, Gff3Directive, Gff3Feature, Gff3FeatureImpl as Feature,
            Gff3Writer,
        },
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};
use std::{
    cell::Cell,
    collections::{HashMap, VecDeque},
    fs::File,
    io::{self, BufRead, BufWriter, Read, Write},
    rc::Rc,
};

const CLASS: &str = "picard.annotation.SortGff";

#[derive(Default)]
pub struct SortGff;

fn contig(f: &Feature) -> &str {
    f.getContig().expect("GFF3 always has a first column")
}

// This map is only looked up by key. Update the parents in input order,
// including the case of a child seen before its own parent.
#[derive(Default)]
struct Groups {
    latest: HashMap<String, i32>,
    chrom: Option<String>,
    start: i32,
}
impl Groups {
    fn update(&mut self, id: &str, pos: i32) -> i32 {
        *self
            .latest
            .entry(id.to_owned())
            .and_modify(|p| *p = (*p).max(pos))
            .or_insert(pos)
    }
    fn read(&mut self, f: &Feature) {
        let pos = f
            .getID()
            .map_or(f.getStart(), |id| self.update(id, f.getStart()));
        for parent in f.getAttribute("Parent") {
            self.update(parent, pos);
        }
    }
    fn write(&mut self, f: &Feature) -> bool {
        let changed = self.chrom.as_deref() != Some(contig(f));
        let flush = self.chrom.is_some() && (changed || f.getStart() > self.start);
        if changed {
            self.chrom = Some(contig(f).to_owned());
            self.start = 0;
        }
        if let Some(id) = f.getID() {
            self.start = self.start.max(self.latest[id]);
        }
        let parent = f
            .getAttribute("Parent")
            .iter()
            .map(|p| self.latest[p])
            .max();
        self.start = self.start.max(parent.unwrap_or(f.getStart()));
        flush
    }
}

#[derive(Clone)]
struct Row {
    feature: Feature,
    score: String,
}

impl Row {
    // Let the library write all columns and directives, replacing just
    // column six with Double.toString from the batch supplied by the JVM.
    fn encode(&self, flush: bool) -> io::Result<Vec<u8>> {
        let mut data = Vec::new();
        {
            let mut writer = Gff3Writer::new(&mut data)?;
            if flush {
                writer.addDirective(Gff3Directive::FLUSH_DIRECTIVE)?;
            }
            writer.addFeature(&self.feature)?;
            writer.close()?;
        }
        let mut tabs = data
            .iter()
            .enumerate()
            .filter_map(|(i, &b)| (b == b'\t').then_some(i));
        let start = tabs.nth(4).unwrap() + 1;
        let end = tabs.next().unwrap();
        data.splice(start..end, self.score.bytes());
        // The output writer already supplied the version directive.
        let header = data.iter().position(|&b| b == b'\n').unwrap() + 1;
        data.drain(..header);
        Ok(data)
    }
}

// Picard writes a GFF3 stream per run. The header and the individual
// field writes matter for identifying which field failed during a spill.
// Each input gets its own codec clone and retains any read-ahead bytes.
#[derive(Clone, Default)]
struct Runs {
    debug_lines: Rc<Cell<usize>>,
    pending: VecDeque<u8>,
}
impl Runs {
    fn line(&mut self, input: &mut dyn Read) -> io::Result<Vec<u8>> {
        let mut data = Vec::new();
        loop {
            if self.pending.is_empty() {
                let mut block = [0; 8192];
                let n = input.read(&mut block)?;
                if n == 0 {
                    return Ok(data);
                }
                self.pending.extend(&block[..n]);
            }
            self.pending.read_until(b'\n', &mut data)?;
            if data.last() == Some(&b'\n') {
                return Ok(data);
            }
        }
    }

    fn replay<T: Transport>(&self, ch: &mut Channel<T>) -> Result<(), Fault> {
        for _ in 0..self.debug_lines.replace(0) {
            runtime::println(ch, runtime::Stream::Out, &Value::Str(JavaString::of("hi")))?;
        }
        Ok(())
    }
}
impl SortingCollectionCodec<Row> for Runs {
    fn setOutputStream(&mut self, out: &mut dyn Write) -> io::Result<()> {
        // Emit the library's version directive once, without a flush.
        Gff3Writer::new(out)?;
        Ok(())
    }
    fn setInputStream(&mut self, input: &mut dyn Read) -> io::Result<()> {
        self.line(input)?; // consume that run's version directive
        Ok(())
    }
    fn encode(&mut self, row: &Row, out: &mut dyn Write) -> io::Result<()> {
        if row.feature.getStart() == 113982 {
            self.debug_lines.set(self.debug_lines.get() + 1);
        }
        let data = row.encode(false)?;
        // Row::encode already applied Gff3Writer escaping and the JVM
        // score text. Match tryToWrite on strings, not on delimiters.
        for part in data.split_inclusive(|b| b"\t;=,\n".contains(b)) {
            let (field, delimiter) = part.split_at(part.len() - 1);
            out.write_all(field).map_err(|e| {
                io::Error::new(
                    e.kind(),
                    TribbleException::withMessageAndCause(
                        format!(
                            "Error writing out string {}",
                            String::from_utf8_lossy(field)
                        ),
                        e,
                    ),
                )
            })?;
            out.write_all(delimiter)?;
        }
        Ok(())
    }
    fn decode(&mut self, input: &mut dyn Read) -> io::Result<Option<Row>> {
        let data = self.line(input)?;
        if data.is_empty() {
            return Ok(None);
        }
        let line = std::str::from_utf8(&data)
            .map_err(io::Error::other)?
            .trim_end_matches('\n');
        let score = line
            .split('\t')
            .nth(5)
            .ok_or_else(|| io::Error::other("short GFF3 run"))?
            .to_owned();
        let mut codec = Gff3Codec::withDecodeDepth(DecodeDepth::SHALLOW);
        Ok(codec
            .decodeLine(line)?
            .map(|feature| Row { feature, score }))
    }
}

fn sort_error<T: Transport>(ch: &mut Channel<T>, error: SortingError) -> Fault {
    if let SortingError::RuntimeIOException(e) = &error
        && let Some(t) = e
            .get_ref()
            .and_then(|cause| cause.downcast_ref::<TribbleException>())
        && let Some(cause) = t.getCause()
        && let Some(f) = spill(ch, cause, Codec::Gff(&t.getMessage()))
    {
        return f;
    }
    exception(ch, error.className(), error.getMessage())
}
fn io_error(e: io::Error) -> Fault {
    Fault::Internal(format!("unmapped GFF3 I/O: {e}"))
}
fn decode_error<T: Transport>(ch: &mut Channel<T>, path: &JavaString, e: io::Error) -> Fault {
    if let Some(t) = e
        .get_ref()
        .and_then(|cause| cause.downcast_ref::<TribbleException>())
    {
        let path = match runtime::file_absolute_path(ch, path) {
            Ok(p) => p.to_string_lossy(),
            Err(f) => return f,
        };
        return exception(
            ch,
            t.getClassName(),
            Some(format!("{}, for input source: {path}", t.getMessage())),
        );
    }
    io_error(e)
}

fn create<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<BufWriter<File>, Fault> {
    File::create(path.to_string_lossy())
        .map(BufWriter::new)
        .map_err(
            |e| match bytes::write_text(ch, bytes::Write::BufferedWriter, path, &[]) {
                Err(Fault::Thrown(cause)) => throwable(
                    ch,
                    "picard.PicardException",
                    Some(&JavaString::of(&format!(
                        "Error opening  {} to write to",
                        path.to_string_lossy()
                    ))),
                    Some(&cause),
                ),
                Err(f) => f,
                Ok(()) => io_error(e),
            },
        )
}

impl<T: Transport> Program<T> for SortGff {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        // Regular readable input is required by the launcher.
        let input = file(clp, CLASS, "INPUT")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let mut codec = Gff3Codec::withDecodeDepth(DecodeDepth::SHALLOW);
        let path = input.to_string_lossy();
        if !codec.canDecode(&path) {
            return Err(exception(
                clp.ch,
                "java.lang.IllegalArgumentException",
                Some(format!("Input file {path} cannot be read by Gff3Codec")),
            ));
        }
        let dict = dictionary(clp, CLASS)?;
        let Value::Int(limit) = field(clp, CLASS, "nRecordsInMemory")? else {
            return Err(Fault::Internal("invalid nRecordsInMemory".into()));
        };
        let dir = runtime::property(clp.ch, "java.io.tmpdir")?
            .ok_or_else(|| Fault::Internal("missing java.io.tmpdir".into()))?
            .to_string_lossy();
        let compare = |a: &Row, b: &Row| {
            let (x, y) = (contig(&a.feature), contig(&b.feature));
            let order = match &dict {
                None => x.encode_utf16().cmp(y.encode_utf16()),
                Some(d) => d.getSequenceIndex(x).cmp(&d.getSequenceIndex(y)),
            };
            order.then_with(|| a.feature.getStart().cmp(&b.feature.getStart())) as i32
        };
        let runs = Runs::default();
        let mut sorter =
            SortingCollection::newInstanceFromPaths(runs.clone(), compare, limit, [dir])
                .map_err(|e| sort_error(clp.ch, e))?;
        let mut groups = Groups::default();
        let mut progress = Progress::new(clp.ch, CLASS, 10_000, "Read")?;
        let mut source = codec
            .makeSourceFromStream(File::open(path).map_err(io_error)?)
            .map_err(io_error)?;
        // The Tribble iterator advances to the following feature before
        // returning its current one. Preserve that timing on decode errors.
        let mut current = None;
        let mut done = false;
        while !done {
            let mut batch = Vec::new();
            let mut failure = None;
            while batch.len() < progress.remaining().min(1024) {
                let next = loop {
                    match codec.isDone(&mut source).and_then(|end| {
                        done = end;
                        if end {
                            Ok(None)
                        } else {
                            codec.decode(&mut source)
                        }
                    }) {
                        Ok(None) if !done => continue,
                        other => break other,
                    }
                };
                match next {
                    Ok(f) => {
                        if let Some(prev) = std::mem::replace(&mut current, f) {
                            batch.push(prev);
                        }
                        if done {
                            break;
                        }
                    }
                    Err(e) => {
                        failure = Some(e);
                        break;
                    }
                }
            }
            let scores: Vec<_> = batch
                .iter()
                .map(|f| f.getScore())
                .filter(|&s| s >= 0.0 || s.is_nan())
                .map(Value::double)
                .collect();
            let text = if scores.is_empty() {
                String::new()
            } else {
                runtime::format(clp.ch, &"%s\n".repeat(scores.len()), &scores)?.to_string_lossy()
            };
            let mut values = text.lines();
            for feature in batch {
                let score = if feature.getScore() < 0.0 {
                    "."
                } else {
                    values.next().unwrap()
                }
                .to_owned();
                let pos = feature.getStart();
                let chrom = contig(&feature).to_owned();
                groups.read(&feature);
                sorter
                    .add(Row { feature, score })
                    .map_err(|e| sort_error(clp.ch, e))?;
                runs.replay(clp.ch)?;
                progress.advance(clp.ch, 1, &chrom, pos)?;
            }
            if let Some(e) = failure {
                return Err(decode_error(clp.ch, &input, e));
            }
        }
        codec.close(&mut source);
        drop(source);

        let mut progress = Progress::new(clp.ch, CLASS, 10_000, "Wrote")?;
        let mut file = create(clp.ch, &output)?;
        {
            let mut writer = Gff3Writer::new(&mut file).map_err(io_error)?;
            for comment in codec.getCommentTexts() {
                writer.addComment(comment).map_err(io_error)?;
            }
            for region in codec.getSequenceRegions() {
                writer
                    .addDirectiveWithRegion(Gff3Directive::SEQUENCE_REGION_DIRECTIVE, region)
                    .map_err(io_error)?;
            }
            writer.close().map_err(io_error)?;
        }
        let iter = sorter.iterator().map_err(|e| sort_error(clp.ch, e))?;
        runs.replay(clp.ch)?;
        for (i, row) in iter.enumerate() {
            let row = row.map_err(|e| sort_error(clp.ch, e))?;
            let f = &row.feature;
            file.write_all(&row.encode(groups.write(f)).map_err(io_error)?)
                .map_err(io_error)?;
            if i != 0 {
                progress.advance(clp.ch, 1, contig(f), f.getStart())?;
            }
        }
        file.flush().map_err(io_error)?;
        sorter.cleanup();
        Ok(0)
    }
}
