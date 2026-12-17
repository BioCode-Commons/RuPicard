//! Port of `picard/sam/SplitSamByLibrary.java` (owner: T02).

use ruhtsjdk::htsjdk::samtools::{
    FactorySAMFileWriter, SAMFileHeader, SAMFileWriterFactory, SAMRecord, SamReader, util::IOUtil,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::functions::{self, History, Key};
use rupicard_spi::{bytes, runtime};
use std::collections::BTreeMap;

use crate::helpers::{hts_records as hts, hts_records2 as bam};
use crate::picard::cmdline::command_line_program::{Clp, CommonArguments, Program};

const CLASS: &str = "picard.sam.SplitSamByLibrary";
#[derive(Default)]
pub struct SplitSamByLibrary;

// Both Java maps start empty. The first gets one put per new library.
// The second gets one put per successful open, in the first map's order.
fn iteration<'a, T: Transport>(
    ch: &mut Channel<T>,
    inserted: &[&'a str],
) -> Result<Vec<&'a str>, Fault> {
    let mut history = History::new();
    let map = history.map(None);
    for name in inserted {
        let k = history.key(Key::Value(Value::str(name)));
        history.put(map, k);
    }
    history.ask(map);
    let caps = hts::order_caps(ch)?;
    Ok(functions::orders(ch, &caps, &[history])?[0][0]
        .iter()
        .map(|&i| inserted[i as usize])
        .collect())
}

enum Sink {
    Bam(hts::Writer),
    Sam(Box<FactorySAMFileWriter<'static>>),
}

struct Shard {
    path: String,
    sink: Sink,
}

impl Shard {
    fn open<T: Transport>(
        ch: &mut Channel<T>,
        header: SAMFileHeader,
        opts: &CommonArguments,
        parent: &JavaString,
        filename: &str,
        first: bool,
    ) -> Result<Self, Fault> {
        let path = bytes::file_child(ch, Some(parent), &JavaString::of(filename))?
            .to_string_exact()
            .ok_or_else(|| Fault::Internal("invalid shard path".into()))?;
        let sink = if filename.ends_with(".bam") {
            Sink::Bam(hts::configured_writer(
                ch,
                header.into(),
                &path,
                opts,
                true,
                first,
                None,
            )?)
        } else {
            let mut factory = SAMFileWriterFactory::new();
            factory.setCreateMd5File(opts.create_md5_file);
            let writer = factory.makeSAMWriter(header, true, &path).map_err(|e| {
                if e.getMessage()
                    .is_some_and(|m| m.starts_with("Error opening file: "))
                {
                    hts::open_error(ch, &path)
                } else {
                    hts::write_error(ch, e, &path)
                }
            })?;
            Sink::Sam(Box::new(writer))
        };
        Ok(Self { path, sink })
    }

    fn add<T: Transport>(&mut self, ch: &mut Channel<T>, mut read: SAMRecord) -> Result<(), Fault> {
        match &mut self.sink {
            Sink::Bam(w) => w.add(ch, &mut read, &self.path),
            Sink::Sam(w) => w
                .addAlignment(read)
                .map_err(|e| hts::write_error(ch, e, &self.path)),
        }
    }

    fn close<T: Transport>(mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        match &mut self.sink {
            Sink::Bam(w) => w.close(ch, &self.path),
            Sink::Sam(w) => w.close().map_err(|e| hts::write_error(ch, e, &self.path)),
        }
    }

    fn abandon<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        match self.sink {
            Sink::Bam(w) => w.abandon(ch),
            Sink::Sam(w) => {
                std::mem::forget(w);
                Ok(())
            }
        }
    }
}

impl<T: Transport> Program<T> for SplitSamByLibrary {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let input = hts::file(clp, CLASS, "INPUT")?;
        let directory = hts::file(clp, CLASS, "OUTPUT")?;
        let ch = &mut *clp.ch;
        let parent = JavaString::of(&directory);
        if std::fs::metadata(&directory)
            .map_err(|e| Fault::Internal(e.to_string()))?
            .permissions()
            .readonly()
        {
            let uri = runtime::hts_path_uri_string(ch, &parent)?
                .ok_or_else(|| Fault::Internal("missing directory URI".into()))?;
            return Err(hts::exception(
                ch,
                "htsjdk.samtools.SAMException",
                Some(format!("Directory exists but is not writable: {uri}")),
            ));
        }

        let mut reader = hts::pipeline_reader(ch, &input, &opts.validation_stringency)?;
        let format = reader.r#type().map_err(|e| hts::read_error(ch, e))?;
        let extension = format.fileExtension();
        let header = reader
            .getSharedFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?;
        let mut unknown_header = header
            .tryClone()
            .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
        unknown_header.setReadGroups([]);
        let mut names = Vec::new();
        let mut groups = BTreeMap::new();
        for group in header.getReadGroups() {
            if let Some(name) = group.getLibrary() {
                groups
                    .entry(name)
                    .or_insert_with(|| {
                        names.push(name);
                        Vec::new()
                    })
                    .push(group.clone());
            } else {
                unknown_header.addReadGroup(group.clone()).map_err(|m| {
                    hts::exception(ch, "java.lang.IllegalArgumentException", Some(m))
                })?;
            }
        }
        if names.is_empty() {
            let path = runtime::file_absolute_path(ch, &JavaString::of(&input))?;
            runtime::log(
                ch,
                CLASS,
                runtime::Level::Error,
                None,
                &[
                    Value::Str(JavaString::of(
                        "No individual libraries are specified in the header of ",
                    )),
                    Value::Str(path),
                ],
            )?;
            ch.flush()?;
            let _ = reader.close();
            return Ok(2);
        }
        let mut writers = BTreeMap::new();
        let mut unknown = None;
        let result = (|| {
            let opened = iteration(ch, &names)?;
            for &lib in &opened {
                let mut library_header = header
                    .tryClone()
                    .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))?;
                library_header.setReadGroups(
                    groups
                        .remove(lib)
                        .ok_or_else(|| Fault::Internal("missing library groups".into()))?,
                );
                let filename = format!("{}.{extension}", IOUtil::makeFileNameSafe(lib));
                let writer = Shard::open(
                    ch,
                    library_header,
                    &opts,
                    &parent,
                    &filename,
                    writers.is_empty(),
                )?;
                writers.insert(lib, writer);
            }
            let mut unused = Some(unknown_header);
            for record in reader.iterator().map_err(|e| hts::read_error(ch, e))? {
                let read = record.map_err(|e| hts::read_error(ch, e))?;
                let writer = if let Some(name) = read
                    .getReadGroup()
                    .map_err(|e| bam::record_error(ch, e))?
                    .and_then(|rg| rg.getLibrary())
                {
                    writers.get_mut(name)
                } else {
                    if let Some(header) = unused.take() {
                        unknown = Some(Shard::open(
                            ch,
                            header,
                            &opts,
                            &parent,
                            &format!("unknown.{extension}"),
                            false,
                        )?);
                    }
                    unknown.as_mut()
                }
                .ok_or_else(|| Fault::Internal("missing library writer".into()))?;
                writer.add(ch, read)?;
            }
            let _ = reader.close();
            if let Some(writer) = unknown.take() {
                writer.close(ch)?;
            }
            for lib in iteration(ch, &opened)? {
                writers
                    .remove(lib)
                    .ok_or_else(|| Fault::Internal("missing library on close".into()))?
                    .close(ch)?;
            }
            Ok(0)
        })();
        // After a failure Picard leaves the other streams unfinished.
        for writer in unknown.into_iter().chain(writers.into_values()) {
            writer.abandon(ch)?;
        }
        result
    }
}
