use crate::helpers::{
    arguments::Late,
    exceptions::{self, caused, error, picard_error},
    lifecycle::log,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    util::sequence_dictionary_utils::SamSequenceRecordsIterator,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        SAMSequenceDictionary, SAMSequenceDictionaryCodec, SAMSequenceRecord,
        reference::ReferenceSequenceFileFactory,
        util::{IOUtil, Md5CalculatingOutputStream, StringUtil},
    },
};
use rupicard_jdk::java::{io::file::absolute, util::hash_set::JavaHashSet};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

#[derive(Default)]
pub struct CreateSequenceDictionary {
    /// Without a value for null. Picard uses it in three places, the last one behind the header line.
    pub input: Option<Late<String>>,
    pub output: Option<String>,
    pub uri: Option<String>,
    pub assembly: Option<String>,
    pub species: Option<String>,
    pub alt_names: Option<String>,
    pub limit: i32,
    pub truncate: bool,
    pub md5: bool,
}

struct CreateSeqDictReferenceArgumentCollection<'a> {
    reference: Option<&'a Late<String>>,
}
#[allow(non_snake_case)]
impl<'a> CreateSeqDictReferenceArgumentCollection<'a> {
    fn getHtsPath(&self) -> Option<&'a Late<String>> {
        self.reference
    }
    /// The path for a method of `java.nio.file.Path` that is called without a check for null.
    fn getReferenceFile(&self, method: &str) -> NativeResult<&'a Path> {
        let Some(reference) = self.reference else {
            let message =
                format!(r#"Cannot invoke "java.nio.file.Path.{method}()" because "path" is null"#);
            return Err(error("java.lang.NullPointerException", message).into());
        };
        Ok(Path::new(reference.as_ref().map_err(Clone::clone)?))
    }
}

#[allow(non_snake_case)]
impl CreateSequenceDictionary {
    pub fn new() -> Self {
        Self {
            truncate: true,
            limit: i32::MAX,
            ..Self::default()
        }
    }
    fn makeReferenceArgumentCollection(&self) -> CreateSeqDictReferenceArgumentCollection<'_> {
        CreateSeqDictReferenceArgumentCollection {
            reference: self.input.as_ref(),
        }
    }
    pub fn customCommandLineValidation(&mut self) -> NativeResult<Option<Vec<String>>> {
        if self.uri.is_none() {
            let Some(reference) = self.makeReferenceArgumentCollection().getHtsPath() else {
                let message = r#"Cannot invoke "picard.nio.PicardHtsPath.getURIString()" because the return value of "picard.cmdline.argumentcollections.ReferenceArgumentCollection.getHtsPath()" is null"#;
                return Err(error("java.lang.NullPointerException", message).into());
            };
            // A reference without a local path fails later, and its URI is not written.
            if let Ok(reference) = reference {
                self.uri = Some(HtsPath::new(reference)?.getURIString().to_owned());
            }
        }
        if self.output.is_none() {
            // The path of a PicardHtsPath is absolute.
            self.output = Some(absolute(
                &ReferenceSequenceFileFactory::getDefaultDictionaryForReferenceSequence(
                    self.makeReferenceArgumentCollection()
                        .getReferenceFile("getFileName")?,
                )?,
            )?);
            log("CreateSequenceDictionary").infoLazy(|| {
                format!(
                    "Output dictionary will be written in {}",
                    self.output.as_deref().unwrap_or_default()
                )
            });
        }
        Ok(None)
    }
    fn getSamSequenceRecordsIterable(&self) -> NativeResult<SamSequenceRecordsIterator> {
        let reference = self.makeReferenceArgumentCollection();
        let mut it =
            SamSequenceRecordsIterator::new(reference.getReferenceFile("toUri")?, self.truncate)?;
        it.setGenomeAssembly(self.assembly.as_deref());
        it.setSpecies(self.species.as_deref());
        it.setUri(self.uri.as_deref());
        Ok(it)
    }
    // As in Picard, the configured reference drives this API, independently of the CLI limit.
    pub fn makeSequenceDictionary(&self, _reference: &Path) -> NativeResult<SAMSequenceDictionary> {
        let mut it = self.getSamSequenceRecordsIterable()?;
        let mut names = BTreeSet::new();
        let mut records = Vec::new();
        while it.hasNext() {
            let rec = it.next()?;
            let name = rec.getSequenceName().ok_or("Missing sequence name")?;
            if !names.insert(name.to_owned()) {
                return Err(picard_error(format!(
                    "Sequence name appears more than once in reference: {name}"
                ))
                .into());
            }
            records.push(rec);
        }
        Ok(SAMSequenceDictionary::fromSequences(records)?)
    }
    fn loadContigAliasesMap(&self) -> NativeResult<BTreeMap<String, String>> {
        let Some(path) = self.alt_names.as_deref() else {
            return Ok(BTreeMap::new());
        };
        let mut raw = BTreeMap::<String, JavaHashSet<String>>::new();
        let mut used = BTreeSet::new();
        let unread = |cause: Box<dyn std::error::Error>| {
            caused(picard_error(format!("Can't read alias file {path}")), cause)
        };
        let invalid = |text: String| unread(error("java.io.IOException", text).into());
        let file = exceptions::file_input_stream(path).map_err(|e| unread(e.into()))?;
        let lines = IOUtil::slurpLines(file).map_err(|e| unread(e.into()))?;
        for line in lines {
            if StringUtil::isBlank(Some(&line)) {
                continue;
            }
            let (name, alt) = line
                .split_once('\t')
                .ok_or_else(|| invalid(format!("tabulation missing in {line}")))?;
            if StringUtil::isBlank(Some(name)) {
                return Err(invalid(format!("empty contig in {line}")).into());
            }
            if StringUtil::isBlank(Some(alt)) {
                return Err(invalid(format!("empty alternative name in {line}")).into());
            }
            if name == alt {
                continue;
            }
            SAMSequenceRecord::validateSequenceName(alt).map_err(|e| {
                let text = format!("Illegal alternative reference sequence name in {line}");
                unread(caused(error("java.io.IOException", text), e).into())
            })?;
            if raw.contains_key(alt) {
                let text = format!("alternate name {alt} previously defined as a contig in {line}");
                return Err(invalid(text).into());
            }
            if used.contains(name) {
                let text =
                    format!("contig  {name} previously defined as an alternate name in {line}");
                return Err(invalid(text).into());
            }
            raw.entry(name.to_owned()).or_default().add(alt.to_owned());
            used.insert(alt.to_owned());
        }
        let mut aliases = BTreeMap::new();
        for (key, set) in raw {
            let vals: Vec<_> = set.iter().map(String::as_str).collect();
            aliases.insert(key, vals.join(","));
        }
        Ok(aliases)
    }
    /// Java's try-with-resources: whatever `body` returns, the writer is flushed and closed, and
    /// the .md5 file is written.
    fn makeWriter(
        &self,
        output: &str,
        body: impl FnOnce(&mut dyn Write) -> NativeResult<()>,
    ) -> NativeResult<()> {
        let mut out = BufWriter::new(File::create_new(output)?);
        if self.md5 {
            // The path of a PicardHtsPath is absolute.
            let sidecar = format!("{}.md5", absolute(Path::new(output))?);
            let mut digest = Md5CalculatingOutputStream::new(&mut out, Some(Path::new(&sidecar)));
            let result = body(&mut digest);
            let closed = digest.close();
            result?;
            // The library reports a file that cannot be opened as the cause of an unchecked
            // exception. Here the `IOException` itself arrives.
            closed.map_err(|e| match exceptions::of(&e).getCause() {
                Some(cause) => Box::new(cause) as Box<dyn std::error::Error>,
                None => e.into(),
            })?;
        } else {
            body(&mut out)?;
        }
        Ok(out.flush()?)
    }
    pub fn doWork(&mut self) -> NativeResult<()> {
        let output = self.output.as_deref().ok_or("Missing OUTPUT")?;
        let path = HtsPath::new(output)?;
        let uri = path.getURIString();
        if Path::new(output).try_exists()? {
            return Err(picard_error(format!(
                "{uri} already exists.  Delete this file and try again, or specify a different output file."
            ))
            .into());
        }
        // Nothing looks at the reference before the header line is in the output.
        IOUtil::assertFileIsWritable(output)?;
        let aliases = self.loadContigAliasesMap()?;
        let written = self.makeWriter(output, |out| {
            let mut line = Vec::new();
            SAMSequenceDictionaryCodec::new(&mut line).encodeHeaderLine(false)?;
            out.write_all(&line)?;
            let mut it = self.getSamSequenceRecordsIterable()?;
            it.setLimit(usize::try_from(self.limit).unwrap_or_default());
            let mut count = 0;
            while it.hasNext() {
                let mut rec = it.next()?;
                if let Some(alt) = rec.getSequenceName().and_then(|name| aliases.get(name)) {
                    rec.setAttribute("AN", Some(alt));
                }
                line.clear();
                SAMSequenceDictionaryCodec::new(&mut line).encodeSequenceRecord(&rec)?;
                if line.is_ascii() {
                    out.write_all(&line)?;
                } else {
                    out.write_all(&StringUtil::stringToBytes(std::str::from_utf8(&line)?))?;
                }
                count += 1;
                if count >= self.limit {
                    break;
                }
            }
            Ok(())
        });
        let Err(error) = written else {
            return Ok(());
        };
        if exceptions::is_instance(&*error, "java.io.IOException") {
            let message = format!("Can't write to or close output file {uri}");
            return Err(caused(picard_error(message), error).into());
        }
        // Any other exception leaves the incomplete dictionary behind.
        if !exceptions::is_instance(&*error, "java.lang.IllegalArgumentException") {
            return Err(error);
        }
        if let Err(e) = std::fs::remove_file(output) {
            let message = format!(
                "Unknown problem encountered, and failed to delete the incomplete output. {e}"
            );
            return Err(caused(picard_error(message), error).into());
        }
        let deleted = picard_error("Unknown problem. Partial dictionary file was deleted.");
        Err(caused(deleted, error).into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn a_checksum_file_that_cannot_be_opened_is_an_io_exception() {
        let root = std::env::temp_dir().join(format!("dictionary-md5-{}", std::process::id()));
        fs::create_dir(&root).unwrap();
        let path = |name: &str| root.join(name).to_str().unwrap().to_owned();
        fs::write(path("r.fa"), ">a\nACGT\n").unwrap();
        fs::create_dir(path("o.dict.md5")).unwrap();
        let mut job = CreateSequenceDictionary {
            input: Some(Ok(path("r.fa"))),
            output: Some(path("o.dict")),
            uri: Some("r.fa".into()),
            md5: true,
            ..CreateSequenceDictionary::new()
        };
        let error = job.doWork().unwrap_err();
        let error = exceptions::of(&*error);
        let output = path("o.dict");
        assert_eq!(
            error.toString().to_string(),
            format!("picard.PicardException: Can't write to or close output file file://{output}")
        );
        assert_eq!(
            error.getCause().unwrap().toString().to_string(),
            format!("java.nio.file.FileSystemException: {output}.md5: Is a directory")
        );
        // The dictionary itself is complete.
        let text = fs::read_to_string(&output).unwrap();
        assert!(text.contains("\tSN:a\tLN:4\t"), "{text}");
        fs::remove_dir_all(&root).unwrap();
    }
}
