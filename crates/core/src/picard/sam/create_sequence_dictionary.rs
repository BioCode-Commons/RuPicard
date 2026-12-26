use crate::helpers::{
    hts_fastq::{flag, number, text},
    hts_intervals::unmapped,
    hts_records::{common, field},
};
use crate::picard::{
    cmdline::command_line_program::{Clp, NativeResult, Program, check_files},
    nio::picard_hts_path::PicardHtsPath,
    util::sequence_dictionary_utils::SamSequenceRecordsIterator,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        SAMException, SAMSequenceDictionary, SAMSequenceDictionaryCodec, SAMSequenceRecord,
        reference::ReferenceSequenceFileFactory,
        util::{IOUtil, Md5CalculatingOutputStream, StringUtil},
    },
};
use rupicard_boundary::{
    channel::{Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_jdk::java::util::hash_set::HashSet;
use rupicard_spi::{
    arguments::{self, Handle, Target},
    runtime,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};
const CLASS: &str = "picard.sam.CreateSequenceDictionary";
const COLLECTION: &str =
    "picard.sam.CreateSequenceDictionary$CreateSeqDictReferenceArgumentCollection";

#[derive(Default)]
pub struct CreateSequenceDictionary {
    reference: Option<PicardHtsPath>,
    pub input: String,
    pub output: Option<String>,
    pub uri: Option<String>,
    pub assembly: Option<String>,
    pub species: Option<String>,
    pub alt_names: Option<String>,
    pub limit: i32,
    pub truncate: bool,
    pub md5: bool,
}

struct CreateSeqDictReferenceArgumentCollection {
    reference: HtsPath,
}
#[allow(non_snake_case)]
impl CreateSeqDictReferenceArgumentCollection {
    fn getHtsPath(&self) -> &HtsPath {
        &self.reference
    }
    fn getReferenceFile(&self) -> NativeResult<&Path> {
        Ok(self.reference.toPath()?)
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
    fn makeReferenceArgumentCollection(
        &self,
    ) -> NativeResult<CreateSeqDictReferenceArgumentCollection> {
        Ok(CreateSeqDictReferenceArgumentCollection {
            reference: HtsPath::new(&self.input)?,
        })
    }
    fn customCommandLineValidation(&mut self) -> NativeResult<()> {
        let reference = self.makeReferenceArgumentCollection()?;
        if self.uri.is_none() {
            self.uri = Some(reference.getHtsPath().getURIString().to_owned());
        }
        if self.output.is_none() {
            self.output = Some(
                ReferenceSequenceFileFactory::getDefaultDictionaryForReferenceSequence(
                    reference.getReferenceFile()?,
                )?
                .to_string_lossy()
                .into_owned(),
            );
        }
        Ok(())
    }
    fn getSamSequenceRecordsIterable(&self) -> NativeResult<SamSequenceRecordsIterator> {
        let mut it = SamSequenceRecordsIterator::new(Path::new(&self.input), self.truncate)?;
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
                return Err(
                    format!("Sequence name appears more than once in reference: {name}").into(),
                );
            }
            records.push(rec);
        }
        Ok(SAMSequenceDictionary::fromSequences(records)?)
    }
    fn loadContigAliasesMap(&self) -> NativeResult<BTreeMap<String, String>> {
        let Some(path) = self.alt_names.as_deref() else {
            return Ok(BTreeMap::new());
        };
        let mut raw = BTreeMap::<String, HashSet<String>>::new();
        let mut used = BTreeSet::new();
        let invalid = || format!("Can't read alias file {path}");
        let lines =
            IOUtil::slurpLines(File::open(path).map_err(|_| invalid())?).map_err(|_| invalid())?;
        for line in lines {
            if StringUtil::isBlank(Some(&line)) {
                continue;
            }
            let (name, alt) = line.split_once('\t').ok_or_else(invalid)?;
            if StringUtil::isBlank(Some(name)) || StringUtil::isBlank(Some(alt)) {
                return Err(invalid().into());
            }
            if name == alt {
                continue;
            }
            SAMSequenceRecord::validateSequenceName(alt).map_err(|_| invalid())?;
            if raw.contains_key(alt) || used.contains(name) {
                return Err(invalid().into());
            }
            raw.entry(name.to_owned())
                .or_default()
                .add(alt.to_owned())
                .map_err(|e| format!("{e:?}"))?;
            used.insert(alt.to_owned());
        }
        let mut aliases = BTreeMap::new();
        for (key, set) in raw {
            let vals = set
                .iter()
                .map_err(|e| format!("{e:?}"))?
                .map(String::as_str)
                .collect::<Vec<_>>();
            aliases.insert(key, vals.join(","));
        }
        Ok(aliases)
    }
    fn makeWriter(
        &self,
        output: &str,
        body: impl FnOnce(&mut dyn Write) -> NativeResult<()>,
    ) -> NativeResult<()> {
        let file = File::create_new(output)?;
        let mut out = BufWriter::new(file);
        let result = if self.md5 {
            let sidecar = format!("{output}.md5");
            let mut digest = Md5CalculatingOutputStream::new(&mut out, Some(Path::new(&sidecar)));
            let result = body(&mut digest);
            let closed = digest.close();
            result.and_then(|()| Ok(closed?))
        } else {
            body(&mut out)
        };
        let flushed = out.flush();
        if let Err(e) = result {
            // Picard only removes the partial dictionary in its
            // IllegalArgumentException handler. A bad sequence name, a
            // malformed index and other read failures leave the flushed
            // prefix in place, including any completed checksum sidecar.
            if !e
                .downcast_ref::<SAMException>()
                .is_some_and(|cause| cause.getClassName() == "java.lang.IllegalArgumentException")
            {
                return Err(e);
            }
            // Only remove our own incomplete output. A failed create_new never reaches this branch.
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                if let (Ok(a), Ok(b)) =
                    (out.get_ref().metadata(), std::fs::symlink_metadata(output))
                    && (a.dev(), a.ino()) == (b.dev(), b.ino())
                {
                    std::fs::remove_file(output)?;
                }
            }
            return Err("Unknown problem. Partial dictionary file was deleted.".into());
        }
        Ok(flushed?)
    }
    pub fn doWork(&mut self) -> NativeResult<()> {
        self.customCommandLineValidation()?;
        let output = self.output.as_deref().ok_or("Missing OUTPUT")?;
        if Path::new(output).try_exists()? {
            return Err(format!("{output} already exists.  Delete this file and try again, or specify a different output file.").into());
        }
        let mut inputs = vec![self.input.as_str()];
        inputs.extend(self.alt_names.as_deref());
        check_files(&inputs, Some(output))?;
        if self.md5 {
            check_files(&inputs, Some(&format!("{output}.md5")))?;
        }
        let aliases = self.loadContigAliasesMap()?;
        self.makeWriter(output, |out| {
            let mut line = Vec::new();
            SAMSequenceDictionaryCodec::new(&mut line).encodeHeaderLine(false)?;
            out.write_all(&line)?;
            // The Java iterable is lazy. It opens the reference and reads
            // the first sequence only after the header has been written.
            let mut it = self.getSamSequenceRecordsIterable()?;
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
        })
    }
}
impl<T: Transport> Program<T> for CreateSequenceDictionary {
    fn reference_hts_path(&mut self, clp: &mut Clp<'_, T>) -> Result<Option<PicardHtsPath>, Fault> {
        let Value::Object { handle, class } = clp.field("referenceSequence")? else {
            return Err(unmapped("referenceSequence"));
        };
        if !class.eq_str(COLLECTION) {
            return Err(unmapped(class));
        }
        let v = arguments::field_get(
            clp.ch,
            Target::Object(Handle(handle)),
            COLLECTION,
            "REFERENCE",
        )?;
        runtime::release(clp.ch, handle)?;
        let Value::HtsPath { raw, .. } = v else {
            return Err(unmapped("REFERENCE"));
        };
        self.reference = Some(PicardHtsPath::new(raw));
        Ok(self.reference.clone())
    }

    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        if matches!(field(clp, CLASS, "URI")?, Value::Null) {
            let uri = self
                .reference
                .as_ref()
                .ok_or_else(|| unmapped("REFERENCE"))?
                .uri_string(clp.ch)?;
            arguments::field_set(
                clp.ch,
                Target::Object(clp.carrier),
                CLASS,
                "URI",
                &Value::Str(uri),
            )?;
        }
        Ok(None)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let mut job = Self::new();
        job.output = match field(clp, CLASS, "OUTPUT")? {
            Value::Null => None,
            Value::HtsPath { raw, .. } => {
                Some(PicardHtsPath::new(raw).to_file(clp.ch)?.to_string_lossy())
            }
            _ => return Err(unmapped("OUTPUT")),
        };
        job.input = clp
            .reference_sequence
            .as_ref()
            .ok_or_else(|| unmapped("REFERENCE"))?
            .to_string_lossy();
        job.md5 = common(clp)?.create_md5_file;
        job.assembly = text(clp, CLASS, "GENOME_ASSEMBLY")?;
        job.species = text(clp, CLASS, "SPECIES")?;
        job.uri = text(clp, CLASS, "URI")?;
        job.alt_names = match field(clp, CLASS, "ALT_NAMES")? {
            Value::File(path) => Some(path.to_string_lossy()),
            Value::Null => None,
            _ => return Err(unmapped("ALT_NAMES")),
        };
        job.limit =
            number(clp, CLASS, "NUM_SEQUENCES")?.ok_or_else(|| unmapped("NUM_SEQUENCES"))?;
        job.truncate = flag(clp, CLASS, "TRUNCATE_NAMES_AT_WHITESPACE")?;
        job.doWork()
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
