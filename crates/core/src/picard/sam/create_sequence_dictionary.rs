//! Port of `picard/sam/CreateSequenceDictionary.java` (owner: T06).

use crate::helpers::{
    hts_fastq::{flag, number, text},
    hts_intervals::unmapped,
    hts_records::{common, field},
    hts_records2::sam_error,
};
use crate::picard::{
    cmdline::command_line_program::{Clp, Program},
    nio::picard_hts_path::PicardHtsPath,
    picard_exception::{picard_exception, picard_exception_from, throwable},
};
use ruhtsjdk::htsjdk::samtools::{
    SAMSequenceDictionaryCodec, SAMSequenceRecord,
    reference::ReferenceSequenceFileFactory,
    util::{IOUtil, Md5CalculatingOutputStream, StringUtil},
};
use rupicard_boundary::{
    batch::{self, Caps},
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    arguments::{self, Handle, Target},
    bytes,
    functions::{self, Digest, History, Key},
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
}

fn alias_error<T: Transport>(
    ch: &mut Channel<T>,
    path: &JavaString,
    message: String,
    cause: Option<Fault>,
) -> Fault {
    let token = match cause {
        None => None,
        Some(Fault::Thrown(t)) => Some(t),
        Some(e) => return e,
    };
    match throwable(
        ch,
        "java.io.IOException",
        Some(&JavaString::of(&message)),
        token.as_ref(),
    ) {
        Fault::Thrown(t) => picard_exception_from(
            ch,
            &JavaString::of(&format!("Can't read alias file {path}")),
            &t,
        ),
        f => f,
    }
}

// Only each individual set is iterated by Picard. Preserve even duplicate
// additions for the JVM's order service. The outer map is lookup-only.
fn aliases<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    path: &JavaString,
) -> Result<BTreeMap<String, String>, Fault> {
    let mut raw: BTreeMap<String, Vec<String>> = BTreeMap::new();
    let mut used = BTreeSet::new();
    let input = File::open(path.to_string_lossy()).map_err(unmapped)?;
    for line in IOUtil::slurpLines(input).map_err(unmapped)? {
        if StringUtil::isBlank(Some(&line)) {
            continue;
        }
        let Some((name, alt)) = line.split_once('\t') else {
            return Err(alias_error(
                ch,
                path,
                format!("tabulation missing in {line}"),
                None,
            ));
        };
        if StringUtil::isBlank(Some(name)) {
            return Err(alias_error(
                ch,
                path,
                format!("empty contig in {line}"),
                None,
            ));
        }
        if StringUtil::isBlank(Some(alt)) {
            return Err(alias_error(
                ch,
                path,
                format!("empty alternative name in {line}"),
                None,
            ));
        }
        if alt == name {
            continue;
        }
        if let Err(e) = SAMSequenceRecord::validateSequenceName(alt) {
            let cause = sam_error(ch, &e);
            return Err(alias_error(
                ch,
                path,
                format!("Illegal alternative reference sequence name in {line}"),
                Some(cause),
            ));
        }
        if raw.contains_key(alt) {
            return Err(alias_error(
                ch,
                path,
                format!("alternate name {alt} previously defined as a contig in {line}"),
                None,
            ));
        }
        if used.contains(name) {
            return Err(alias_error(
                ch,
                path,
                format!("contig  {name} previously defined as an alternate name in {line}"),
                None,
            ));
        }
        used.insert(alt.to_owned());
        raw.entry(name.to_owned()).or_default().push(alt.to_owned());
    }
    let histories: Vec<_> = raw
        .values()
        .map(|names| {
            let mut h = History::new();
            let set = h.set(None);
            for name in names {
                let k = h.key(Key::Value(Value::Str(JavaString::of(name))));
                h.put(set, k);
            }
            h.ask(set);
            h
        })
        .collect();
    let orders = functions::orders(ch, caps, &histories)?;
    raw.into_iter()
        .zip(orders)
        .map(|((name, values), sets)| {
            let [order] = sets.as_slice() else {
                return Err(unmapped("alias set count"));
            };
            let names = order
                .iter()
                .map(|&i| {
                    values
                        .get(i as usize)
                        .map(String::as_str)
                        .ok_or_else(|| unmapped("alias index"))
                })
                .collect::<Result<Vec<_>, Fault>>()?;
            Ok((name, names.join(",")))
        })
        .collect()
}

struct Options {
    truncate: bool,
    limit: i32,
    assembly: Option<String>,
    species: Option<String>,
    uri: String,
    aliases: BTreeMap<String, String>,
}

impl Options {
    fn encode<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        input: &str,
        out: &mut impl Write,
    ) -> Result<(), Fault> {
        SAMSequenceDictionaryCodec::new(&mut *out)
            .encodeHeaderLine(false)
            .map_err(unmapped)?;
        let mut line = Vec::new();
        let mut reference =
            ReferenceSequenceFileFactory::getReferenceSequenceFileTruncated(input, self.truncate)
                .map_err(|e| sam_error(ch, &e))?;
        let mut pending = reference.nextSequence().map_err(|e| sam_error(ch, &e))?;
        let digest = Digest::new(ch, "MD5")?;
        let result = (|| {
            let mut written = 0i32;
            while pending.is_some() && written < self.limit.max(1) {
                let mut records = Vec::new();
                let mut bases = Vec::new();
                let mut size = 0;
                let mut failure = None;
                while let Some(mut seq) = pending.take() {
                    let rec = match SAMSequenceRecord::new(seq.getName(), seq.length()) {
                        Ok(r) => r,
                        Err(e) => {
                            failure = Some(sam_error(ch, &e));
                            break;
                        }
                    };
                    StringUtil::toUpperCaseInPlace(seq.getBasesMut());
                    // The source iterator reads the next sequence before
                    // returning this one, even at the requested limit.
                    pending = match reference.nextSequence() {
                        Ok(next) => next,
                        Err(e) => {
                            failure = Some(sam_error(ch, &e));
                            break;
                        }
                    };
                    size += seq.getBases().len();
                    records.push(rec);
                    bases.push(seq);
                    written = written.wrapping_add(1);
                    if written >= self.limit
                        || size >= caps.bytes as usize
                        || records.len() >= caps.records as usize
                    {
                        break;
                    }
                }
                let slices: Vec<_> = bases.iter().map(|seq| seq.getBases()).collect();
                let hashes = digest.hash(ch, caps, &slices)?;
                for (mut rec, hash) in records.into_iter().zip(hashes) {
                    let md5 = format!("{:0>32}", hash.to_string_lossy());
                    rec.setMd5(Some(&md5));
                    rec.setAssembly(self.assembly.as_deref());
                    rec.setAttribute("UR", Some(&self.uri));
                    rec.setSpecies(self.species.as_deref());
                    if let Some(alt) = rec.getSequenceName().and_then(|s| self.aliases.get(s)) {
                        rec.setAttribute("AN", Some(alt));
                    }
                    // makeWriter uses HTSJDK AsciiWriter. Apply its low-byte
                    // conversion to complete records before computing the MD5.
                    line.clear();
                    SAMSequenceDictionaryCodec::new(&mut line)
                        .encodeSequenceRecord(&rec)
                        .map_err(unmapped)?;
                    if line.is_ascii() {
                        out.write_all(&line).map_err(unmapped)?;
                    } else {
                        let text = std::str::from_utf8(&line).map_err(unmapped)?;
                        out.write_all(&StringUtil::stringToBytes(text))
                            .map_err(unmapped)?;
                    }
                }
                if let Some(f) = failure {
                    return Err(f);
                }
            }
            Ok(())
        })();
        result.and(runtime::release(ch, digest.handle()))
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
        let Value::HtsPath { raw, .. } = field(clp, CLASS, "OUTPUT")? else {
            return Err(unmapped("OUTPUT"));
        };
        let path = PicardHtsPath::new(raw);
        let output = path.to_file(clp.ch)?;
        if runtime::file_test(clp.ch, runtime::FileOp::Exists, &output)? {
            let uri = path.uri_string(clp.ch)?;
            return Err(picard_exception(
                clp.ch,
                &JavaString::of(&format!(
                    "{uri} already exists.  Delete this file and try again, or specify a different output file."
                )),
            ));
        }
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let requested = std::env::var_os(batch::ENV);
        let requested = batch::requested(&requested.as_deref().into_iter().collect::<Vec<_>>())
            .map_err(Fault::Internal)?;
        let caps = batch::caps(requested, runtime::memory(clp.ch)?.max.max(0) as u64);
        let aliases = match field(clp, CLASS, "ALT_NAMES")? {
            Value::Null => BTreeMap::new(),
            Value::File(path) => aliases(clp.ch, &caps, &path)?,
            _ => return Err(unmapped("ALT_NAMES")),
        };
        let opts = Options {
            truncate: flag(clp, CLASS, "TRUNCATE_NAMES_AT_WHITESPACE")?,
            limit: number(clp, CLASS, "NUM_SEQUENCES")?.ok_or_else(|| unmapped("NUM_SEQUENCES"))?,
            assembly: text(clp, CLASS, "GENOME_ASSEMBLY")?,
            species: text(clp, CLASS, "SPECIES")?,
            uri: text(clp, CLASS, "URI")?.ok_or_else(|| unmapped("URI"))?,
            aliases,
        };
        let input = clp
            .reference_sequence
            .as_ref()
            .ok_or_else(|| unmapped("REFERENCE"))?
            .to_string_lossy();
        let md5 = common(clp)?.create_md5_file;
        let output = output.to_string_lossy();
        // No Java operation for CREATE_NEW. Never probe a failed create
        // using an operation that could overwrite a concurrently made file.
        let file = File::create_new(&output).map_err(unmapped)?;
        let mut out = BufWriter::new(file);
        let (result, closed) = if md5 {
            let name = format!("{output}.md5");
            let mut stream = Md5CalculatingOutputStream::new(&mut out, Some(Path::new(&name)));
            let result = opts.encode(clp.ch, &caps, &input, &mut stream);
            (result, stream.close())
        } else {
            let result = opts.encode(clp.ch, &caps, &input, &mut out);
            (result, out.flush())
        };
        result?;
        closed.map_err(unmapped)?;
        Ok(0)
    }
}
