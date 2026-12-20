//! Indexed .vcf.gz/.vcf.bgz output for the arrays commands. RuHTSJDK
//! supplies the header, encoder and Tabix index. Use the same JVM compressor
//! for both files, counting completed members before indexing each record.
use super::{hts_records::exception, hts_vcf::unmapped};
use crate::picard::picard_exception::throwable;
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        util::{BlockCompressedFilePointerUtil as Pointer, BlockCompressedStreamConstants as Bgzf},
    },
    tribble::{
        index::{
            Index, IndexCreator,
            tabix::{TabixFormat, TabixIndexCreator},
        },
        util::LittleEndianOutputStream,
    },
    variant::{
        variantcontext::{VariantAttribute, VariantContext, writer::VCFWriter},
        vcf::{VCFEncoder, VCFHeader},
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bgzf, bytes, runtime};
use std::{fs::File, io::Write};

const BLOCK: usize = Bgzf::DEFAULT_UNCOMPRESSED_BLOCK_SIZE;

struct Blocks {
    file: File,
    stream: bgzf::Stream,
    address: i64,
    pending: Vec<u8>,
}

impl Blocks {
    fn open<T: Transport>(
        ch: &mut Channel<T>,
        path: &JavaString,
        level: i32,
        index_for: Option<&JavaString>,
    ) -> Result<Self, Fault> {
        let file = match File::create(path.to_string_lossy()) {
            Ok(file) => file,
            Err(_) => {
                let cause = match bytes::nio_output_open_error(ch, path) {
                    Fault::Thrown(t)
                        if runtime::token_instanceof(ch, t.id, "java.io.IOException")? =>
                    {
                        t
                    }
                    f => return Err(f),
                };
                let message = if let Some(vcf) = index_for {
                    let uri = runtime::hts_path_uri_string(ch, vcf)?
                        .ok_or_else(|| unmapped("missing VCF URI"))?;
                    format!("Unable to close index for {}", uri.to_string_lossy())
                } else {
                    format!("File not found: {}", path.to_string_lossy())
                };
                return Err(throwable(
                    ch,
                    "htsjdk.samtools.util.RuntimeIOException",
                    Some(&JavaString::of(&message)),
                    Some(&cause),
                ));
            }
        };
        Ok(Self {
            file,
            stream: bgzf::Stream::open(ch, level)?,
            address: 0,
            pending: Vec::with_capacity(BLOCK),
        })
    }
    fn pointer(&self) -> Result<i64, Fault> {
        Pointer::makeFilePointer(self.address, self.pending.len() as i32).map_err(unmapped)
    }
    fn block<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        let data = self.stream.compress(ch, &self.pending)?;
        self.file.write_all(data).map_err(unmapped)?;
        self.address += data.len() as i64;
        self.pending.clear();
        Ok(())
    }
    fn append<T: Transport>(&mut self, ch: &mut Channel<T>, mut bytes: &[u8]) -> Result<(), Fault> {
        while !bytes.is_empty() {
            let n = (BLOCK - self.pending.len()).min(bytes.len());
            self.pending.extend_from_slice(&bytes[..n]);
            bytes = &bytes[n..];
            if self.pending.len() == BLOCK {
                self.block(ch)?;
            }
        }
        Ok(())
    }
    fn finish<T: Transport>(mut self, ch: &mut Channel<T>) -> Result<i64, Fault> {
        if !self.pending.is_empty() {
            self.block(ch)?;
        }
        let end = self.pointer()?;
        self.stream.close(ch)?;
        self.file
            .write_all(&Bgzf::EMPTY_GZIP_BLOCK)
            .map_err(unmapped)?;
        Ok(end)
    }
}

// VCFEncoder.formatVCFDouble and QUAL use String.format. The only new
// floating INFO values in these commands are the recalculated frequencies.
fn numbers<T: Transport>(
    ch: &mut Channel<T>,
    rows: &[VariantContext],
) -> Result<Vec<String>, Fault> {
    let mut pattern = String::new();
    let mut args = vec![];
    for row in rows {
        if row.hasLog10PError() {
            pattern.push_str("%.2f");
            args.push(Value::double(row.getPhredScaledQual()));
        }
        pattern.push('\t');
        if let Some(af) = row.getAttribute("AF") {
            let list = match af {
                VariantAttribute::List(v) => v.as_slice(),
                _ => std::slice::from_ref(af),
            };
            for (i, field) in list.iter().enumerate() {
                let VariantAttribute::Double(x) = field else {
                    continue;
                };
                if i != 0 {
                    pattern.push(',');
                }
                if x.abs() < 1e-20 {
                    pattern.push_str("0.00");
                    continue;
                }
                pattern.push_str(if *x < 0.01 {
                    "%.3e"
                } else if *x < 1. {
                    "%.3f"
                } else {
                    "%.2f"
                });
                args.push(Value::double(*x));
            }
        }
        pattern.push('\n');
    }
    let result = runtime::format_us(ch, &pattern, &args)?.to_string_lossy();
    Ok(result.lines().map(str::to_owned).collect())
}

pub(crate) struct Writer {
    body: Blocks,
    index: TabixIndexCreator<'static>,
    encoder: VCFEncoder,
    path: JavaString,
    level: i32,
    rows: Vec<VariantContext>,
}

impl Writer {
    pub(crate) fn open<T: Transport>(
        ch: &mut Channel<T>,
        output: &JavaString,
        level: i32,
        dict: Option<SAMSequenceDictionary>,
        make_header: impl FnOnce(&mut Channel<T>) -> Result<VCFHeader, Fault>,
    ) -> Result<Self, Fault> {
        let mut body = Blocks::open(ch, output, level, None)?;
        let index = TabixIndexCreator::withOwnedDictionary(dict, TabixFormat::VCF);
        let path = output.clone();
        let header = match make_header(ch) {
            Ok(header) => header,
            Err(f) => return Self::close(ch, body, index, &path, level, Err(f)),
        };
        let mut text = String::new();
        VCFWriter::writeHeaderTo(
            &header,
            &mut text,
            VCFWriter::getVersionLine(),
            &output.to_string_lossy(),
        )
        .map_err(unmapped)?;
        body.append(ch, &super::hts_vcf::vcf_bytes(&text))?;
        let encoder = VCFEncoder::new(header, false, false);
        Ok(Self {
            body,
            index,
            encoder,
            path,
            level,
            rows: vec![],
        })
    }
    pub(crate) fn add<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        row: VariantContext,
        boundary: bool,
    ) -> Result<(), Fault> {
        self.rows.push(row);
        if self.rows.len() >= 128 || boundary {
            self.drain(ch)?;
        }
        Ok(())
    }
    fn drain<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<(), Fault> {
        if self.rows.is_empty() {
            return Ok(());
        }
        let texts = numbers(ch, &self.rows)?;
        if texts.len() != self.rows.len() {
            return Err(Fault::Internal("short VCF format response".into()));
        }
        for (vc, text) in self.rows.drain(..).zip(texts) {
            self.index
                .addFeature(&vc, self.body.pointer()?)
                .map_err(|e| {
                    let msg = e.to_string();
                    if msg.starts_with("Features added out of order:")
                        || msg.starts_with("Sequence ")
                    {
                        exception(ch, "java.lang.IllegalArgumentException", Some(msg))
                    } else {
                        unmapped(e)
                    }
                })?;
            let line = self
                .encoder
                .encode(&vc)
                .map_err(|e| exception(ch, e.className(), e.getMessage().map(str::to_owned)))?;
            let (q, af) = text
                .split_once('\t')
                .ok_or_else(|| Fault::Internal("missing VCF separator".into()))?;
            let mut columns: Vec<_> = line.splitn(9, '\t').collect();
            if !q.is_empty() {
                columns[5] = q.strip_suffix(".00").unwrap_or(q);
            }
            let allele;
            if !af.is_empty() {
                allele = columns[7]
                    .split(';')
                    .map(|s| {
                        if s.starts_with("AF=") {
                            format!("AF={af}")
                        } else {
                            s.to_owned()
                        }
                    })
                    .collect::<Vec<_>>()
                    .join(";");
                columns[7] = &allele;
            }
            self.body
                .append(ch, &super::hts_vcf::vcf_bytes(&columns.join("\t")))?;
            self.body.append(ch, b"\n")?;
        }
        Ok(())
    }
    /// The try-with-resources close also indexes completed records when a
    /// later transformation fails. A queued earlier error wins.
    pub(crate) fn finish<T: Transport>(
        mut self,
        ch: &mut Channel<T>,
        result: Result<(), Fault>,
    ) -> Result<(), Fault> {
        let result = self.drain(ch).and(result);
        Self::close(ch, self.body, self.index, &self.path, self.level, result)
    }
    fn close<T: Transport, R>(
        ch: &mut Channel<T>,
        body: Blocks,
        mut index: TabixIndexCreator<'static>,
        path: &JavaString,
        level: i32,
        result: Result<R, Fault>,
    ) -> Result<R, Fault> {
        let closed = (|| {
            let end = body.finish(ch)?;
            let index = index.finalizeIndex(end).map_err(unmapped)?;
            let mut raw = vec![];
            index
                .write(&mut LittleEndianOutputStream::new(&mut raw))
                .map_err(unmapped)?;
            let absolute = runtime::file_absolute_path(ch, path)?;
            let tbi = JavaString::of(&format!("{}.tbi", absolute.to_string_lossy()));
            let mut tabix = Blocks::open(ch, &tbi, level, Some(path))?;
            tabix.append(ch, &raw)?;
            tabix.finish(ch)?;
            Ok(())
        })();
        if let (Err(Fault::Thrown(first)), Err(Fault::Thrown(second))) = (&result, &closed) {
            runtime::token_suppress(ch, first.id, second.id)?;
        }
        let value = result?;
        closed.map(|()| value)
    }
}
