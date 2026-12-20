//! Port of `picard/illumina/IlluminaBasecallsToFastq.java` (owner: T33C).

use ruhtsjdk::htsjdk::samtools::fastq::{BasicFastqWriter, FastqRecord};
use ruhtsjdk::htsjdk::samtools::util::{SequenceUtil, TrimmingUtil};
use ruhtsjdk::htsjdk::samtools::{Defaults, SAMUtils};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::fs::File;
use std::io::BufWriter;

use super::basecalls_converter::{Conversion, clip};
use crate::helpers::{
    hts_fastq::{flag, number, text},
    hts_illumina::{EXTRACT, eamss, info, integer},
    hts_records::{field, file},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::throwable;

const CLASS: &str = "picard.illumina.IlluminaBasecallsToFastq";

#[derive(Default)]
pub struct IlluminaBasecallsToFastq {
    casava: bool,
    prefix: String,
    adapters: Option<[Vec<u8>; 2]>,
    quality: Option<i32>,
    minimum: usize,
}

type Writer = BasicFastqWriter<BufWriter<File>>;

// ClusterToFastqWriter uses Files.newOutputStream directly. There is no
// assertFileIsWritable, and the command's CREATE_MD5_FILE never reaches
// this stream (it is set on an unused FastqWriterFactory).
fn open<T: Transport>(ch: &mut Channel<T>, prefix: &str, suffix: &str) -> Result<Writer, Fault> {
    let name = format!("{prefix}.{suffix}.fastq");
    let file = match File::create(&name) {
        Ok(f) => f,
        Err(_) => {
            let path = JavaString::of(&name);
            let error = bytes::nio_output_open_error(ch, &path);
            let Fault::Thrown(cause) = error else {
                return Err(error);
            };
            let uri = runtime::hts_path_uri_string(ch, &path)?
                .ok_or_else(|| Fault::Internal("output URI".into()))?;
            let msg = JavaString::of(&format!("Error opening file: {uri}"));
            let fault = throwable(
                ch,
                "htsjdk.samtools.util.RuntimeIOException",
                Some(&msg),
                Some(&cause),
            );
            runtime::token_release(ch, cause.id)?;
            return Err(fault);
        }
    };
    Ok(BasicFastqWriter::new(BufWriter::with_capacity(
        Defaults::BUFFER_SIZE as usize,
        file,
    )))
}

struct Cluster {
    key: String,
    reads: [FastqRecord; 3],
}

impl IlluminaBasecallsToFastq {
    fn record(
        &self,
        key: &str,
        pass: bool,
        end: Option<usize>,
        mut bases: Vec<u8>,
        mut q: Vec<u8>,
    ) -> Result<FastqRecord, Fault> {
        let name = if self.casava {
            let number = end.map(|n| (n + 1).to_string()).unwrap_or_default();
            let filtered = if pass { "N" } else { "Y" };
            format!("{key} {number}:{filtered}:0:")
        } else if let Some(end) = end {
            format!("{key}/{}", end + 1)
        } else {
            key.to_owned()
        };
        if let Some(end) = end {
            if let Some(limit) = self.quality {
                let n = (TrimmingUtil::findQualityTrimPoint(&q, limit) as usize).max(self.minimum);
                q.truncate(n);
                bases.truncate(n);
            }
            if let Some(adapters) = &self.adapters
                && let Some(index) = clip(&bases, &adapters[end])
            {
                q.truncate(index.max(self.minimum));
                bases.truncate(index.max(self.minimum));
            }
        }
        let sequence = std::str::from_utf8(&bases).map_err(|e| Fault::Internal(e.to_string()))?;
        let qualities =
            SAMUtils::phredToFastq(q.as_slice()).map_err(|e| Fault::Internal(e.to_string()))?;
        Ok(FastqRecord::new(
            Some(&name),
            Some(sequence),
            None,
            qualities.as_deref(),
        ))
    }

    fn collect<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        job: &Conversion,
        tile: u32,
    ) -> Result<Vec<Cluster>, Fault> {
        let pf = job.lane.filter(ch, tile)?;
        let positions = job.lane.positions(ch, tile)?;
        if pf.len() != positions.len() {
            return Err(Fault::Internal(
                "position count changed after preflight".into(),
            ));
        }
        let calls = job.lane.cycles(ch, tile, 1..=58, pf.len())?;
        let mut rows = Vec::new();
        for (i, (flag, (x, y))) in pf.into_iter().zip(positions).enumerate() {
            if !job.include_non_pf && flag == 0 {
                continue;
            }
            let key = format!("{}:1:{tile}:{x}:{y}", self.prefix);
            let (bases, q) = calls.cluster(i);
            let make = |range: std::ops::Range<usize>, end| {
                let b = bases[range.clone()].to_vec();
                let mut quals = q[range].to_vec();
                if job.apply_eamss {
                    eamss(&b, &mut quals);
                }
                self.record(&key, flag != 0, end, b, quals)
            };
            let reads = [
                make(0..25, Some(0))?,
                make(25..33, None)?,
                make(33..58, Some(1))?,
            ];
            rows.push(Cluster { key, reads });
        }
        if job.sorted {
            rows.sort_by(|a, b| a.key.cmp(&b.key));
        }
        Ok(rows)
    }
}

impl<T: Transport> Program<T> for IlluminaBasecallsToFastq {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let base = file(clp, EXTRACT, "BASECALLS_DIR")?;
        bytes::assert_directory_is_readable(clp.ch, &JavaString::of(&base))?;
        let mut errors = Vec::new();
        self.casava = matches!(field(clp,CLASS,"READ_NAME_FORMAT")?,Value::Enum{name,..} if name.eq_str("CASAVA_1_8"));
        let run = text(clp, CLASS, "RUN_BARCODE")?.unwrap_or_default();
        self.prefix = if self.casava {
            let machine = text(clp, CLASS, "MACHINE_NAME")?;
            let flowcell = text(clp, CLASS, "FLOWCELL_BARCODE")?;
            if machine.is_none() {
                errors.push(Some(JavaString::of(
                    "MACHINE_NAME is required when using Casava1.8-style read name headers.",
                )));
            }
            if flowcell.is_none() {
                errors.push(Some(JavaString::of(
                    "FLOWCELL_BARCODE is required when using Casava1.8-style read name headers.",
                )));
            }
            format!(
                "{}:{run}:{}",
                machine.unwrap_or_default(),
                flowcell.unwrap_or_default()
            )
        } else {
            run
        };
        match (text(clp,CLASS,"FIVE_PRIME_ADAPTER")?,text(clp,CLASS,"THREE_PRIME_ADAPTER")?) {
            (Some(five),Some(three))=>{
                let mut five=five.into_bytes();
                SequenceUtil::reverseComplementInPlace(&mut five);
                self.adapters=Some([three.into_bytes(),five]);
            }
            (None,None)=>(),
            _=>errors.push(Some(JavaString::of("THREE_PRIME_ADAPTER and FIVE_PRIME_ADAPTER must either both be null or both be set.")))
        }
        Ok((!errors.is_empty()).then_some(errors))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let raw = file(clp, CLASS, "OUTPUT_PREFIX")?;
        let prefix = runtime::file_absolute_path(clp.ch, &JavaString::of(&raw))?;
        let parent = bytes::file_parent(clp.ch, &prefix)?
            .ok_or_else(|| Fault::Internal("missing prefix parent".into()))?;
        bytes::assert_directory_is_writable(clp.ch, &parent)?;
        let prefix = prefix.to_string_lossy();
        let structure = text(clp, EXTRACT, "READ_STRUCTURE")?.unwrap_or_default();
        let middle = if structure == "25T8M25T" {
            "index_1"
        } else {
            "barcode_1"
        };
        let mut first = open(clp.ch, &prefix, "1")?;
        let mut second = open(clp.ch, &prefix, "2")?;
        let mut index = open(clp.ch, &prefix, middle)?;
        self.quality = number(clp, CLASS, "TRIMMING_QUALITY")?;
        self.minimum = integer(clp, CLASS, "MIN_TRIMMED_LENGTH")?;
        let base = file(clp, EXTRACT, "BASECALLS_DIR")?;
        let sorted = flag(clp, CLASS, "SORT")?;
        let job = Conversion::new(clp, CLASS, &base, sorted)?;
        info(clp.ch, CLASS, &format!("READ STRUCTURE IS {structure}"))?;
        let io = |e: std::io::Error| Fault::Internal(format!("FASTQ writer: {e}"));
        job.process(
            clp.ch,
            |ch, tile| self.collect(ch, &job, tile),
            |_, row| {
                let [a, b, c] = row.reads;
                first.write(&a).map_err(io)?;
                index.write(&b).map_err(io)?;
                second.write(&c).map_err(io)
            },
        )?;
        first.close().map_err(io)?;
        second.close().map_err(io)?;
        index.close().map_err(io)?;
        Ok(0)
    }
}
