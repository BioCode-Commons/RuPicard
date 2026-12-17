//! Port of `picard/sam/DownsampleSam.java` (owner: T03).
use crate::helpers::hts_records2::record_error;
use crate::helpers::{hts_records as hts, hts_records3 as records, hts_sort::info};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::nio::picard_hts_path::PicardHtsPath;
use crate::picard::picard_exception::picard_exception_from;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord, SamReaderError, util::Murmur3};
use ruhtsjdk::htsjdk::samtools::{SamInputResource, SamReader, ValidationStringency};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_boundary::{batch::Caps, channel::Channel};
use rupicard_spi::functions::{self, Container, JavaRandom, Key, Order, Step};
use rupicard_spi::{bytes, runtime};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;

const CLASS: &str = "picard.sam.DownsampleSam";

#[derive(Default)]
pub struct DownsampleSam;

fn path<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<JavaString, Fault> {
    let Value::HtsPath { raw, .. } = hts::field(clp, CLASS, key)? else {
        return Err(Fault::Internal(format!("missing path {key}")));
    };
    PicardHtsPath::new(raw).to_file(clp.ch)
}

impl<T: Transport> Program<T> for DownsampleSam {
    // The anonymous reference collection reserves -R for RANDOM_SEED. Its
    // REFERENCE_SEQUENCE field defaults to null and is outside these rules.
    fn reference_hts_path(
        &mut self,
        _clp: &mut Clp<'_, T>,
    ) -> Result<Option<PicardHtsPath>, Fault> {
        Ok(None)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let opts = hts::common(clp)?;
        let input = path(clp, "INPUT")?.to_string_lossy();
        let output = path(clp, "OUTPUT")?;
        bytes::assert_file_is_writable(clp.ch, &output)?;
        let output = output.to_string_lossy();
        let Value::Double(probability) = hts::field(clp, CLASS, "PROBABILITY")? else {
            return Err(Fault::Internal("missing PROBABILITY".into()));
        };
        let Value::Int(seed) = hts::field(clp, CLASS, "RANDOM_SEED")? else {
            return Err(Fault::Internal("missing RANDOM_SEED".into()));
        };
        let Value::Double(accuracy) = hts::field(clp, CLASS, "ACCURACY")? else {
            return Err(Fault::Internal("missing ACCURACY".into()));
        };
        let p = f64::from_bits(probability);
        let templates = (1.0 / f64::from_bits(accuracy)).ceil() as usize;
        let Value::Enum { name, .. } = hts::field(clp, CLASS, "STRATEGY")? else {
            return Err(Fault::Internal("missing STRATEGY".into()));
        };
        let strategy = name.to_string_lossy();
        let metrics = match hts::field(clp, CLASS, "METRICS_FILE")? {
            Value::HtsPath { raw, .. } => Some(PicardHtsPath::new(raw)),
            Value::Null => None,
            _ => return Err(Fault::Internal("bad METRICS_FILE".into())),
        };
        if p == 1.0 {
            warn(
                clp.ch,
                "Running DownsampleSam with PROBABILITY=1! This will likely just recreate the input file.",
            )?;
        }
        if p == 0.0 {
            warn(
                clp.ch,
                "Running DownsampleSam with PROBABILITY=0! This will create an empty file.",
            )?;
        }
        let mut reader = crate::helpers::hts_pipeline2::factory()
            .setValidationStringency(
                ValidationStringency::valueOf(&opts.validation_stringency)
                    .map_err(Fault::Internal)?,
            )
            .openResource(SamInputResource::ofPath(input))
            .map_err(|e| hts::exception(clp.ch, e.className(), e.getMessage()))?;
        let mut header = reader
            .getFileHeader()
            .ok_or_else(|| Fault::Internal("missing SAM header".into()))?
            .tryClone()
            .map_err(|e| hts::write_error(clp.ch, e.into(), &output))?;
        let caps = hts::order_caps(clp.ch)?;
        let seed = if strategy == "HighAccuracy" {
            seed
        } else {
            check_seed(clp.ch, &caps, &header, seed)?
        };
        let mut pg = records::program(clp, &header, "DownsampleSam")?;
        let ch = &mut *clp.ch;
        let text = runtime::to_string(ch, &Value::Int(seed))?;
        pg.setAttribute("rs", Some(&text.to_string_lossy()));
        header
            .addProgramRecord(pg)
            .map_err(|e| hts::exception(ch, "java.lang.IllegalArgumentException", Some(e)))?;
        let mut writer = hts::writer_with_header(ch, header.into(), &output, &opts)?;
        let mut totals = Yield::default();
        let mut sampler = Sampler::new(strategy.as_str(), p, seed, templates, caps);
        let result = (|| {
            let mut progress = records::Progress::new(ch, CLASS, "Wrote")?;
            let mut iter = reader.iterator().map_err(|e| hts::read_error(ch, e))?;
            writer.pipeline(ch, &output, &opts, |ch, writer| {
                sampler.sample(ch, &mut iter, |ch, mut rec| {
                    writer.add(ch, &mut rec, &output)?;
                    if metrics.is_some() {
                        totals.accept(ch, &rec)?;
                    }
                    progress.sync_before_record(ch, writer, &output)?;
                    progress.record(ch, &rec)
                })?;
                Ok(())
            })?;
            writer.close(ch, &output)
        })();
        let (accepted, seen) = (sampler.accepted, sampler.seen);
        sampler.random.release(ch)?;
        if let Err(e) = result {
            writer.abandon(ch)?;
            return Err(e);
        }
        let _ = reader.close();
        info(ch, CLASS, "Finished downsampling.")?;
        let fraction = runtime::decimal_format(ch, "0.00%", accepted as f64 / seen as f64)?;
        info(
            ch,
            CLASS,
            &format!("Kept {accepted} out of {seen} reads ({fraction})."),
        )?;
        if let Some(path) = metrics {
            totals.write(clp, &path)?;
        }
        Ok(0)
    }
}

fn warn<T: Transport>(ch: &mut Channel<T>, msg: &str) -> Result<(), Fault> {
    runtime::log(
        ch,
        CLASS,
        runtime::Level::Warning,
        None,
        &[Value::Str(JavaString::of(msg))],
    )?;
    ch.flush()
}

fn check_seed<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    header: &SAMFileHeader,
    user: i32,
) -> Result<i32, Fault> {
    let mut seed = user;
    let mut previous = BTreeSet::new();
    for pg in header
        .getProgramRecords()
        .iter()
        .filter(|pg| pg.getProgramName() == Some("DownsampleSam"))
    {
        if let Some(text) = pg.getAttribute("rs") {
            let Value::Int(n) =
                runtime::parse_number(ch, runtime::Number::Integer, &JavaString::of(text))?
            else {
                return Err(Fault::Internal("invalid seed type".into()));
            };
            previous.insert(n);
        } else {
            let hash =
                functions::program_hash(ch, pg.getId().unwrap_or_default(), pg.getAttributes())?;
            let mut rng = JavaRandom::new(i64::from(hash), caps);
            seed = rng.ints(ch, 1)?[0];
            rng.release(ch)?;
            warn(
                ch,
                "DownsampleSam has been run before on this data, but the previous seed was not recorded.  The used seed will be changed to minimize the chance of using the same seed as in a previous run.",
            )?;
        }
    }
    let mut rng = JavaRandom::new(i64::from(seed), caps);
    while previous.contains(&seed) {
        seed = rng.ints(ch, 1)?[0];
        warn(
            ch,
            &format!(
                "DownsampleSam has been run before on this data with the seed {seed}.  The random seed will be changed to avoid using the same seed as previously."
            ),
        )?;
    }
    rng.release(ch)?;
    if user != seed {
        warn(ch, &format!("RANDOM_SEED has been changed to {seed}."))?;
    }
    Ok(seed)
}

// HTSJDK ConstantMemoryDownsamplingIterator filters on a signed Murmur3
// threshold. Chained feeds its accepted records into the template sampler.
struct Sampler {
    caps: Caps,
    random: JavaRandom,
    filter: Option<(Murmur3, i32)>,
    constant: bool,
    target: f64,
    templates: usize,
    accepted: i64,
    seen: i64,
}
impl Sampler {
    fn new(mode: &str, p: f64, seed: i32, templates: usize, caps: Caps) -> Self {
        let filter = (mode != "HighAccuracy").then(|| {
            let adjusted = if mode == "Chained" {
                (p + 3.3 * (p / 50000.0).sqrt()).min(1.0)
            } else {
                p
            };
            let rounded = (f64::from(u32::MAX) * adjusted).round() as i64;
            (Murmur3::new(seed), i32::MIN.wrapping_add(rounded as i32))
        });
        Self {
            random: JavaRandom::new(i64::from(seed), &caps),
            caps,
            filter,
            constant: mode == "ConstantMemory",
            target: p,
            templates,
            accepted: 0,
            seen: 0,
        }
    }
    fn advance<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        it: &mut impl Iterator<Item = Result<SAMRecord, SamReaderError>>,
    ) -> Result<Option<SAMRecord>, Fault> {
        for rec in it {
            let rec = rec.map_err(|e| hts::read_error(ch, e))?;
            self.seen = self.seen.wrapping_add(1);
            if self.filter.as_ref().is_none_or(|(hasher, limit)| {
                hasher.hashUnencodedChars(rec.getReadName().unwrap_or_default()) <= *limit
            }) {
                return Ok(Some(rec));
            }
        }
        Ok(None)
    }

    fn sample<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        it: &mut impl Iterator<Item = Result<SAMRecord, SamReaderError>>,
        mut emit: impl FnMut(&mut Channel<T>, SAMRecord) -> Result<(), Fault>,
    ) -> Result<(), Fault> {
        let mut next = self.advance(ch, it)?;
        if self.constant {
            while let Some(rec) = next {
                next = self.advance(ch, it)?;
                self.accepted = self.accepted.wrapping_add(1);
                emit(ch, rec)?;
            }
            return Ok(());
        }
        let mut decisions = BTreeMap::<String, bool>::new();
        let (mut kept, mut total) = (0i64, 0i64);
        let mut pending = None;
        while next.is_some() {
            // Chained resets the inner counts after it has skipped the initial
            // rejects. Its next() always reads through to the next survivor.
            let before = self.seen;
            let mut names = Vec::new();
            let mut chunk = Vec::new();
            while names.len() < self.templates
                && let Some(rec) = next.take()
            {
                let name = rec.getReadName().unwrap_or_default();
                if !decisions.contains_key(name) {
                    names.push(name.to_owned());
                    decisions.insert(name.to_owned(), false);
                }
                chunk.push(rec);
                if self.filter.is_none() && names.len() == self.templates {
                    break;
                }
                next = self.advance(ch, it)?;
            }
            let proportion = if self.filter.is_some() {
                let observed = self.seen - before + i64::from(next.is_none());
                (self.target / (chunk.len() as f64 / observed as f64)).clamp(0.0, 1.0)
            } else {
                self.target
            };
            let raw = names.len() as f64 * proportion;
            let take = if (kept as f64 / total as f64) < proportion {
                raw.ceil()
            } else {
                raw.floor()
            } as usize;
            let steps = names
                .iter()
                .map(|s| Step::Put(Key::Value(Value::Str(JavaString::of(s)))))
                .collect::<Vec<_>>();
            let mut set = Order::new(Container::HashSet(None));
            let order = set.after(ch, &self.caps, &steps)?;
            set.release(ch)?;
            let indices = self.random.shuffle(ch, names.len())?;
            for &i in &indices[names.len() - take..] {
                decisions.insert(names[order[i] as usize].clone(), true);
            }
            total = total.wrapping_add(names.len() as i64);
            kept = kept.wrapping_add(take as i64);
            for r in chunk {
                if decisions[r.getReadName().unwrap_or_default()] {
                    self.accepted = self.accepted.wrapping_add(1);
                    if let Some(previous) = pending.replace(r) {
                        emit(ch, previous)?;
                    }
                }
            }
            if self.filter.is_none() && next.is_none() {
                next = self.advance(ch, it)?;
            }
        }
        if let Some(last) = pending {
            emit(ch, last)?;
        }
        Ok(())
    }
}

// QualityYieldMetricsCollector(true, false, false). The output is opened via
// Files.newBufferedWriter in stock, distinct from MetricsFile.write(File).
#[derive(Default)]
struct Yield {
    reads: [i64; 2],
    bases: [i64; 2],
    q20: [i64; 2],
    q30: [i64; 2],
    sum: [i64; 2],
}
impl Yield {
    fn accept<T: Transport>(&mut self, ch: &mut Channel<T>, r: &SAMRecord) -> Result<(), Fault> {
        if r.isSecondaryOrSupplementary() {
            return Ok(());
        }
        let oq = r
            .getOriginalBaseQualities()
            .map_err(|e| record_error(ch, e))?;
        let qualities = oq
            .as_deref()
            .or_else(|| r.getBaseQualities())
            .unwrap_or_default();
        for i in 0..=usize::from(!r.getReadFailsVendorQualityCheckFlag()) {
            self.reads[i] = self.reads[i].wrapping_add(1);
            self.bases[i] = self.bases[i].wrapping_add(i64::from(r.getReadLength()));
            for &q in qualities {
                let q = q as i8;
                self.q20[i] = self.q20[i].wrapping_add(i64::from(q >= 20));
                self.q30[i] = self.q30[i].wrapping_add(i64::from(q >= 30));
                self.sum[i] = self.sum[i].wrapping_add(i64::from(q));
            }
        }
        Ok(())
    }
    fn write<T: Transport>(&self, clp: &mut Clp<'_, T>, path: &PicardHtsPath) -> Result<(), Fault> {
        let file = path.to_file(clp.ch)?;
        let mut out = match std::fs::File::create(file.to_string_lossy()) {
            Ok(f) => f,
            Err(e) => match bytes::write_text(clp.ch, bytes::Write::BufferedWriter, &file, &[]) {
                Err(Fault::Thrown(t))
                    if runtime::token_instanceof(clp.ch, t.id, "java.io.IOException")? =>
                {
                    let uri = path.uri_string(clp.ch)?;
                    return Err(picard_exception_from(
                        clp.ch,
                        &JavaString::of(&format!(
                            "Encountered an error while writing the metrics file: {uri}"
                        )),
                        &t,
                    ));
                }
                Err(f) => return Err(f),
                Ok(()) => return Err(Fault::Internal(format!("metrics open changed after {e}"))),
            },
        };
        let mut text = String::new();
        for h in clp.default_headers() {
            text.push_str(&format!("## htsjdk.samtools.metrics.StringHeader\n# {h}\n"));
        }
        text.push_str(concat!("\n## METRICS CLASS\tpicard.analysis.CollectQualityYieldMetrics$QualityYieldMetrics\n",
            "TOTAL_READS\tPF_READS\tREAD_LENGTH\tTOTAL_BASES\tPF_BASES\tQ20_BASES\tPF_Q20_BASES\tQ30_BASES\tPF_Q30_BASES\tQ20_EQUIVALENT_YIELD\tPF_Q20_EQUIVALENT_YIELD\n"));
        let length = self.bases[0].checked_div(self.reads[0]).unwrap_or(0) as i32;
        let row = [
            self.reads[0],
            self.reads[1],
            i64::from(length),
            self.bases[0],
            self.bases[1],
            self.q20[0],
            self.q20[1],
            self.q30[0],
            self.q30[1],
            self.sum[0] / 20,
            self.sum[1] / 20,
        ];
        let formatted = runtime::format(
            clp.ch,
            "%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n\n\n",
            &row.map(Value::Long),
        )?;
        text.push_str(&formatted.to_string_lossy());
        out.write_all(text.as_bytes())
            .map_err(|e| Fault::Internal(format!("writing quality yield metrics: {e}")))
    }
}
