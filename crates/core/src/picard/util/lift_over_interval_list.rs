//! Native coordinate conversion for picard.util.LiftOverIntervalList.
use crate::helpers::lifecycle::log;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader,
        liftover::LiftOver,
        util::{IOUtil, IntervalList},
    },
    variant::utils::SAMSequenceDictionaryExtractor,
};
use rupicard_jdk::java::util::formatter::general;

pub struct LiftOverIntervalList<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub sequence_dictionary: &'a str,
    pub chain: &'a str,
    pub min_liftover_pct: f64,
    pub reject: Option<&'a str>,
}
#[allow(non_snake_case)]
impl LiftOverIntervalList<'_> {
    pub fn doWork(&self) -> NativeResult<i32> {
        // Picard finishes all of these checks in this order before reading the chain.
        for path in [self.input, self.sequence_dictionary, self.chain] {
            IOUtil::assertFileIsReadable(path)?;
        }
        IOUtil::assertFileIsWritable(self.output)?;
        if let Some(path) = self.reject {
            IOUtil::assertFileIsWritable(path)?;
        }
        let mut lift = LiftOver::new(self.chain)?;
        lift.setLiftOverMinMatch(self.min_liftover_pct);
        let source = IntervalList::fromFile(self.input)?;
        let mut rejects = IntervalList::new(source.getHeader().tryClone()?);
        let bases = source.getBaseCount();
        let total = source.size();
        let log = log("LiftOverIntervalList");
        log.infoLazy(|| format!("Lifting over {total} intervals, encompassing {bases} bases."));
        let dictionary =
            SAMSequenceDictionaryExtractor::extractDictionary(self.sequence_dictionary)?
                .ok_or("Missing sequence dictionary")?;
        let to_header = SAMFileHeader::withSequenceDictionary(dictionary);
        lift.validateToSequences(to_header.getSequenceDictionary())?;
        let mut mapped = IntervalList::new(to_header);
        for src in source.iterator() {
            if let Some(dst) = lift.liftOver(src)? {
                mapped.add(dst)?;
            } else {
                rejects.add(src.clone())?;
                log.warnLazy(|| format!("Liftover failed for {src} (len {})", src.length()));
                for partial in lift.diagnosticLiftover(src)? {
                    log.infoLazy(|| partial.to_string());
                }
            }
        }
        // A nonempty reject list still produces both files. Only the mapped intervals are sorted.
        mapped.sorted()?.writeBulk(self.output)?;
        if let Some(path) = self.reject {
            rejects.writeBulk(path)?;
        }
        let rejected_bases = rejects.getBaseCount();
        let rejected = rejects.size();
        log.infoLazy(|| {
            format!(
                "Liftover Complete. \n{rejected} of {total} intervals failed ({}%) to liftover, encompassing {rejected_bases} of {bases} bases ({}%).",
                general(f64::from(rejected.wrapping_mul(100)) / f64::from(total)),
                general(rejected_bases.wrapping_mul(100) as f64 / bases as f64)
            )
        });
        Ok(i32::from(rejected != 0))
    }
}
