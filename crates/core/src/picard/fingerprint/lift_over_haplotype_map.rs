//! Port of `picard/fingerprint/LiftOverHaplotypeMap.java` (owner: T25).

use super::{haplotype_block::Block, haplotype_map::HaplotypeMap};
use crate::helpers::{hts_records::exception, hts_vcf::file};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader,
        liftover::{ChainError, LiftOver},
        util::Interval,
    },
    variant::utils::SAMSequenceDictionaryExtractor,
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, runtime};

const CLASS: &str = "picard.fingerprint.LiftOverHaplotypeMap";
#[derive(Default)]
pub struct LiftOverHaplotypeMap;

fn chain_error<T: Transport>(ch: &mut Channel<T>, e: ChainError) -> Fault {
    exception(ch, e.className(), Some(e.getMessage().to_owned()))
}

impl<T: Transport> Program<T> for LiftOverHaplotypeMap {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let dict = file(clp, CLASS, "SEQUENCE_DICTIONARY")?;
        let chain = file(clp, CLASS, "CHAIN")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        let ch = &mut *clp.ch;
        for path in [&input, &dict, &chain] {
            bytes::assert_file_is_readable(ch, path)?;
        }
        bytes::assert_file_is_writable(ch, &output)?;
        let lift = LiftOver::new(chain.to_string_lossy()).map_err(|e| chain_error(ch, e))?;
        let from = HaplotypeMap::read(ch, &input)?;
        let dictionary = SAMSequenceDictionaryExtractor::extractDictionary(dict.to_string_lossy())
            .map_err(|e| Fault::Internal(format!("extracting dictionary: {e}")))?
            .ok_or_else(|| Fault::Internal("missing dictionary".into()))?;
        lift.validateToSequences(&dictionary)
            .map_err(|e| chain_error(ch, e))?;
        let mut to = HaplotypeMap::new(SAMFileHeader::withSequenceDictionary(dictionary));
        let mut failed = false;
        for block in from.blocks {
            let mut lifted = Block::new(block.maf);
            for mut snp in block.snps {
                let locus = Interval::new(snp.chrom.as_str(), snp.pos, snp.pos);
                if let Some(target) = lift.liftOver(&locus).map_err(|e| chain_error(ch, e))? {
                    snp.chrom = target
                        .getContig()
                        .ok_or_else(|| Fault::Internal("target has no contig".into()))?
                        .to_owned();
                    snp.pos = target.getStart();
                    lifted.add(ch, snp)?;
                } else {
                    failed = true;
                    runtime::log(
                        ch,
                        CLASS,
                        runtime::Level::Warning,
                        None,
                        &[
                            Value::Str(JavaString::of(&format!(
                                "Liftover failed for {}({}:",
                                snp.name, snp.chrom
                            ))),
                            Value::Int(snp.pos),
                            Value::Str(JavaString::of(")")),
                        ],
                    )?;
                }
            }
            // The output traversal is sorted, but validation sees the new
            // map's iteration order first.
            if lifted.snps.len() > 1 {
                HaplotypeMap::order_snps(ch, std::slice::from_mut(&mut lifted))?;
            }
            to.add(ch, lifted)?;
        }
        ch.flush()?;
        to.write(ch, &output)?;
        Ok(if failed { 101 } else { 0 })
    }
}
