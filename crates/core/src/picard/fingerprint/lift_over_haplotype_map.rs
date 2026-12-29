//! Port of picard/fingerprint/LiftOverHaplotypeMap.java.
use super::{haplotype_block::HaplotypeBlock, haplotype_map::HaplotypeMap, snp::NativeSnp};
use crate::helpers::{exceptions, lifecycle};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files_read_before};
use ruhtsjdk::htsjdk::{
    samtools::{SAMFileHeader, liftover::LiftOver, util::Interval},
    variant::utils::SAMSequenceDictionaryExtractor,
};
use std::{cell::RefCell, path::Path, rc::Rc};

pub const LIFTOVER_FAILED_FOR_ONE_OR_MORE_SNPS: i32 = 101;
pub struct LiftOverHaplotypeMap;
#[allow(non_snake_case)]
impl LiftOverHaplotypeMap {
    pub fn doWork(
        &self,
        input: &str,
        output: &str,
        dictionary: &str,
        chain: &str,
    ) -> NativeResult<i32> {
        check_files_read_before(&[input, dictionary, chain], output)?;
        let lift = LiftOver::new(chain)?;
        let from = HaplotypeMap::from_file(Some(Path::new(input)))?;
        let dictionary = SAMSequenceDictionaryExtractor::extractDictionary(dictionary)?
            .ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing dictionary")
            })?;
        lift.validateToSequences(&dictionary)?;
        let header = Rc::new(RefCell::new(SAMFileHeader::withSequenceDictionary(
            dictionary,
        )));
        let mut to = HaplotypeMap::new(header)?;
        let mut any_failed = false;
        for item in from.getHaplotypes().values() {
            let item = item.ok_or_else(|| {
                exceptions::error(
                    "java.lang.NullPointerException",
                    "fromHaplotypeBlock is null",
                )
            })?;
            let source = item.borrow();
            let mut dest = HaplotypeBlock::new(source.getMaf());
            for snp in source.getSnps().values() {
                let chrom = snp
                    .getChrom()
                    .ok_or_else(|| {
                        exceptions::error("java.lang.NullPointerException", "missing chromosome")
                    })?
                    .to_string_lossy();
                let interval = Interval::new(chrom.as_str(), snp.getPos(), snp.getPos());
                if let Some(target) = lift.liftOver(&interval)? {
                    let s = NativeSnp::new(
                        snp.getName(),
                        target.getContig().map(|v| Rc::new(v.into())),
                        target.getStart(),
                        snp.getAllele1(),
                        snp.getAllele2(),
                        snp.getMaf(),
                        Some(snp.getFingerprintPanels()),
                    )?;
                    dest.addSnp(Some(Rc::new(s)))?;
                } else {
                    any_failed = true;
                    lifecycle::log("LiftOverHaplotypeMap").warnLazy(|| {
                        format!(
                            "Liftover failed for {}({}:{})",
                            snp.getName()
                                .map_or_else(|| "null".to_owned(), |s| s.to_string_lossy()),
                            chrom,
                            snp.getPos()
                        )
                    });
                }
            }
            to.addHaplotype(Some(Rc::new(RefCell::new(dest))))?;
        }
        to.writeToFile(Path::new(output))?;
        Ok(if any_failed {
            LIFTOVER_FAILED_FOR_ONE_OR_MORE_SNPS
        } else {
            0
        })
    }
}
