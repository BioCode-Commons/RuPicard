//! Port of `picard/util/LiftOverIntervalList.java` (owner: T06).

use crate::helpers::{
    hts_intervals::{log, unmapped, write_intervals},
    hts_records::{exception, field, file},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMFileHeader,
        liftover::{Chain, ChainError, LiftOver, PartialLiftover},
        util::{Interval, IntervalList},
    },
    variant::utils::SAMSequenceDictionaryExtractor,
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{
        self,
        Level::{Info, Warning},
    },
};
use std::{collections::HashMap, sync::Arc};

const CLASS: &str = "picard.util.LiftOverIntervalList";
#[derive(Default)]
pub struct LiftOverIntervalList;

fn chain_error<T: Transport>(ch: &mut Channel<T>, e: ChainError) -> Fault {
    exception(ch, e.className(), Some(e.getMessage().into()))
}

// LiftOver's own threshold logging would bypass the launcher. Recover the
// exact aligned length from the loaded blocks, since a PartialLiftover
// exposes only a rounded fraction and the target may contain gaps.
fn thresholds<T: Transport>(
    ch: &mut Channel<T>,
    chains: &HashMap<i32, Arc<Chain>>,
    src: &Interval,
    reports: &[PartialLiftover],
    min: f64,
) -> Result<(), Fault> {
    let required = min * f64::from(src.length());
    let mut hit = false;
    for report in reports {
        if report.toInterval.is_none() {
            continue;
        }
        let chain = chains
            .get(&report.chainId)
            .ok_or_else(|| unmapped("unknown chain"))?;
        let start = src.getStart().wrapping_sub(1);
        let blocks = chain.getBlocks();
        let first = blocks.partition_point(|b| b.getFromEnd() <= start);
        let len = blocks[first..]
            .iter()
            .take_while(|b| b.fromStart < src.getEnd())
            .fold(0_i32, |sum, b| {
                sum.wrapping_add(
                    b.getFromEnd()
                        .min(src.getEnd())
                        .wrapping_sub(b.fromStart.max(start)),
                )
            });
        if f64::from(len) >= required {
            if hit {
                break;
            }
            hit = true;
        } else {
            let text = runtime::format(
                ch,
                "Interval %s failed to match chain %d because intersection length %d < minMatchSize %s (%s < %s)",
                &[
                    Value::Str(JavaString::of(src.getName().unwrap_or("null"))),
                    Value::Int(report.chainId),
                    Value::Int(len),
                    Value::double(required),
                    Value::float(report.percentLiftedOver),
                    Value::double(min),
                ],
            )?;
            log(
                ch,
                "htsjdk.samtools.liftover.LiftOver",
                Info,
                &text.to_string_lossy(),
            )?;
        }
    }
    Ok(())
}

fn diagnostic<T: Transport>(ch: &mut Channel<T>, report: PartialLiftover) -> Result<(), Fault> {
    let from = report.fromInterval;
    let id = report.chainId;
    let target = if let Some(to) = report.toInterval {
        let pct = runtime::to_string(ch, &Value::float(report.percentLiftedOver))?;
        format!(
            "{to}({}) using chain {id} ; pct matched {pct}",
            to.getStrand().encode()
        )
    } else {
        format!("null using chain {id}")
    };
    log(
        ch,
        CLASS,
        Info,
        &format!("{from} (len {})=>{target}", from.length()),
    )
}

impl<T: Transport> Program<T> for LiftOverIntervalList {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = file(clp, CLASS, "INPUT")?;
        let sd = file(clp, CLASS, "SEQUENCE_DICTIONARY")?;
        let chain = file(clp, CLASS, "CHAIN")?;
        let output = file(clp, CLASS, "OUTPUT")?;
        let reject = field(clp, CLASS, "REJECT")?;
        let Value::Double(bits) = field(clp, CLASS, "MIN_LIFTOVER_PCT")? else {
            return Err(unmapped("MIN_LIFTOVER_PCT"));
        };
        let min = f64::from_bits(bits);
        let ch = &mut *clp.ch;
        bytes::assert_file_is_writable(ch, &JavaString::of(&output))?;
        if let Value::File(path) = &reject {
            bytes::assert_file_is_writable(ch, path)?;
        }
        let chains = Chain::loadChains(chain).map_err(|e| chain_error(ch, e))?;
        let by_id = chains.getAll().into_iter().map(|c| (c.id, c)).collect();
        let mut lift = LiftOver::fromChains(chains);
        lift.setShouldLogFailedIntervalsBelowThreshold(false);
        lift.setLiftOverMinMatch(min);
        let source = IntervalList::fromFile(input)
            .map_err(|e| crate::helpers::hts_intervals::input_error(ch, e))?;
        let mut rejects = IntervalList::new(source.getHeader().tryClone().map_err(unmapped)?);
        let bases = source.getBaseCount();
        let total = source.size();
        log(
            ch,
            CLASS,
            Info,
            &format!("Lifting over {total} intervals, encompassing {bases} bases."),
        )?;
        let dict = SAMSequenceDictionaryExtractor::extractDictionary(&sd)
            .map_err(|e| crate::helpers::hts_intervals::input_error(ch, e))?
            .ok_or_else(|| unmapped("missing dictionary"))?;
        let header = SAMFileHeader::withSequenceDictionary(dict);
        lift.validateToSequences(header.getSequenceDictionary())
            .map_err(|e| chain_error(ch, e))?;
        let mut out = IntervalList::new(header);
        for src in source.iterator() {
            let mapped = lift.liftOver(src).map_err(|e| chain_error(ch, e))?;
            let reports = lift
                .diagnosticLiftover(src)
                .map_err(|e| chain_error(ch, e))?;
            if mapped.is_none() || reports.len() > 1 {
                thresholds(ch, &by_id, src, &reports, min)?;
            }
            if let Some(dst) = mapped {
                out.add(dst).map_err(unmapped)?;
            } else {
                rejects.add(src.clone()).map_err(unmapped)?;
                log(
                    ch,
                    CLASS,
                    Warning,
                    &format!("Liftover failed for {src} (len {})", src.length()),
                )?;
                for report in reports {
                    diagnostic(ch, report)?;
                }
            }
        }
        write_intervals(ch, &out.sorted().map_err(unmapped)?, &output)?;
        if let Value::File(path) = reject {
            write_intervals(ch, &rejects, &path.to_string_lossy())?;
        }
        let count = rejects.size();
        let rejected = rejects.getBaseCount();
        let text = runtime::format(
            ch,
            "Liftover Complete. \n%d of %d intervals failed (%g%%) to liftover, encompassing %d of %d bases (%g%%).",
            &[
                Value::Int(count),
                Value::Int(total),
                Value::double(f64::from(count.wrapping_mul(100)) / f64::from(total)),
                Value::Long(rejected),
                Value::Long(bases),
                Value::double(rejected.wrapping_mul(100) as f64 / bases as f64),
            ],
        )?;
        log(ch, CLASS, Info, &text.to_string_lossy())?;
        Ok(i32::from(count != 0))
    }
}
