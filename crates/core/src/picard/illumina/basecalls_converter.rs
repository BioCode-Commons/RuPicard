//! Port of `picard/illumina/BasecallsConverter.java` (owner: T33C).

use crate::helpers::{
    hts_fastq,
    hts_illumina::{Lane, info},
};
use crate::picard::cmdline::command_line_program::Clp;
use rupicard_boundary::channel::{Channel, Fault, Transport};

const SORTED: &str = "picard.illumina.SortedBasecallsConverter";

pub(crate) struct Conversion {
    pub lane: Lane,
    pub sorted: bool,
    pub include_non_pf: bool,
    pub apply_eamss: bool,
}

impl Conversion {
    pub fn new<T: Transport>(
        clp: &mut Clp<'_, T>,
        class: &str,
        base: &str,
        sorted: bool,
    ) -> Result<Self, Fault> {
        let mut lane = Lane::new(base)?;
        // All admitted tile numbers have the same width, so the provider
        // order also equals TILE_NUMBER_COMPARATOR order.
        if let Some(first) = hts_fastq::number(clp, class, "FIRST_TILE")? {
            let index = lane
                .tiles
                .iter()
                .position(|&t| t == first as u32)
                .ok_or_else(|| Fault::Internal("missing first tile after preflight".into()))?;
            lane.tiles.drain(..index);
        }
        if let Some(limit) = hts_fastq::number(clp, class, "TILE_LIMIT")? {
            lane.tiles.truncate(limit as usize);
        }
        Ok(Self {
            lane,
            sorted,
            include_non_pf: hts_fastq::flag(clp, class, "INCLUDE_NON_PF_READS")?,
            apply_eamss: hts_fastq::flag(clp, class, "APPLY_EAMSS_FILTER")?,
        })
    }

    /// The sorted converter joins all readers before starting any tile
    /// writer. The unsorted converter drains each tile before reading again.
    /// Preflight bounds the sorted route to an in-memory run.
    pub fn process<T: Transport, R>(
        &self,
        ch: &mut Channel<T>,
        mut collect: impl FnMut(&mut Channel<T>, u32) -> Result<Vec<R>, Fault>,
        mut write: impl FnMut(&mut Channel<T>, R) -> Result<(), Fault>,
    ) -> Result<(), Fault> {
        let tiles = &self.lane.tiles;
        if !self.sorted {
            for &tile in tiles {
                for rec in collect(ch, tile)? {
                    write(ch, rec)?;
                }
            }
            return Ok(());
        }
        info(
            ch,
            SORTED,
            &format!(
                "Tile Read Executor - Queueing: {} TileProcessor jobs",
                tiles.len()
            ),
        )?;
        let mut completed = Vec::new();
        for &tile in tiles {
            completed.push((tile, collect(ch, tile)?));
        }
        info(ch, SORTED, "Done with awaitExecutor: Tile Read Executor")?;
        for (tile, records) in completed {
            info(ch, SORTED, &format!("Tile {tile} Writer Executor Starting"))?;
            for rec in records {
                write(ch, rec)?;
            }
            info(
                ch,
                SORTED,
                &format!("Done with awaitExecutor: Tile {tile} Writer Executor"),
            )?;
        }
        Ok(())
    }
}

/// ClippingUtility.findIndexOfClipSequence at its single-read defaults.
pub(crate) fn clip(bases: &[u8], seq: &[u8]) -> Option<usize> {
    use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
    (0..=bases.len().checked_sub(12)?).rev().find(|&i| {
        let len = seq.len().min(bases.len() - i);
        seq.iter()
            .zip(&bases[i..])
            .filter(|&(&a, &b)| !SequenceUtil::isNoCall(a) && !SequenceUtil::basesEqual(a, b))
            .count()
            <= len / 10
    })
}
