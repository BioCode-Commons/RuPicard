//! Port of `picard/fingerprint/HaplotypeProbabilitiesFromSequence.java` (owner: U-FP).

use super::{
    fingerprint::{Call, Fingerprint},
    haplotype_map::HaplotypeMap,
    haplotype_probabilities::{Likelihood, log10, set_logs},
};
use crate::helpers::hts_wgs::caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::functions;

#[derive(Default)]
pub(super) struct Observations {
    // Pairs of allele index (2 for other) and quality, in locus iterator order.
    pub bases: Vec<(usize, i32)>,
    counts: [i32; 2],
    logs: [f64; 3],
}

/// addToProbs normalizes after *every* base, including other alleles.
/// Work on the next observation of all independent cells in each batch.
pub(super) fn accumulate<T: Transport>(
    ch: &mut Channel<T>,
    cells: &mut [Observations],
) -> Result<(), Fault> {
    let caps = caps(ch)?;
    let mut active = (0..cells.len())
        .filter(|&i| !cells[i].bases.is_empty())
        .collect::<Vec<_>>();
    let mut depth = 0;
    while !active.is_empty() {
        let qualities = active
            .iter()
            .map(|&i| cells[i].bases[depth].1)
            .collect::<Vec<_>>();
        let errors = functions::error_probabilities(ch, &caps, &qualities)?.all()?;
        let mut probabilities = Vec::new();
        for (&i, error) in active.iter().zip(errors) {
            let cell = &mut cells[i];
            let allele = cell.bases[depth].0;
            if allele < 2 {
                cell.counts[allele] = cell.counts[allele].wrapping_add(1);
                for g in [0., 0.5, 1.] {
                    let alt = if allele == 0 { g } else { 1. - g };
                    probabilities.push((1. - alt) * (1. - error) + alt * error);
                }
            }
        }
        let deltas = log10(ch, &caps, &probabilities)?;
        let mut deltas = deltas.iter();
        let mut updated = Vec::with_capacity(active.len());
        for &i in &active {
            let mut ll = cells[i].logs;
            if cells[i].bases[depth].0 < 2 {
                for v in &mut ll {
                    *v += deltas
                        .next()
                        .ok_or_else(|| Fault::Internal("short observation batch".into()))?;
                }
            }
            updated.push(ll);
        }
        set_logs(ch, &caps, &mut updated)?;
        for (&i, ll) in active.iter().zip(updated) {
            cells[i].logs = ll;
        }
        depth += 1;
        active.retain(|&i| cells[i].bases.len() > depth);
    }
    Ok(())
}

pub(super) fn calls<'a>(map: &'a HaplotypeMap, cells: &[Observations]) -> Fingerprint<'a> {
    map.blocks
        .iter()
        .zip(cells)
        .map(|(block, cell)| {
            (
                block.key(),
                Call {
                    snp: block.first(),
                    maf: block.maf,
                    likelihood: Likelihood::Log(cell.logs),
                    counts: cell.counts,
                },
            )
        })
        .collect()
}
