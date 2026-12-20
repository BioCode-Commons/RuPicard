//! Port of `picard/sam/HitsForInsert.java` (owner: T20).
//! Primary and supplementary hits for a single read name.
use crate::helpers::{hts_records as hts, hts_records2::record_error};
use ruhtsjdk::htsjdk::samtools::{SAMRecord as Read, SAMRecordError, SAMTagValue, SAMUtils};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_spi::functions::JavaRandom;

pub(super) type Pair = [Option<Read>; 2];
#[derive(Default)]
pub(super) struct Hits {
    pub name: String,
    pub pairs: Vec<Pair>,
    pub extra: [Vec<Read>; 2],
}

fn mapq(r: &Read) -> i32 {
    r.getMappingQuality()
}

fn best<I: Copy, K: Ord>(items: impl Iterator<Item = (I, K)>) -> Vec<I> {
    let mut answer = Vec::new();
    let mut score = None;
    for (i, k) in items {
        if score.as_ref().is_none_or(|s| *s < k) {
            answer.clear();
            score = Some(k);
        } else if score.as_ref() != Some(&k) {
            continue;
        }
        answer.push(i);
    }
    answer
}

fn promote(pair: &mut [Pair], index: usize) {
    for (i, row) in pair.iter_mut().enumerate() {
        for r in row.iter_mut().flatten() {
            r.setSecondaryAlignment(i != index);
        }
    }
}

fn pair_by_index(mut ends: [Vec<Read>; 2]) -> Result<Vec<Pair>, SAMRecordError> {
    let mut sorted = [Vec::new(), Vec::new()];
    for (rows, output) in ends.iter_mut().zip(&mut sorted) {
        for r in rows.drain(..) {
            output.push((r.getIntegerAttribute("HI")?, r));
        }
        output.sort_by_key(|(hi, _)| (hi.is_none(), *hi));
        output.reverse();
    }
    let [mut a, mut b] = sorted;
    let mut pairs = Vec::new();
    while !a.is_empty() || !b.is_empty() {
        let left = a.last().and_then(|x| x.0);
        let right = b.last().and_then(|x| x.0);
        let take_left = b.is_empty()
            || (!a.is_empty() && (right.is_none() || left.is_some_and(|n| Some(n) <= right)));
        let take_right = !take_left || (left.is_some() && left == right);
        let mut row = [
            if take_left {
                a.pop().map(|x| x.1)
            } else {
                None
            },
            if take_right {
                b.pop().map(|x| x.1)
            } else {
                None
            },
        ];
        let hi = row
            .iter()
            .all(Option::is_some)
            .then_some(SAMTagValue::Integer(pairs.len() as i32));
        for r in row.iter_mut().flatten() {
            r.setAttribute("HI", hi.clone())?;
        }
        pairs.push(row);
    }
    Ok(pairs)
}

fn earliest(r: &Read) -> Result<i32, SAMRecordError> {
    let blocks = r.getAlignmentBlocks()?;
    Ok(if r.getReadNegativeStrandFlag() {
        blocks.last().map_or(i32::MAX, |b| {
            r.getReadLength() - b.getReadStart() - b.getLength() + 2
        })
    } else {
        blocks.first().map_or(i32::MAX, |b| b.getReadStart())
    })
}

fn distant(ends: &[Vec<Read>; 2]) -> Result<Vec<(usize, usize)>, SAMRecordError> {
    let mut candidates = Vec::new();
    for (j, b) in ends[1].iter().enumerate() {
        for (i, a) in ends[0].iter().enumerate() {
            if a.getReferenceName() != b.getReferenceName() {
                continue;
            }
            let start = a.getAlignmentStart().min(b.getAlignmentStart());
            let end = a.getAlignmentEnd()?.max(b.getAlignmentEnd()?);
            candidates.push((
                (i, j),
                (
                    end.wrapping_sub(start).wrapping_add(1),
                    SAMUtils::combineMapqs(mapq(a), mapq(b)),
                ),
            ));
        }
    }
    Ok(best(candidates.into_iter()))
}

fn zip([a, b]: [Vec<Read>; 2]) -> Vec<Pair> {
    let len = a.len().max(b.len());
    let (mut a, mut b) = (a.into_iter(), b.into_iter());
    (0..len).map(|_| [a.next(), b.next()]).collect()
}

/// Stock draws even for a singleton on the independent ends and MostDistant paths.
pub(super) fn select<T: Transport>(
    ch: &mut Channel<T>,
    rng: &mut JavaRandom,
    mode: &str,
    mut ends: [Vec<Read>; 2],
) -> Result<Vec<Pair>, Fault> {
    if ends.iter().all(|e| e.len() <= 1) {
        for r in ends.iter_mut().flatten() {
            r.setAttribute("HI", None)
                .map_err(|e| record_error(ch, e.into()))?;
            r.setSecondaryAlignment(false);
        }
        return Ok(zip(ends));
    }
    match mode {
        "BestMapq" => {
            let mut pairs = pair_by_index(ends).map_err(|e| record_error(ch, e))?;
            let counts = [0, 1].map(|i| {
                pairs
                    .iter()
                    .filter(|p| {
                        p[i].as_ref()
                            .is_some_and(|r| !r.isSecondaryOrSupplementary())
                    })
                    .count()
            });
            if counts == [0, 0] || counts.iter().any(|&n| n > 1) {
                let choices = best(pairs.iter().enumerate().map(|(i, [a, b])| {
                    (
                        i,
                        SAMUtils::combineMapqs(
                            a.as_ref().map_or(0, mapq),
                            b.as_ref().map_or(0, mapq),
                        ),
                    )
                }));
                let pick = if choices.len() == 1 {
                    0
                } else {
                    rng.bounded(ch, &[choices.len() as i32])?[0] as usize
                };
                promote(&mut pairs, choices[pick]);
            }
            Ok(pairs)
        }
        "EarliestFragment" => {
            if let Some(read) = ends[0].first().filter(|r| r.getReadPairedFlag()) {
                let text = read.toString().map_err(|e| record_error(ch, e))?;
                return Err(hts::exception(
                    ch,
                    "java.lang.UnsupportedOperationException",
                    Some(format!("getFragment called for paired read: {text}")),
                ));
            }
            if ends[0].is_empty() {
                return Err(hts::exception(
                    ch,
                    "java.lang.IndexOutOfBoundsException",
                    Some("Index 0 out of bounds for length 0".into()),
                ));
            }
            let mut scores = Vec::new();
            for (i, r) in ends[0].iter().enumerate() {
                scores.push((
                    i,
                    (
                        std::cmp::Reverse(earliest(r).map_err(|e| record_error(ch, e))?),
                        mapq(r),
                    ),
                ));
            }
            let choices = best(scores.into_iter());
            let pick = if choices.len() == 1 {
                0
            } else {
                rng.bounded(ch, &[choices.len() as i32])?[0] as usize
            };
            let mut pairs = zip(ends);
            promote(&mut pairs, choices[pick]);
            Ok(pairs)
        }
        "BestEndMapq" | "MostDistant" => {
            let by_end = mode == "BestEndMapq";
            let choices = if by_end {
                Vec::new()
            } else {
                distant(&ends).map_err(|e| record_error(ch, e))?
            };
            if !choices.is_empty() {
                let (i, j) = choices[rng.bounded(ch, &[choices.len() as i32])?[0] as usize];
                ends[0][..=i].rotate_right(1);
                ends[1][..=j].rotate_right(1);
            } else {
                let mut ties = Vec::new();
                for rows in &mut ends {
                    if rows.is_empty() {
                        continue;
                    }
                    if by_end {
                        rows.sort_by(|a, b| SAMUtils::compareMapqs(mapq(b), mapq(a)).cmp(&0));
                    }
                    let max = rows
                        .iter()
                        .map(mapq)
                        .max_by(|a, b| SAMUtils::compareMapqs(*a, *b).cmp(&0));
                    ties.push(
                        rows.iter()
                            .enumerate()
                            .filter_map(|(i, r)| (Some(mapq(r)) == max).then_some(i))
                            .collect::<Vec<_>>(),
                    );
                }
                let bounds = ties.iter().map(|v| v.len() as i32).collect::<Vec<_>>();
                for ((v, t), p) in ends
                    .iter_mut()
                    .filter(|v| !v.is_empty())
                    .zip(ties)
                    .zip(rng.bounded(ch, &bounds)?)
                {
                    let k = t[p as usize];
                    if by_end {
                        v.swap(0, k);
                    } else {
                        v[..=k].rotate_right(1);
                    }
                }
            }
            let [a, b] = ends;
            let mut pairs = Vec::new();
            let (mut a, mut b) = (a.into_iter(), b.into_iter());
            pairs.push([a.next(), b.next()]);
            pairs.extend(a.map(|r| [Some(r), None]));
            pairs.extend(b.map(|r| [None, Some(r)]));
            promote(&mut pairs, 0);
            Ok(pairs)
        }
        _ => Err(Fault::Internal("unknown primary strategy".into())),
    }
}
