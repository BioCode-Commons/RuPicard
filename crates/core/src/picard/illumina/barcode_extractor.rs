//! Port of `picard/illumina/BarcodeExtractor.java` (owner: T33C).

use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_spi::functions::{Container, Key, Order, Step};

use super::barcode_metric::Metric;
use crate::helpers::{
    hts_illumina::{EXTRACT, integer},
    hts_records,
};
use crate::picard::cmdline::command_line_program::Clp;

pub(super) struct Extractor {
    order: Vec<i32>,
    max_no_calls: usize,
    max_distance: usize,
    delta: usize,
    min_q: usize,
}

pub(super) struct Hit {
    pub index: Option<usize>,
    pub label: String,
    pub distance: usize,
    pub second: usize,
}

impl Extractor {
    pub fn new<T: Transport>(clp: &mut Clp<'_, T>, metrics: &[Metric]) -> Result<Self, Fault> {
        // Picard BarcodeExtractor.ByteString computes this hash over the
        // concatenated bytes. The JVM supplies HashSet iteration order.
        let steps: Vec<_> = metrics
            .iter()
            .enumerate()
            .map(|(i, m)| {
                let hash = m
                    .sequence
                    .bytes()
                    .fold(0_i32, |h, b| h.wrapping_mul(31).wrapping_add(i32::from(b)));
                Step::Put(Key::Ticket { id: i as i32, hash })
            })
            .collect();
        let caps = hts_records::order_caps(clp.ch)?;
        let mut set = Order::new(Container::HashSet(Some(metrics.len() as i32)));
        let order = set.after(clp.ch, &caps, &steps);
        set.release(clp.ch)?;
        Ok(Self {
            order: order?,
            max_no_calls: integer(clp, EXTRACT, "MAX_NO_CALLS")?,
            max_distance: integer(clp, EXTRACT, "MAX_MISMATCHES")?,
            delta: integer(clp, EXTRACT, "MIN_MISMATCH_DELTA")?,
            min_q: integer(clp, EXTRACT, "MINIMUM_BASE_QUALITY")?,
        })
    }

    pub fn find(&self, metrics: &[Metric], bases: &[u8], qualities: &[u8]) -> Hit {
        let n = bases.len();
        let no_calls = bases.iter().filter(|&&b| SequenceUtil::isNoCall(b)).count();
        let lookup = qualities.iter().all(|&q| q as usize >= self.min_q);
        // Perfect barcodes and the no-call key are precomputed inline.
        if lookup && no_calls == n {
            return Hit {
                index: None,
                label: String::new(),
                distance: n,
                second: 0,
            };
        }
        let mut best = None;
        let mut distance = n + 1;
        let mut second = n + 1;
        for &index in &self.order {
            let limit = distance.min(self.max_distance) + self.delta;
            let mut d = 0;
            for ((&b, &q), expected) in bases
                .iter()
                .zip(qualities)
                .zip(metrics[index as usize].sequence.bytes())
            {
                if !SequenceUtil::isNoCall(b)
                    && (!SequenceUtil::basesEqual(b, expected) || (q as usize) < self.min_q)
                {
                    d += 1;
                    if d > limit {
                        break;
                    }
                }
            }
            if d < distance {
                second = distance;
                distance = d;
                best = Some(index as usize);
            } else {
                second = second.min(d);
            }
        }
        let mut label = String::new();
        if let Some(i) = best {
            let seq = &metrics[i].sequence;
            if no_calls <= self.max_no_calls
                && distance <= self.max_distance
                && second - distance >= self.delta
            {
                return Hit {
                    index: best,
                    label: seq.clone(),
                    distance,
                    second,
                };
            }
            if no_calls + distance < n && !(lookup && bases == seq.as_bytes()) {
                label = seq.to_ascii_lowercase();
            } else {
                distance = n;
            }
        } else {
            distance = n;
        }
        Hit {
            index: None,
            label,
            distance,
            second,
        }
    }
}
