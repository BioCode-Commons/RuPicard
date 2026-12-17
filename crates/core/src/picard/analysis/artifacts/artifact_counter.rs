//! Port of `picard/analysis/artifacts/ArtifactCounter.java` (owner: T13).

use crate::helpers::hts_metrics2::Report;
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::functions;
use std::collections::BTreeMap;

const BASES: &[u8; 4] = b"ACGT";
type Counts = [[i64; 2]; 4];

/// Each called base has a pro and a con bin on the reference strand.
/// Complementing a context swaps those bins. Tandem orientation is
/// accounted for when the record is accepted.
#[derive(Default)]
pub(super) struct Counter(BTreeMap<Vec<u8>, Counts>);

#[derive(Default)]
struct Detail {
    pre: [i64; 4],
    bait: [i64; 4],
    error: [f64; 4],
    score: [i32; 2],
}

fn plus(a: i64, b: i64) -> i64 {
    a.wrapping_add(b)
}

impl Detail {
    fn merge(&mut self, x: &Detail) {
        for i in 0..4 {
            self.pre[i] = plus(self.pre[i], x.pre[i]);
            self.bait[i] = plus(self.bait[i], x.bait[i]);
        }
    }
    fn rates(&mut self) -> [f64; 2] {
        let rate = |n: i64, total: i64| {
            if total <= 0 {
                1e-10
            } else {
                (n as f64 / total as f64).max(1e-10)
            }
        };
        let [fr, fa, rr, ra] = self.bait;
        let f = rate(fa, plus(fr, fa));
        let r = rate(ra, plus(rr, ra));
        let p = rate(
            self.pre[1].wrapping_sub(self.pre[3]),
            self.pre.into_iter().fold(0, plus),
        );
        let b = (f - r).max(1e-10);
        self.error = [p, f, r, b];
        [p, b]
    }
}

/// All five outputs, in Picard's check order.
#[derive(Default)]
pub(super) struct Output {
    pub files: [Report; 5],
    errors: Vec<(String, i64, i64)>,
}
impl Output {
    pub fn error_summary<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
    ) -> Result<(), Fault> {
        if self.errors.is_empty() {
            return Ok(());
        }
        let mut h = functions::History::new();
        let places: Vec<_> = self
            .errors
            .iter()
            .map(|(s, _, _)| h.key(functions::Key::Value(Value::str(s))))
            .collect();
        let groups = h.grouping_by(&places);
        h.ask(groups);
        // Stock takes a TreeSet of the groupingBy result, then sums each list.
        let mut keys: Vec<_> = functions::orders(ch, caps, &[h])?[0][0]
            .iter()
            .map(|&i| &self.errors[i as usize].0)
            .collect();
        keys.sort();
        for key in keys {
            let (r, a) = self
                .errors
                .iter()
                .filter(|(s, _, _)| s == key)
                .fold((0, 0), |(r, a), (_, x, y)| (plus(r, *x), plus(a, *y)));
            let total = plus(r, a);
            self.files[4].rows.push(vec![
                Value::str(&key[..1]),
                Value::str(&key[2..]),
                Value::str(key),
                Value::Long(r),
                Value::Long(a),
                Value::double(if total == 0 {
                    0.
                } else {
                    a as f64 / total as f64
                }),
            ]);
        }
        Ok(())
    }
}

impl Counter {
    pub fn count(&mut self, context: &[u8], base: u8, con: bool) {
        let Some(i) = BASES.iter().position(|b| *b == base) else {
            return;
        };
        let n = &mut self.0.entry(context.to_ascii_uppercase()).or_default()[i][usize::from(con)];
        *n = n.wrapping_add(1);
    }

    fn detail(&self, context: &str, r: usize, a: usize) -> Detail {
        let reverse = SequenceUtil::reverseComplement(context);
        let f = self.0.get(context.as_bytes()).copied().unwrap_or_default();
        let b = self.0.get(reverse.as_bytes()).copied().unwrap_or_default();
        let mut d = Detail::default();
        for (i, base) in [r, a].into_iter().enumerate() {
            let [p, c] = f[base];
            let [rp, rc] = b[3 - base];
            d.pre[i] = plus(p, rc);
            d.pre[i + 2] = plus(c, rp);
            d.bait[i] = plus(p, c);
            d.bait[i + 2] = plus(rp, rc);
        }
        d
    }

    pub fn finish<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        out: &mut Output,
        sample: &str,
        library: &str,
        size: usize,
    ) -> Result<(), Fault> {
        let contexts = SequenceUtil::generateAllKmers((size * 2 + 1) as i32)
            .map_err(|e| Fault::Internal(e.to_string()))?;
        let pad = "N".repeat(size);
        for (r, &reference) in BASES.iter().enumerate() {
            for (a, &alt) in BASES.iter().enumerate() {
                if r == a {
                    continue;
                }
                let mut total = Detail::default();
                let mut groups: [BTreeMap<String, Detail>; 3] = Default::default();
                for key in contexts.iter().filter(|k| k[size] == reference) {
                    let ctx = String::from_utf8_lossy(key);
                    let detail = self.detail(&ctx, r, a);
                    // Integer addition commutes with the strand combination.
                    total.merge(&detail);
                    groups[1]
                        .entry(format!("{}{pad}", &ctx[..=size]))
                        .or_default()
                        .merge(&detail);
                    groups[2]
                        .entry(format!("{pad}{}", &ctx[size..]))
                        .or_default()
                        .merge(&detail);
                    groups[0].insert(ctx.into_owned(), detail);
                }
                let mut rates = total.rates().to_vec();
                for set in &mut groups {
                    for d in set.values_mut() {
                        rates.extend(d.rates());
                    }
                }
                let scores = functions::phred_scores(ch, caps, &rates)?;
                for (d, q) in std::iter::once(&mut total)
                    .chain(groups.iter_mut().flat_map(|s| s.values_mut()))
                    .zip(scores.as_chunks::<2>().0)
                {
                    d.score = *q;
                }
                let label = vec![
                    Value::str(sample),
                    Value::str(library),
                    Value::str(&char::from(reference).to_string()),
                    Value::str(&char::from(alt).to_string()),
                ];
                for k in 0..2 {
                    let mut row = label.clone();
                    row.push(Value::double(total.score[k].into()));
                    for s in &groups {
                        // For this transition ties go to the first context in TreeSet order.
                        let (key, d) = s
                            .iter()
                            .min_by_key(|(_, d)| d.score[k])
                            .ok_or_else(|| Fault::Internal("empty contexts".into()))?;
                        row.extend([Value::str(key), Value::double(d.score[k].into())]);
                    }
                    row.push(Value::str(match (k, reference, alt) {
                        (0, b'G', b'T') => "OxoG",
                        (0, b'C', b'T') => "Deamination",
                        (1, b'G', b'T') => "Gref",
                        (1, b'C', b'A') => "Cref",
                        _ => "NA",
                    }));
                    out.files[2 * k].rows.push(row);
                }
                let [x, y] = [reference, alt].map(|b| {
                    char::from(if r >= 2 {
                        SequenceUtil::complement(b)
                    } else {
                        b
                    })
                });
                let change = format!("{x}>{y}");
                for (ctx, d) in &groups[0] {
                    let mut row = label.clone();
                    row.push(Value::str(ctx));
                    let mut bait = row.clone();
                    row.extend(d.pre.map(Value::Long));
                    row.extend([Value::double(d.error[0]), Value::double(d.score[0].into())]);
                    bait.extend(d.bait.map(Value::Long));
                    bait.extend(d.error[1..].iter().copied().map(Value::double));
                    bait.push(Value::double(d.score[1].into()));
                    out.files[1].rows.push(row);
                    out.files[3].rows.push(bait);
                    out.errors.push((
                        change.clone(),
                        plus(d.pre[0], d.pre[2]),
                        plus(d.pre[1], d.pre[3]),
                    ));
                }
            }
        }
        Ok(())
    }
}
