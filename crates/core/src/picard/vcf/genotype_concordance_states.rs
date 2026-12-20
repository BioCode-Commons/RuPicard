//! Port of `picard/vcf/GenotypeConcordanceStates.java` (owner: T26).

use crate::helpers::{hts_records::exception, hts_vcf::unmapped};
use ruhtsjdk::htsjdk::variant::variantcontext::VariantContext;
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
};
use rupicard_spi::runtime;

pub(super) struct Thresholds {
    pub gq: i32,
    pub dp: i32,
    pub ignore: bool,
}
struct Alleles {
    reference: String,
    bases: [String; 2],
}
enum Sample {
    State(usize),
    Bases(Alleles),
}

fn describe<T: Transport>(ch: &mut Channel<T>, v: &VariantContext) -> Result<String, Fault> {
    let mut text = v.toString().map_err(unmapped)?;
    if v.hasLog10PError()
        && let Some((prefix, tail)) = text.split_once(" Q")
        && let Some((_, suffix)) = tail.split_once(" of type=")
    {
        let q = runtime::format(ch, "%.2f", &[Value::double(v.getPhredScaledQual())])?;
        text = format!("{prefix} Q{q} of type={suffix}");
    }
    Ok(text)
}

impl Thresholds {
    fn sample<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        v: Option<&VariantContext>,
        call: bool,
    ) -> Result<Sample, Fault> {
        let Some(v) = v else {
            return Ok(Sample::State(0));
        };
        // Six additional call-only genotypes precede NO_CALL.
        let state = |i: usize| Ok(Sample::State(if call { i + 6 } else { i }));
        if v.isMixed() {
            return state(10);
        }
        let g = v
            .getGenotypeByIndex(0)
            .map_err(unmapped)?
            .ok_or_else(|| Fault::Internal("empty sample context".into()))?;
        if v.isFiltered() {
            if !call || !self.ignore {
                return state(8);
            }
        } else if g.isNoCall() {
            return state(5);
        } else if g.isFiltered() {
            return state(9);
        } else if g.getGQ() != -1 && g.getGQ() < self.gq {
            return state(6);
        } else if g.getDP() != -1 && g.getDP() < self.dp {
            return state(7);
        } else if g.isMixed() {
            return state(5);
        }
        let [a, b] = g.getAlleles() else {
            let msg = format!(
                "Genotype for Variant Context: {} does not have exactly 2 alleles",
                describe(ch, v)?
            );
            return Err(exception(ch, "java.lang.IllegalStateException", Some(msg)));
        };
        Ok(Sample::Bases(Alleles {
            reference: v.getReference().getBaseString(),
            bases: [a.getBaseString(), b.getBaseString()],
        }))
    }

    pub fn determine<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        truth: Option<&VariantContext>,
        call: Option<&VariantContext>,
    ) -> Result<(usize, usize), Fault> {
        let mut t = self.sample(ch, truth, false)?;
        let mut c = self.sample(ch, call, true)?;
        if let (Sample::Bases(x), Sample::Bases(y)) = (&mut t, &mut c)
            && x.reference != y.reference
        {
            let (short, long) = if x.reference.len() < y.reference.len() {
                (x, y)
            } else {
                (y, x)
            };
            let Some(extra) = long.reference.strip_prefix(&short.reference) else {
                let msg = format!(
                    "Ref alleles mismatch between: {} and {}",
                    describe(ch, truth.unwrap())?,
                    describe(ch, call.unwrap())?
                );
                return Err(exception(ch, "java.lang.IllegalStateException", Some(msg)));
            };
            for a in &mut short.bases {
                if a != "." && a != "*" {
                    a.insert_str(short.reference.len().min(a.len()), extra);
                }
            }
            short.reference.push_str(extra);
        }
        // The shared second truth alternate becomes VAR1 in both calls.
        let mut all = Vec::new();
        for s in [&t, &c] {
            if let Sample::Bases(a) = s {
                if all.is_empty() {
                    all.push(&a.reference);
                }
                if all.len() == 3 && a.bases.contains(all[2]) {
                    all.swap(1, 2);
                }
                for b in &a.bases {
                    if !all.contains(&b) {
                        all.push(b);
                    }
                }
            }
        }
        let classify = |s: &Sample| match s {
            Sample::State(i) => Ok(*i),
            Sample::Bases(a) => {
                let index = |x: &String| all.iter().position(|b| *b == x).expect("allele inserted");
                let x = index(&a.bases[0]);
                let y = index(&a.bases[1]);
                match (x.min(y), x.max(y)) {
                    (0, 0) => Ok(1),
                    (0, 1) => Ok(2),
                    (1, 2) => Ok(3),
                    (1, 1) => Ok(4),
                    (0, 2) => Ok(5),
                    (0, 3) => Ok(6),
                    (1, 3) => Ok(7),
                    (2, 3) | (3, 4) => Ok(8),
                    (2, 2) => Ok(9),
                    (3, 3) => Ok(10),
                    _ => Err(Fault::Internal("invalid diploid allele pair".into())),
                }
            }
        };
        Ok((classify(&t)?, classify(&c)?))
    }
}
