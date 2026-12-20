//! Port of `picard/vcf/GenotypeConcordanceCounts.java` (owner: T26).

use super::ga4_gh_scheme::{CALL, SCHEME, TRUTH};
use crate::helpers::{hts_metrics2::Report, hts_wgs::caps};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::functions;

#[derive(Default)]
pub(super) struct Counts(pub [[i64; 17]; 11]);
#[derive(Default)]
pub(super) struct Reports {
    pub summary: Report,
    pub detail: Report,
    pub contingency: Report,
}
pub(super) const HEAD: &str = "VARIANT_TYPE\tTRUTH_SAMPLE\tCALL_SAMPLE";
pub(super) const SUMMARY: &str = concat!(
    "HET_SENSITIVITY\tHET_PPV\tHET_SPECIFICITY\tHOMVAR_SENSITIVITY\tHOMVAR_PPV\tHOMVAR_SPECIFICITY",
    "\tVAR_SENSITIVITY\tVAR_PPV\tVAR_SPECIFICITY\tGENOTYPE_CONCORDANCE\tNON_REF_GENOTYPE_CONCORDANCE"
);
pub(super) const DETAIL: &str = "TRUTH_STATE\tCALL_STATE\tCOUNT\tCONTINGENCY_VALUES";
pub(super) const CONTINGENCY: &str = "TP_COUNT\tTN_COUNT\tFP_COUNT\tFN_COUNT\tEMPTY_COUNT";

fn text(s: &str) -> Value {
    Value::Str(JavaString::of(s))
}

impl Counts {
    pub fn report<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        out: &mut Reports,
        ty: &str,
        truth: &str,
        call: &str,
        all: bool,
    ) -> Result<(), Fault> {
        let labels = || vec![text(ty), text(truth), text(call)];
        let mut total = [0i64; 5];
        // Sensitivity, PPV, specificity for het, hom-var, all variants,
        // followed by full and non-reference concordance.
        let mut rates = [(false, 0., 0.); 11];
        for (i, &t) in TRUTH.iter().enumerate() {
            for (j, &c) in CALL.iter().enumerate() {
                let n = self.0[i][j];
                let states = SCHEME[j][i];
                if all || n > 0 {
                    let mut row = labels();
                    row.extend([text(t), text(c), Value::Long(n), text(states)]);
                    out.detail.rows.push(row);
                }
                if n == 0 {
                    continue;
                }
                let mut add = |k: usize, hit: bool, miss: bool| {
                    if hit {
                        rates[k].1 += n as f64;
                    }
                    if hit || miss {
                        rates[k].2 += n as f64;
                    }
                };
                let het = t.starts_with("HET_");
                let hom = t == "HOM_VAR1";
                let call_het = c.starts_with("HET_");
                let call_hom = c.starts_with("HOM_VAR");
                if i != 0 && j != 0 {
                    add(9, t == c, true);
                    if het || hom || call_het || call_hom {
                        add(10, t == c, true);
                    }
                }
                for state in states.split(',') {
                    let k = match state {
                        "TP" => 0,
                        "TN" => 1,
                        "FP" => 2,
                        "FN" => 3,
                        "EMPTY" => 4,
                        _ => continue,
                    };
                    total[k] = total[k].wrapping_add(n);
                    if het {
                        add(0, k == 0, k == 3);
                    }
                    if call_het {
                        add(1, k == 0, k == 2);
                    }
                    if hom {
                        add(3, k == 0, k == 3);
                    }
                    if call_hom {
                        add(4, k == 0, k == 2);
                    }
                    // VAR_TRUTH_STATES includes hom-ref and missing.
                    if i <= 4 {
                        add(6, k == 0, k == 3);
                        add(8, k == 1, k == 2);
                    }
                    if call_het || call_hom {
                        add(7, k == 0, k == 2);
                    }
                }
            }
        }
        let mut summary = labels();
        let limits = caps(ch)?;
        summary.extend(
            functions::metric_ratios(ch, &limits, &rates)?
                .into_iter()
                .map(Value::Str),
        );
        out.summary.rows.push(summary);
        let mut contingency = labels();
        contingency.extend(total.map(Value::Long));
        out.contingency.rows.push(contingency);
        Ok(())
    }
}
