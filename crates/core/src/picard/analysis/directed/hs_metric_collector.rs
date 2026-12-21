//! Port of `picard/analysis/directed/HsMetricCollector.java` (owner: T18).

use super::collect_hs_metrics::CollectHsMetrics;
use super::collect_targeted_metrics::Panel;
use super::collect_targeted_metrics::pending_target::Metrics;
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::functions::{self, Function};

impl Panel for CollectHsMetrics {
    const COMMAND: &'static str = "picard.analysis.directed.CollectHsMetrics";
    const INTERVALS: &'static str = "BAIT_INTERVALS";
    const PROBE_LIST: bool = true;
    const NAME: &'static str = "BAIT_SET_NAME";
    const BEAN: &'static str = "picard.analysis.directed.HsMetrics";
    const COLUMNS: &'static str = concat!(
        "BAIT_SET\tBAIT_TERRITORY\tBAIT_DESIGN_EFFICIENCY\tON_BAIT_BASES\tNEAR_BAIT_BASES\tOFF_BAIT_BASES\t",
        "PCT_SELECTED_BASES\tPCT_OFF_BAIT\tON_BAIT_VS_SELECTED\tMEAN_BAIT_COVERAGE\t",
        "PCT_USABLE_BASES_ON_BAIT\tPCT_USABLE_BASES_ON_TARGET\tFOLD_ENRICHMENT\tHS_LIBRARY_SIZE\t",
        "HS_PENALTY_10X\tHS_PENALTY_20X\tHS_PENALTY_30X\tHS_PENALTY_40X\tHS_PENALTY_50X\tHS_PENALTY_100X"
    );
    fn convert<T: Transport>(
        ch: &mut Channel<T>,
        caps: &Caps,
        m: &Metrics,
    ) -> Result<Vec<Value>, Fault> {
        let library = estimate_library_size(ch, caps, m)?;
        let selected = (m.on + m.near) as f64;
        let on = m.on as f64;
        let size = m.probe_size as f64;
        let denom = m.denominator();
        let mut values = vec![
            Value::Str(m.name.clone()),
            Value::Long(m.probe_size),
            Value::double(m.target_size as f64 / size),
            Value::Long(m.on),
            Value::Long(m.near),
            Value::Long(m.off),
            Value::double(selected / denom),
            Value::double(m.off as f64 / denom),
            Value::double(on / selected),
            Value::double(on / size),
            Value::double(on / m.bases as f64),
            Value::double(m.on_target as f64 / m.bases as f64),
            Value::double((on / denom) / (size / m.genome as f64)),
            library.map_or(Value::Null, Value::Long),
        ];
        for goal in [10., 20., 30., 40., 50., 100.] {
            values.push(Value::double(match library {
                Some(size) => penalty(ch, caps, m, size as f64, goal)?,
                None => 0.,
            }));
        }
        Ok(values)
    }
}

// DuplicationMetrics.estimateLibrarySize, for 0 <= unique <= pairs.
fn estimate_library_size<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    m: &Metrics,
) -> Result<Option<i64>, Fault> {
    if m.pairs == m.unique_pairs {
        return Ok(None);
    }
    let unique = m.unique_pairs as f64;
    let mut f =
        |x: f64| -> Result<f64, Fault> {
            Ok(unique / x - 1.
                + functions::math(ch, caps, Function::Exp, &[-(m.pairs as f64) / x])?[0])
        };
    let (mut low, mut high) = (1., 100.);
    while f(high * unique)? > 0. {
        high *= 10.;
    }
    for _ in 0..40 {
        let mid = (low + high) / 2.;
        let y = f(mid * unique)?;
        if y == 0. {
            break;
        }
        if y > 0. {
            low = mid;
        } else if y < 0. {
            high = mid;
        }
    }
    Ok(Some((unique * (low + high) / 2.) as i64))
}

fn penalty<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    m: &Metrics,
    size: f64,
    goal: f64,
) -> Result<f64, Fault> {
    let mean = m.paired_bases as f64 / m.target_size as f64;
    let target = (goal / mean) * m.fold80;
    let pairs = m.pairs as f64;
    let unique = m.unique_pairs as f64;
    // The convergence test cannot pass for nonfinite goals or when
    // even the limiting number of distinct molecules is insufficient.
    if !target.is_finite() || target == 0. || (target - size / unique) / target > 0.001 {
        return Ok(-1.);
    }
    let mut x = target;
    let mut increment = 1.;
    let mut up = target >= 1.;
    for _ in 0..10000 {
        let exp = functions::math(ch, caps, Function::Exp, &[-(x * pairs) / size])?[0];
        let roi = size * (1. - exp) / unique;
        if (roi - target).abs() / target <= 0.001 {
            let fraction = (unique * target) / (pairs * x);
            return Ok((1. / fraction)
                * m.fold80
                * (1. / (m.on_target as f64 / m.unique_aligned as f64)));
        }
        if (roi > target && up) || (roi < target && !up) {
            increment /= 2.;
            up = !up;
        }
        x += if up { increment } else { -increment };
    }
    Ok(-1.)
}
