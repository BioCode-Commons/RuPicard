//! Port of `picard/analysis/directed/TargetedPcrMetricsCollector.java` (owner: T18).

use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;

use super::collect_targeted_metrics::Panel;
use super::collect_targeted_metrics::pending_target::Metrics;
use super::collect_targeted_pcr_metrics::CollectTargetedPcrMetrics;

impl Panel for CollectTargetedPcrMetrics {
    const COMMAND: &'static str = "picard.analysis.directed.CollectTargetedPcrMetrics";
    const INTERVALS: &'static str = "AMPLICON_INTERVALS";
    const PROBE_LIST: bool = false;
    const NAME: &'static str = "CUSTOM_AMPLICON_SET_NAME";
    const BEAN: &'static str = "picard.analysis.directed.TargetedPcrMetrics";
    // The three inherited TargetMetricsBase columns precede PanelMetricsBase.
    const COLUMNS: &'static str = concat!(
        "CUSTOM_AMPLICON_SET\tAMPLICON_TERRITORY\tON_AMPLICON_BASES\tNEAR_AMPLICON_BASES\t",
        "OFF_AMPLICON_BASES\tPCT_AMPLIFIED_BASES\tPCT_OFF_AMPLICON\tON_AMPLICON_VS_SELECTED\t",
        "MEAN_AMPLICON_COVERAGE\tFOLD_ENRICHMENT\tPF_SELECTED_PAIRS\tPF_SELECTED_UNIQUE_PAIRS\t",
        "ON_TARGET_FROM_PAIR_BASES"
    );

    fn convert<T: Transport>(
        _: &mut Channel<T>,
        _: &Caps,
        m: &Metrics,
    ) -> Result<Vec<Value>, Fault> {
        let selected = (m.on + m.near) as f64;
        let size = m.probe_size as f64;
        let on = m.on as f64;
        let denominator = m.denominator();
        Ok(vec![
            Value::Str(m.name.clone()),
            Value::Long(m.probe_size),
            Value::Long(m.on),
            Value::Long(m.near),
            Value::Long(m.off),
            Value::double(selected / denominator),
            Value::double(m.off as f64 / denominator),
            Value::double(on / selected),
            Value::double(on / size),
            Value::double((on / denominator) / (size / m.genome as f64)),
            Value::Long(m.pairs),
            Value::Long(m.unique_pairs),
            Value::Long(m.paired_bases),
        ])
    }
}
