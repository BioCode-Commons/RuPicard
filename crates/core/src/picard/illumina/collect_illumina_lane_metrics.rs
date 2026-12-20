//! Port of `picard/illumina/CollectIlluminaLaneMetrics.java` (owner: T33B).

use crate::helpers::{
    hts_fastq,
    hts_illumina::{info, read, text},
    hts_metrics2::Report,
    hts_records::{common, file, order_caps},
    hts_runfolder::{self as run, TileRecord},
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    functions::{self, History, Key},
    runtime,
};
use std::{collections::BTreeMap, path::Path};

const CLASS: &str = "picard.illumina.CollectIlluminaLaneMetrics";
const COLLECTOR: &str = "picard.illumina.CollectIlluminaLaneMetrics$IlluminaLaneMetricsCollector";
const READS: [&str; 2] = ["FIRST", "SECOND"];

#[derive(Default)]
pub struct CollectIlluminaLaneMetrics;

fn groups<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    values: impl Iterator<Item = Value>,
) -> Result<Vec<i32>, Fault> {
    let mut h = History::new();
    let ids: Vec<_> = values.map(|v| h.key(Key::Value(v))).collect();
    let map = h.grouping_by(&ids);
    h.ask(map);
    Ok(functions::orders(ch, caps, &[h])?[0][0].clone())
}

// TileMetricsUtil first retains the last record for each key, then groups
// HashMap.values by location. The traversal also sets the order of warnings.
fn locations<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    rows: &[TileRecord],
) -> Result<Vec<(u16, u16)>, Fault> {
    let mut names = BTreeMap::new();
    let mut h = History::new();
    let map = h.map(None);
    for r in rows {
        let n = names.len() as i32;
        let id = *names.entry((r.lane, r.tile, r.code)).or_insert(n);
        // Picard TileMetricsOutReader.IlluminaLaneTileCode.hashCode
        let hash = (i32::from(r.lane) * 31 + i32::from(r.tile)) * 31 + i32::from(r.code);
        let key = h.key(Key::Ticket { id, hash });
        h.put(map, key);
    }
    h.ask(map);
    let order = functions::orders(ch, caps, &[h])?;
    let sites: Vec<_> = order[0][0]
        .iter()
        .map(|&i| {
            let r = rows[i as usize];
            (r.lane, r.tile)
        })
        .collect();
    let indices = groups(
        ch,
        caps,
        sites
            .iter()
            .map(|(lane, tile)| text(&format!("{lane}:{tile}"))),
    )?;
    Ok(indices.iter().map(|&i| sites[i as usize]).collect())
}

#[derive(Default)]
struct Lane {
    area: f64,
    clusters: f64,
    phase: [[Vec<f32>; 2]; 2],
}

fn median(values: &mut [f32]) -> Value {
    values.sort_unstable_by(f32::total_cmp);
    let n = values.len();
    let mid = (f64::from(values[(n - 1) / 2]) + f64::from(values[n / 2])) / 2.;
    Value::double(f64::from(mid as f32 * 100.))
}

impl<T: Transport> Program<T> for CollectIlluminaLaneMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let root = file(clp, CLASS, "RUN_DIRECTORY")?;
        let out = file(clp, CLASS, "OUTPUT_DIRECTORY")?;
        let prefix = hts_fastq::text(clp, CLASS, "OUTPUT_PREFIX")?
            .ok_or_else(|| Fault::Internal("missing prefix".into()))?;
        let ext = hts_fastq::text(clp, CLASS, "FILE_EXTENSION")?.unwrap_or_default();
        let validation = common(clp)?.validation_stringency;
        let xml = Path::new(&root).join("RunInfo.xml");
        bytes::assert_file_is_readable(clp.ch, &JavaString::of(&xml.to_string_lossy()))?;
        let templates = run::templates(&read(clp.ch, &xml)?).map_err(Fault::Internal)?;
        let path = Path::new(&root).join(run::INTEROP);
        bytes::assert_file_is_readable(clp.ch, &JavaString::of(&path.to_string_lossy()))?;
        let rows = run::records(&read(clp.ch, &path)?).map_err(Fault::Internal)?;
        let caps = order_caps(clp.ch)?;
        let sites = locations(clp.ch, &caps, &rows)?;
        let mut metrics = BTreeMap::new();
        for r in rows {
            metrics
                .entry((r.lane, r.tile))
                .or_insert_with(BTreeMap::new)
                .insert(r.code, r.value);
        }
        let mut lanes = BTreeMap::new();
        for site in &sites {
            let codes = &metrics[site];
            let lane = lanes.entry(site.0).or_insert_with(Lane::default);
            if codes[&100] > 0. {
                lane.area += f64::from(codes[&102] / codes[&100]);
            }
            lane.clusters += f64::from(codes[&102]);
            for (i, &descriptor) in templates.iter().enumerate() {
                let phase = 200 + 2 * descriptor as u16;
                let pre = phase + 1;
                let values = match (codes.get(&phase), codes.get(&pre)) {
                    (Some(&a), Some(&b)) => [a, b],
                    pair => {
                        let message = format!(
                            "Don't have both phasing and prephasing values for {} read cycle {}.  Phasing code was {phase} and prephasing code was {pre}.",
                            READS[i],
                            descriptor + 1
                        );
                        if pair != (None, None) || validation == "STRICT" {
                            return Err(picard_exception(clp.ch, &JavaString::of(&message)));
                        }
                        if validation == "LENIENT" {
                            runtime::log(
                                clp.ch,
                                "picard.illumina.parser.TileMetricsUtil",
                                runtime::Level::Warning,
                                None,
                                &[text(&message)],
                            )?;
                        }
                        [0., 0.]
                    }
                };
                for (v, x) in lane.phase[i].iter_mut().zip(values) {
                    v.push(x);
                }
            }
        }
        let mut density = Report::default();
        let mut phasing = Report::default();
        for index in groups(
            clp.ch,
            &caps,
            sites.iter().map(|s| Value::Int(i32::from(s.0))),
        )? {
            let number = sites[index as usize].0;
            let mut lane = lanes
                .remove(&number)
                .ok_or_else(|| Fault::Internal("missing lane".into()))?;
            let id = Value::Long(i64::from(number));
            let ratio = if lane.area > 0. {
                lane.clusters / lane.area
            } else {
                0.
            };
            density.rows.push(vec![Value::double(ratio), id.clone()]);
            for (name, [a, b]) in READS.iter().zip(&mut lane.phase).take(templates.len()) {
                phasing
                    .rows
                    .push(vec![id.clone(), text(name), median(a), median(b)]);
            }
        }
        for (report, suffix, bean, columns) in [
            (
                density,
                "illumina_lane_metrics",
                "picard.illumina.IlluminaLaneMetrics",
                "CLUSTER_DENSITY\tLANE",
            ),
            (
                phasing,
                "illumina_phasing_metrics",
                "picard.illumina.IlluminaPhasingMetrics",
                "LANE\tTYPE_NAME\tPHASING_APPLIED\tPREPHASING_APPLIED",
            ),
        ] {
            let output = Path::new(&out).join(format!("{prefix}.{suffix}{ext}"));
            info(
                clp.ch,
                COLLECTOR,
                &format!(
                    "Writing {} lane metrics to {} ...",
                    report.rows.len(),
                    output.display()
                ),
            )?;
            report.write(
                clp,
                &JavaString::of(&output.to_string_lossy()),
                bean,
                columns,
                "",
            )?;
        }
        Ok(0)
    }
}
