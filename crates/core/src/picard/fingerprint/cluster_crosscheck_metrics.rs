//! Port of picard/fingerprint/ClusterCrosscheckMetrics.java.
// Copyright (c) The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]
use super::{
    clustered_crosscheck_metric::ClusteredCrosscheckMetric, crosscheck_metric::CrosscheckMetric,
};
use crate::helpers::lifecycle::err_println;
use crate::helpers::{exceptions, hts_batch::read_beans, uncaught::describe};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    metrics::multilevel_metrics::MetricBean,
    util::graph_utils::{Graph, grouping_order, map_order},
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricsFile},
    util::IOUtil,
};
use std::{collections::HashMap, fs::File, io, rc::Rc};

pub struct ClusterCrosscheckMetrics<'a> {
    pub INPUT: &'a str,
    pub OUTPUT: Option<&'a str>,
    pub LOD_THRESHOLD: f64,
    pub headers: MetricsFile<i32>,
}
impl ClusterCrosscheckMetrics<'_> {
    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(self.INPUT)?;
        if let Some(output) = self.OUTPUT {
            IOUtil::assertFileIsWritable(output)?;
        }
        let reader = match File::open(self.INPUT) {
            Ok(f) => f,
            Err(e) => {
                let error = exceptions::file_not_found(self.INPUT, &e);
                err_println!("{}", describe(&error));
                return Ok(1);
            }
        };
        let input = read_beans(reader)?
            .iter()
            .map(|row| {
                if row.getClassName() == ClusteredCrosscheckMetric::CLASS {
                    let item = ClusteredCrosscheckMetric::from_metric_base(row)?;
                    Ok((*item).clone())
                } else {
                    CrosscheckMetric::from_metric_base(row)
                }
            })
            .collect::<io::Result<Vec<_>>>()?;
        let output = self.clusterMetrics(&input)?;
        // The original calls write(File) even when OUTPUT was left null.
        output.writeFile(self.OUTPUT.ok_or("java.lang.NullPointerException")?)?;
        Ok(0)
    }
    fn clusterMetrics(&self, metrics: &[CrosscheckMetric]) -> NativeResult<MetricsFile<i32>> {
        let mut graph = Graph::new();
        for m in metrics {
            let lod=m.LOD_SCORE.as_deref().ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "java.lang.Double.doubleValue()" because "metric.LOD_SCORE" is null"#))?;
            if *lod > self.LOD_THRESHOLD {
                graph.add_edge(
                    m.LEFT_GROUP_VALUE.as_deref(),
                    m.RIGHT_GROUP_VALUE.as_deref(),
                );
            }
        }
        // groupingBy uses computeIfAbsent. The second collector creates a fresh
        // map in the first map's iteration order, then emits clusters in that order.
        let mut ids = HashMap::new();
        let mut sizes = HashMap::<i32, i32>::new();
        let mut first_seen = Vec::new();
        let mut last_repeated = false;
        for (&key, id) in graph.cluster() {
            ids.insert(key, id);
            let size = sizes.entry(id).or_default();
            last_repeated = *size != 0;
            if !last_repeated {
                first_seen.push(id);
            }
            *size += 1;
        }
        let collection: Vec<_> = grouping_order(&first_seen, last_repeated)
            .into_iter()
            .map(|index| first_seen[index])
            .collect();
        // A low-scoring pair still belongs in the output if its endpoints connect.
        let mut groups = HashMap::<i32, Vec<&CrosscheckMetric>>::new();
        for m in metrics {
            if let Some(&id) = ids.get(&m.LEFT_GROUP_VALUE.as_deref())
                && ids.get(&m.RIGHT_GROUP_VALUE.as_deref()) == Some(&id)
            {
                groups.entry(id).or_default().push(m);
            }
        }
        let mut out = MetricsFile::<i32>::new();
        for h in self.headers.getHeaders() {
            out.addHeader(h.clone());
        }
        for index in map_order(&collection) {
            let id = collection[index];
            let size = sizes[&id];
            let mut rows: Vec<Option<MetricBase>> = Vec::new();
            let mut hashes = Vec::new();
            let mut lookup = HashMap::<i32, Vec<usize>>::new();
            for m in groups.remove(&id).unwrap_or_default() {
                let mut bean = ClusteredCrosscheckMetric::from_metric(Some(m))
                    .map_err(|e| e.class.to_owned())?;
                bean.CLUSTER = Some(Rc::new(id));
                bean.CLUSTER_SIZE = Some(Rc::new(size));
                let row = bean.to_metric_base();
                let hash = row.hashCode();
                let bin = lookup.entry(hash).or_default();
                if bin
                    .iter()
                    .any(|&i| rows[i].as_ref().expect("live metric").equals(&row))
                {
                    continue;
                }
                bin.push(rows.len());
                hashes.push(hash);
                rows.push(Some(row));
            }
            for index in map_order(&hashes) {
                out.addMetric(rows[index].take().expect("unique set member"));
            }
        }
        Ok(out)
    }
}
