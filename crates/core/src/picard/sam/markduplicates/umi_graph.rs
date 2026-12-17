//! Port of `picard/sam/markduplicates/UmiGraph.java` (owner: T17).

use super::util::read_ends_for_mate_cigar::record_error;
use crate::helpers::hts_records::exception;
use crate::picard::picard_exception::picard_exception;
use crate::picard::util::graph_utils::Graph;
use ruhtsjdk::htsjdk::samtools::util::StringUtil;
use ruhtsjdk::htsjdk::samtools::{DuplicateSet, SAMRecord};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::functions::{History, Key, orders};
use std::collections::BTreeMap;

// The caller supplies distinct keys in first-observation order. Use the JVM
// for both the stream collector and the explicit map of cluster IDs.
pub(super) fn order<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    keys: Vec<Value>,
    collector: bool,
) -> Result<Vec<usize>, Fault> {
    if keys.len() < 2 {
        return Ok((0..keys.len()).collect());
    }
    let mut h = History::new();
    let places: Vec<_> = keys.into_iter().map(|v| h.key(Key::Value(v))).collect();
    let map = if collector {
        h.to_map(&places)
    } else {
        let m = h.map(None);
        for p in places {
            h.put(m, p);
        }
        m
    };
    h.ask(map);
    Ok(orders(ch, caps, &[h])?[0][0]
        .iter()
        .map(|&p| p as usize)
        .collect())
}

pub(super) struct UmiGraph<'a> {
    records: &'a mut [SAMRecord],
    tag: &'a str,
    allow: bool,
    labels: Vec<String>,
    counts: Vec<usize>,
    index: Vec<usize>,
}

impl<'a> UmiGraph<'a> {
    pub(super) fn new<T: Transport>(
        ch: &mut Channel<T>,
        records: &'a mut [SAMRecord],
        tag: &'a str,
        allow: bool,
    ) -> Result<Self, Fault> {
        // Check missing attributes across the entire set before testing
        // the alphabet. Empty strings stand in for allowed missing tags.
        for rec in records.iter() {
            if rec
                .getStringAttribute(tag)
                .map_err(|e| record_error(ch, e.into()))?
                .is_none()
                && !allow
            {
                return Err(picard_exception(
                    ch,
                    &JavaString::of(&format!(
                        "Read {} does not contain a UMI with the {tag} attribute.",
                        rec.getReadName().unwrap_or("null")
                    )),
                ));
            }
        }
        let mut lookup = BTreeMap::new();
        let mut labels = Vec::new();
        let mut counts = Vec::new();
        let mut index = Vec::new();
        for rec in records.iter() {
            let umi = rec
                .getStringAttribute(tag)
                .map_err(|e| record_error(ch, e.into()))?
                .unwrap_or_default();
            if !umi.bytes().all(|b| b"ATCGNatcgn-".contains(&b)) {
                return Err(picard_exception(
                    ch,
                    &JavaString::of(
                        "UMI found with illegal characters.  UMIs must match the regular expression ^[ATCGNatcgn-]*$.",
                    ),
                ));
            }
            let i = *lookup.entry(umi).or_insert_with(|| {
                labels.push(umi.to_owned());
                counts.push(0);
                labels.len() - 1
            });
            counts[i] += 1;
            index.push(i);
        }
        Ok(Self {
            records,
            tag,
            allow,
            labels,
            counts,
            index,
        })
    }

    pub(super) fn join<T: Transport>(
        self,
        ch: &mut Channel<T>,
        caps: &Caps,
        distance: i32,
    ) -> Result<Vec<(DuplicateSet, String)>, Fault> {
        let keys = self
            .labels
            .iter()
            .map(|s| Value::Str(JavaString::of(s)))
            .collect();
        let ids = order(ch, caps, keys, true)?;
        let mut graph = Graph::new();
        for (i, &a) in ids.iter().enumerate() {
            graph.add_node(a);
            for &b in &ids[i + 1..] {
                if StringUtil::isWithinHammingDistance(&self.labels[a], &self.labels[b], distance)
                    .map_err(|e| exception(ch, "java.lang.IllegalArgumentException", Some(e)))?
                {
                    graph.add_edge(a, b);
                }
            }
        }
        let mut components = vec![0; ids.len()];
        for (&key, c) in graph.get_nodes().iter().zip(graph.cluster_of_each_node()) {
            components[key] = c;
        }
        let mut groups = BTreeMap::<i32, Vec<usize>>::new();
        let mut group_ids = Vec::new();
        for (i, &key) in self.index.iter().enumerate() {
            let id = components[key];
            groups
                .entry(id)
                .or_insert_with(|| {
                    group_ids.push(id);
                    Vec::new()
                })
                .push(i);
        }
        let mut result = Vec::new();
        for slot in order(
            ch,
            caps,
            group_ids.iter().copied().map(Value::Int).collect(),
            false,
        )? {
            let group = &groups[&group_ids[slot]];
            let mut subset = DuplicateSet::new();
            // First occurrence breaks ties. Prefer any unambiguous UMI,
            // otherwise take the one with fewest uppercase Ns.
            let mut best = None;
            let mut fewest = usize::MAX;
            let mut most = 0;
            for &i in group {
                let k = self.index[i];
                let umi = &self.labels[k];
                let n = umi.matches('N').count();
                if n == 0 && self.counts[k] > most {
                    most = self.counts[k];
                    best = Some(umi);
                } else if most == 0 && n < fewest {
                    fewest = n;
                    best = Some(umi);
                }
                let rec = &mut self.records[i];
                if self.allow && umi.is_empty() {
                    rec.setAttribute(self.tag, None)
                        .map_err(|e| record_error(ch, e.into()))?;
                }
                subset.add(rec.clone()).map_err(|e| record_error(ch, e))?;
            }
            let inferred = best.ok_or_else(|| Fault::Internal("empty UMI component".into()))?;
            result.push((subset, inferred.clone()));
        }
        Ok(result)
    }
}
