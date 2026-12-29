//! Port of picard/sam/markduplicates/UmiGraph.java (owner: T17).
#![allow(non_snake_case)]

use super::umi_util::UmiUtil;
use crate::helpers::exceptions::{self, raised};
use crate::picard::util::graph_utils::{find_rep_node, join_nodes, map_order};
use ruhtsjdk::htsjdk::samtools::{
    DuplicateSet, SAMRecord, SAMRecordError, SAMTagValue, util::StringUtil,
};
use rupicard_jdk::java::{
    lang::{j_str::JStr, throwable::ThrowableRef},
    util::hash_map::StringValueMap,
};
use std::{collections::HashMap, sync::Arc};

pub(super) type Checked<T> = Result<T, ThrowableRef>;

pub(super) fn record_error(e: SAMRecordError) -> ThrowableRef {
    exceptions::of(&e)
}

pub struct UmiGraph<'a> {
    pub(super) set: &'a mut DuplicateSet,
    umiTag: &'a str,
    molecularIdentifierTag: Option<&'a str>,
    allowMissingUmis: bool,
    duplexUmis: bool,
    umi: Vec<String>,
    umiCounts: HashMap<String, i64>,
    duplicateSetID: Vec<i32>,
}

impl<'a> UmiGraph<'a> {
    // Equivalence: EQP-UMI-SINGLE
    pub fn new(
        set: &'a mut DuplicateSet,
        umiTag: &'a str,
        molecularIdentifierTag: Option<&'a str>,
        allowMissingUmis: bool,
        duplexUmis: bool,
    ) -> Checked<Self> {
        let records = set.getRecordsMut(true).map_err(record_error)?;
        // Fill every missing attribute before normalization, including the
        // empty value left behind if subsequent duplex validation fails.
        for rec in &mut *records {
            if rec
                .getStringAttribute(umiTag)
                .map_err(|e| record_error(e.into()))?
                .is_none()
            {
                if !allowMissingUmis {
                    return Err(raised(
                        "picard.PicardException",
                        format!(
                            "Read {} does not contain a UMI with the {umiTag} attribute.",
                            rec.tryGetReadName()
                                .map_err(exceptions::record_error)?
                                .unwrap_or("null")
                        ),
                    ));
                }
                rec.setAttribute(umiTag, SAMTagValue::String(String::new()))
                    .map_err(|e| record_error(e.into()))?;
            }
        }
        // With one read, groupingBy has exactly one entry and its only
        // possible iteration order. Keep the count for callers of join.
        if let [record] = records {
            let label = normalized(record, umiTag, duplexUmis)?;
            return Ok(Self {
                set,
                umiTag,
                molecularIdentifierTag,
                allowMissingUmis,
                duplexUmis,
                umiCounts: HashMap::from([(label.clone(), 1)]),
                umi: vec![label],
                duplicateSetID: vec![0],
            });
        }
        let mut order = StringValueMap::default();
        let mut umiCounts = HashMap::<String, i64>::new();
        for rec in records {
            let label = normalized(rec, umiTag, duplexUmis)?;
            // groupingBy uses computeIfAbsent, including on repeated keys.
            order.compute_if_absent(Some(JStr::from(label.as_str())), |_| label.clone());
            let count = umiCounts.entry(label).or_default();
            *count = count.wrapping_add(1);
        }
        let umi = order.values().cloned().collect::<Vec<_>>();
        let duplicateSetID = (0..umi.len() as i32).collect();
        Ok(Self {
            set,
            umiTag,
            molecularIdentifierTag,
            allowMissingUmis,
            duplexUmis,
            umi,
            umiCounts,
            duplicateSetID,
        })
    }

    // Equivalence: EQP-UMI-SINGLE
    /// The iterator owns its input set. With one read there are no edges,
    /// the only label wins (also with Ns), and the child accepts the read.
    /// The public join method must retain the parent, so only this caller
    /// can transfer ownership.
    pub(super) fn into_subsets(mut self, distance: i32) -> Checked<Vec<DuplicateSet>> {
        if self.set.size() != 1 {
            return self.joinUmisIntoDuplicateSets(distance);
        }
        let assigned = self.umi.pop().map(Arc::new);
        let parent = std::mem::take(self.set);
        let mut record = parent
            .intoRecords()
            .map_err(record_error)?
            .pop()
            .expect("one read");
        assign(
            &mut record,
            &assigned,
            self.umiTag,
            self.molecularIdentifierTag,
            self.allowMissingUmis,
            self.duplexUmis,
        )?;
        let mut child = DuplicateSet::new();
        child.add(record).map_err(record_error)?;
        Ok(vec![child])
    }

    // Equivalence: EQP-UMI-EDGES
    pub fn joinUmisIntoDuplicateSets(
        &mut self,
        maxEditDistanceToJoin: i32,
    ) -> Checked<Vec<DuplicateSet>> {
        self.duplicateSetID = cluster_labels(&self.umi, maxEditDistanceToJoin)?;

        let ids = self.getDuplicateSetsFromUmis();
        let mut keys = Vec::new();
        let mut groups = HashMap::<Option<i32>, Vec<usize>>::new();
        let records = self.set.getRecordsMut(true).map_err(record_error)?;
        for (i, rec) in records.iter().enumerate() {
            let label =
                UmiUtil::getTopStrandNormalizedUmi(Some(rec), Some(self.umiTag), self.duplexUmis)?;
            let key = label.as_ref().and_then(|s| ids.get(s)).copied();
            groups
                .entry(key)
                .or_insert_with(|| {
                    keys.push(key);
                    Vec::new()
                })
                .push(i);
        }

        let mut sets = Vec::with_capacity(groups.len());
        for slot in map_order(&keys) {
            let group = &groups[&keys[slot]];
            let mut subset = DuplicateSet::new();
            // DuplicateSet.add can reject a record. Picard ignores its return
            // code but still considers that record when selecting a label.
            let mut added = Vec::with_capacity(group.len());
            for &i in group {
                added.push(subset.add(records[i].clone()).map_err(record_error)? == 0);
            }
            let mut max_count = 0;
            let mut assigned = None;
            let mut fewest_n = None;
            let mut n_count = usize::MAX;
            for &i in group {
                let label = normalized(&records[i], self.umiTag, self.duplexUmis)?;
                let ns = label.matches('N').count();
                if ns > 0 {
                    if ns < n_count {
                        n_count = ns;
                        fewest_n = Some(label);
                    }
                } else {
                    let count = *self.umiCounts.get(&label).ok_or_else(|| {
                        ThrowableRef::from(exceptions::without_message(
                            "java.lang.NullPointerException",
                        ))
                    })?;
                    if count > max_count {
                        max_count = count;
                        assigned = Some(label);
                    }
                }
            }
            let assigned = assigned.or(fewest_n).map(Arc::new);
            let mut children = subset
                .getRecordsMut(false)
                .map_err(record_error)?
                .iter_mut();
            for (&i, in_set) in group.iter().zip(added) {
                let rec = &mut records[i];
                let clear = assign(
                    rec,
                    &assigned,
                    self.umiTag,
                    self.molecularIdentifierTag,
                    self.allowMissingUmis,
                    self.duplexUmis,
                )?;
                if in_set {
                    // RuHTSJDK owns each record. Mirror the original's new
                    // attributes before any lazy sorting of the child set.
                    let child = children.next().expect("accepted subset entry");
                    if clear || self.molecularIdentifierTag.is_some() {
                        *child = rec.clone();
                    } else {
                        child.setTransientAttribute(
                            UmiUtil::INFERRED_UMI_TRANSIENT_TAG,
                            assigned
                                .clone()
                                .map(|s| s as Arc<dyn std::any::Any + Send + Sync>),
                        );
                    }
                }
            }
            sets.push(subset);
        }
        Ok(sets)
    }

    fn getDuplicateSetsFromUmis(&self) -> HashMap<String, i32> {
        self.umi
            .iter()
            .cloned()
            .zip(self.duplicateSetID.iter().copied())
            .collect()
    }
}

// Equivalence: EQP-UMI-EDGES
/// The numbers that [`Graph`](crate::picard::util::graph_utils::Graph) gives the clusters of the
/// labels, without keeping its edges: a position can have very many labels.
fn cluster_labels(labels: &[String], distance: i32) -> Checked<Vec<i32>> {
    let n = labels.len();
    // The graph compares label 0 with all others first, so a wrong length shows here.
    for label in labels.iter().skip(1) {
        StringUtil::isWithinHammingDistance(&labels[0], label, distance)
            .map_err(|s| raised("java.lang.IllegalArgumentException", s))?;
    }
    // The labels differ from each other and are ASCII, see normalized_umi.
    let distance = distance.max(0) as u32;
    if distance == 0 {
        return Ok((0..n as i32).collect());
    }
    let letters = labels.concat().into_bytes();
    let length = labels.first().map_or(0, String::len);
    let label = |i: usize| &letters[i * length..][..length];
    // Many labels: look up those with one other letter instead of comparing all.
    let index = (distance == 1 && n >= 512)
        .then(|| (0..n).map(|i| (label(i), i)).collect::<HashMap<_, _>>());
    let mut changed = Vec::new();
    // The neighbors of label i that are wanted, which i itself never is, in the order of the labels.
    let mut neighbors = |i: usize, wanted: &dyn Fn(usize) -> bool, row: &mut Vec<usize>| {
        row.clear();
        let own = label(i);
        let Some(index) = &index else {
            let differences = |j| {
                own.iter()
                    .zip(label(j))
                    .map(|(a, b)| u32::from(a != b))
                    .sum()
            };
            row.extend((0..n).filter(|&j| wanted(j) && distance >= differences(j)));
            return;
        };
        changed.clear();
        changed.extend_from_slice(own);
        for (place, &letter) in own.iter().enumerate() {
            for other in *b"ATCGNatcgn-" {
                changed[place] = other;
                let found = index.get(changed.as_slice()).copied();
                row.extend(found.filter(|&j| wanted(j)));
            }
            changed[place] = letter;
        }
        row.sort_unstable();
    };

    // The graph adds node i and then its edges to later labels, which can add their nodes early.
    let mut row = Vec::new();
    let mut rank = vec![usize::MAX; n];
    let mut order = Vec::with_capacity(n);
    for i in 0..n {
        if order.len() == n {
            break;
        }
        neighbors(i, &|j| j > i && rank[j] == usize::MAX, &mut row);
        for j in std::iter::once(i).chain(row.iter().copied()) {
            if rank[j] == usize::MAX {
                rank[j] = order.len();
                order.push(j);
            }
        }
    }

    // It then joins each node with its neighbors. An earlier neighbor has done that already.
    let mut cluster: Vec<_> = (0..n).collect();
    for i in order {
        neighbors(i, &|j| rank[j] > rank[i], &mut row);
        for &j in &row {
            join_nodes(&mut cluster, rank[j], rank[i]);
        }
    }
    let number = |rank| find_rep_node(&mut cluster, rank) as i32;
    Ok(rank.into_iter().map(number).collect())
}

fn assign(
    rec: &mut SAMRecord,
    assigned: &Option<Arc<String>>,
    umi_tag: &str,
    molecule: Option<&str>,
    allow_missing: bool,
    duplex: bool,
) -> Checked<bool> {
    let clear = allow_missing
        && rec
            .getStringAttribute(umi_tag)
            .map_err(|e| record_error(e.into()))?
            == Some("");
    if clear {
        rec.setAttribute(umi_tag, None)
            .map_err(|e| record_error(e.into()))?;
    } else {
        UmiUtil::setMolecularIdentifier(
            Some(rec),
            assigned.as_deref().map(String::as_str),
            molecule,
            duplex,
        )?;
    }
    rec.setTransientAttribute(
        UmiUtil::INFERRED_UMI_TRANSIENT_TAG,
        assigned
            .clone()
            .map(|s| s as Arc<dyn std::any::Any + Send + Sync>),
    );
    Ok(clear)
}

fn normalized(rec: &SAMRecord, tag: &str, duplex: bool) -> Checked<String> {
    UmiUtil::getTopStrandNormalizedUmi(Some(rec), Some(tag), duplex)?.ok_or_else(|| {
        raised(
            "java.lang.NullPointerException",
            r#"Cannot invoke "String.contains(java.lang.CharSequence)" because "umi" is null"#,
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::util::graph_utils::Graph;

    #[test]
    fn empty_input_has_no_components() {
        let mut input = DuplicateSet::new();
        let mut graph = UmiGraph::new(&mut input, "RX", Some("MI"), false, false).unwrap();
        assert!(graph.getDuplicateSetsFromUmis().is_empty());
        assert!(graph.joinUmisIntoDuplicateSets(1).unwrap().is_empty());
    }

    /// EQP-UMI-EDGES
    #[test]
    fn rows_number_the_labels_as_the_graph_does() {
        let mut state = 7u64;
        let mut below = |n: usize| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 33) as usize % n
        };
        let (mut joined, mut later) = (0, 0);
        for round in 0..600 {
            // Every 60th time enough labels for the index.
            let many = round % 60 == 0;
            let length = if many { 7 } else { 1 + below(6) };
            let letters = &b"ANCGTatcgn-"[..2 + if many { 9 } else { below(10) }];
            let mut labels: Vec<String> = Vec::new();
            for _ in 0..if many { 700 } else { 1 + below(150) } {
                let label: String = (0..length)
                    .map(|_| char::from(letters[below(letters.len())]))
                    .collect();
                if !labels.contains(&label) {
                    labels.push(label);
                }
            }
            let distance = if many {
                1
            } else {
                below(length + 3) as i32 - 1
            };
            assert!(!many || labels.len() >= 512);
            let mut graph = Graph::new();
            for (i, left) in labels.iter().enumerate() {
                graph.add_node(i);
                for (j, right) in labels.iter().enumerate().skip(i + 1) {
                    if StringUtil::isWithinHammingDistance(left, right, distance).unwrap() {
                        graph.add_edge(i, j);
                    }
                }
            }
            let mut expected = vec![0; labels.len()];
            for (&i, id) in graph.get_nodes().iter().zip(graph.cluster_of_each_node()) {
                expected[i] = id;
            }
            assert_eq!(cluster_labels(&labels, distance).unwrap(), expected);
            joined += usize::from(expected.iter().any(|id| *id != expected[0]));
            later += usize::from(graph.get_nodes().iter().enumerate().any(|(i, n)| i != *n));
            // One label of another length is an error wherever it stands.
            labels.insert(below(labels.len() + 1), "A".repeat(length + 1));
            assert!(cluster_labels(&labels, distance).is_err());
        }
        // Several components, and nodes that an edge adds before their turn.
        assert!(joined > 100 && later > 100, "{joined} {later}");
    }

    /// EQP-UMI-SINGLE
    #[test]
    fn a_single_read_moves_into_the_set_that_the_graph_makes() {
        let flags = [0, 16, 99, 147, 83, 163, 73, 133, 1024, 256];
        let umis = [None, Some(""), Some("ACGT"), Some("ANNT"), Some("AC-GT")];
        let mut moved = 0;
        for (flag, umi, molecule, duplex) in flags.iter().flat_map(|f| {
            umis.iter().flat_map(move |u| {
                [None, Some("MI"), Some("RX")]
                    .into_iter()
                    .flat_map(move |m| [(*f, *u, m, false), (*f, *u, m, true)])
            })
        }) {
            let run = |consume: bool| {
                let mut record = SAMRecord::new(None);
                record.setReadName(Some("read"));
                record.setFlags(flag);
                record.setAlignmentStart(50);
                record.setMateAlignmentStart(80);
                record.setCigarString("4M");
                record.setReadString("ACGT");
                record.setBaseQualityString("IIII").unwrap();
                for (tag, value) in [("MC", Some("2S4M")), ("RX", umi)] {
                    record
                        .setAttribute(tag, value.map(|v| SAMTagValue::String(v.into())))
                        .unwrap();
                }
                let mut set = DuplicateSet::new();
                set.add(record).unwrap();
                let mut graph = match UmiGraph::new(&mut set, "RX", molecule, true, duplex) {
                    Ok(graph) => graph,
                    Err(e) => return Err(format!("{e:?}")),
                };
                let sets = if consume {
                    graph.into_subsets(1)
                } else {
                    graph.joinUmisIntoDuplicateSets(1)
                };
                let mut lines = Vec::new();
                for mut set in sets.map_err(|e| format!("{e:?}"))? {
                    for record in set.getRecords().unwrap() {
                        let umi = record
                            .getTransientAttribute(UmiUtil::INFERRED_UMI_TRANSIENT_TAG)
                            .and_then(|v| v.downcast::<String>().ok());
                        lines.push((record.getSAMString().unwrap(), umi));
                    }
                }
                Ok(lines)
            };
            let (moving, joining) = (run(true), run(false));
            assert_eq!(moving, joining, "{flag} {umi:?} {molecule:?} {duplex}");
            moved += usize::from(moving.is_ok_and(|lines| lines.len() == 1));
        }
        assert!(moved > 100, "{moved}");
    }
}
