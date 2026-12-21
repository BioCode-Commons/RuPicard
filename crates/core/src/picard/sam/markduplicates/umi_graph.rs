//! Port of picard/sam/markduplicates/UmiGraph.java (owner: T17).
#![allow(non_snake_case)]

use super::umi_util::UmiUtil;
use crate::picard::util::graph_utils::{Graph, map_order};
use ruhtsjdk::htsjdk::samtools::{
    DuplicateSet, SAMRecord, SAMRecordError, SAMTagValue, util::StringUtil,
};
use rupicard_jdk::java::{
    lang::{j_str::JStr, throwable::ThrowableRef},
    util::hash_map::StringValueMap,
};
use std::{collections::HashMap, sync::Arc};

pub(super) type Checked<T> = Result<T, ThrowableRef>;

pub(super) fn error(class: &'static str, msg: impl Into<String>) -> ThrowableRef {
    ThrowableRef::message(class, Some(Arc::new(JStr::from(msg.into()))))
}
pub(super) fn record_error(e: SAMRecordError) -> ThrowableRef {
    ThrowableRef::message(
        e.className(),
        e.getMessageOrNull().map(|m| Arc::new(JStr::from(m))),
    )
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
                    return Err(error(
                        "picard.PicardException",
                        format!(
                            "Read {} does not contain a UMI with the {umiTag} attribute.",
                            rec.getReadName().unwrap_or("null")
                        ),
                    ));
                }
                rec.setAttribute(umiTag, SAMTagValue::String(String::new()))
                    .map_err(|e| record_error(e.into()))?;
            }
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

    pub fn joinUmisIntoDuplicateSets(
        &mut self,
        maxEditDistanceToJoin: i32,
    ) -> Checked<Vec<DuplicateSet>> {
        let mut graph = Graph::new();
        for (i, left) in self.umi.iter().enumerate() {
            graph.add_node(i);
            for (j, right) in self.umi.iter().enumerate().skip(i + 1) {
                if StringUtil::isWithinHammingDistance(left, right, maxEditDistanceToJoin)
                    .map_err(|s| error("java.lang.IllegalArgumentException", s))?
                {
                    graph.add_edge(i, j);
                }
            }
        }
        for (&k, id) in graph.get_nodes().iter().zip(graph.cluster_of_each_node()) {
            self.duplicateSetID[k] = id;
        }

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
                        ThrowableRef::message("java.lang.NullPointerException", None)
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
                let clear = self.allowMissingUmis
                    && rec
                        .getStringAttribute(self.umiTag)
                        .map_err(|e| record_error(e.into()))?
                        == Some("");
                if clear {
                    rec.setAttribute(self.umiTag, None)
                        .map_err(|e| record_error(e.into()))?;
                } else {
                    UmiUtil::setMolecularIdentifier(
                        Some(rec),
                        assigned.as_deref().map(String::as_str),
                        self.molecularIdentifierTag,
                        self.duplexUmis,
                    )?;
                }
                rec.setTransientAttribute(
                    UmiUtil::INFERRED_UMI_TRANSIENT_TAG,
                    assigned
                        .clone()
                        .map(|s| s as Arc<dyn std::any::Any + Send + Sync>),
                );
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

fn normalized(rec: &SAMRecord, tag: &str, duplex: bool) -> Checked<String> {
    UmiUtil::getTopStrandNormalizedUmi(Some(rec), Some(tag), duplex)?.ok_or_else(|| {
        error(
            "java.lang.NullPointerException",
            r#"Cannot invoke "String.contains(java.lang.CharSequence)" because "umi" is null"#,
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn empty_input_has_no_components() {
        let mut input = DuplicateSet::new();
        let mut graph = UmiGraph::new(&mut input, "RX", Some("MI"), false, false).unwrap();
        assert!(graph.getDuplicateSetsFromUmis().is_empty());
        assert!(graph.joinUmisIntoDuplicateSets(1).unwrap().is_empty());
    }
}
