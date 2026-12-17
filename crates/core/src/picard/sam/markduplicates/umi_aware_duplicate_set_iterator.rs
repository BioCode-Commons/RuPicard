//! Port of `picard/sam/markduplicates/UmiAwareDuplicateSetIterator.java` (owner: T17).

use super::umi_graph::{UmiGraph, order};
use super::umi_metrics::Metrics;
use super::util::read_ends_for_mate_cigar::record_error;
use crate::helpers::hts_records::exception;
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::{DuplicateSet, util::StringUtil};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use std::collections::BTreeMap;

pub(super) struct Umis {
    tag: String,
    distance: i32,
    allow: bool,
    seen: bool,
    libraries: Vec<Option<String>>,
    metrics: BTreeMap<Option<String>, Metrics>,
    pub rows: Vec<Vec<Value>>,
}

impl Umis {
    pub fn new(tag: String, distance: i32, allow: bool) -> Self {
        Self {
            tag,
            distance,
            allow,
            seen: false,
            libraries: Vec::new(),
            metrics: BTreeMap::new(),
            rows: Vec::new(),
        }
    }

    pub fn process<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        mut set: DuplicateSet,
    ) -> Result<Vec<DuplicateSet>, Fault> {
        let rep = set
            .getRepresentative()
            .ok_or_else(|| Fault::Internal("empty duplicate set".into()))?
            .clone();
        let records = set.getRecordsMut(true).map_err(|e| record_error(ch, e))?;
        let graph = UmiGraph::new(ch, records, &self.tag, self.allow)?;
        // Message observed on the stock missing-group fixture.
        const MISSING_GROUP: &str = concat!(
            r#"Cannot invoke "htsjdk.samtools.SAMReadGroupRecord.getLibrary()" "#,
            r#"because the return value of "htsjdk.samtools.SAMRecord.getReadGroup()" is null"#
        );
        let group = rep
            .getReadGroup()
            .map_err(|e| record_error(ch, e))?
            .ok_or_else(|| {
                exception(
                    ch,
                    "java.lang.NullPointerException",
                    Some(MISSING_GROUP.into()),
                )
            })?;
        let library = group.getLibrary().map(str::to_owned);
        let m = self.metrics.entry(library.clone()).or_insert_with(|| {
            self.libraries.push(library);
            Metrics::default()
        });
        let mut subsets = Vec::new();
        for (mut subset, inferred) in graph.join(ch, caps, self.distance)? {
            for rec in subset.getRecords().map_err(|e| record_error(ch, e))? {
                let Some(umi) = rec
                    .getStringAttribute(self.tag.as_str())
                    .map_err(|e| record_error(ch, e.into()))?
                else {
                    continue;
                };
                if umi.contains('N') {
                    m.with_n += 1;
                    continue;
                }
                let len = umi.len() - umi.matches('-').count();
                // The first-read flag belongs to the iterator. The length
                // belongs to the library, including on a library change.
                if !self.seen {
                    m.length = len;
                    self.seen = true;
                } else if m.length != len {
                    return Err(picard_exception(
                        ch,
                        &JavaString::of("UMIs of differing lengths were found."),
                    ));
                }
                m.errors += StringUtil::hammingDistance(umi, &inferred)
                    .map_err(|e| exception(ch, "java.lang.IllegalArgumentException", Some(e)))?
                    as i64;
                m.add(umi, &inferred);
            }
            subsets.push(subset);
        }
        m.sets += 1;
        m.subsets += subsets.len() as i64;
        Ok(subsets)
    }

    pub fn close<T: Transport>(&mut self, ch: &mut Channel<T>, caps: &Caps) -> Result<(), Fault> {
        let keys = self
            .libraries
            .iter()
            .map(|s| {
                s.as_deref()
                    .map_or(Value::Null, |s| Value::Str(JavaString::of(s)))
            })
            .collect();
        for i in order(ch, caps, keys, false)? {
            let library = &self.libraries[i];
            self.rows
                .push(self.metrics[library].row(ch, caps, library.as_deref())?);
        }
        Ok(())
    }
}
