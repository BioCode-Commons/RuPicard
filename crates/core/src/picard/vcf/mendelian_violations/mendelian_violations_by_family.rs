//! Port of picard/vcf/MendelianViolations/MendelianViolationsByFamily.java (owner T28).

use ruhtsjdk::htsjdk::{samtools::util::ListMap, variant::variantcontext::VariantContext};

/// DefaultingMap with a new, retained list for every absent family, including
/// a null key. ListMap can move between workers without a boxed factory.
#[derive(Clone, Debug, Default)]
pub struct MendelianViolationsByFamily {
    entries: ListMap<Option<String>, VariantContext>,
}

impl MendelianViolationsByFamily {
    pub fn new() -> Self {
        Self {
            entries: ListMap::new(),
        }
    }

    pub fn get(&mut self, family: &str) -> &mut Vec<VariantContext> {
        self.get_nullable(&Some(family.to_owned()))
    }

    pub(super) fn get_nullable(&mut self, key: &Option<String>) -> &mut Vec<VariantContext> {
        if !self.entries.containsKey(key) {
            self.entries.put(key.clone(), Vec::new());
        }
        self.entries.get_mut(key).expect("inserted family")
    }

    pub(super) fn append(&mut self, mut other: Self) {
        let keys: Vec<_> = other.entries.keySet().into_iter().cloned().collect();
        for key in keys {
            let mut records = other.entries.remove(&key).expect("existing family");
            self.get_nullable(&key).append(&mut records);
        }
    }
}
