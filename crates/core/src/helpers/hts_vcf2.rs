//! Optional sequence dictionaries used by standalone feature commands, and variants sorted by place.
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary, variant::utils::SAMSequenceDictionaryExtractor,
};
use rupicard_jdk::java::util::comparator_tree::ComparatorTree;

pub(crate) fn dictionary(path: Option<&str>) -> std::io::Result<Option<SAMSequenceDictionary>> {
    path.map(SAMSequenceDictionaryExtractor::extractDictionary)
        .transpose()
        .map(Option::flatten)
}

/// A `TreeSet<VariantContext>` whose comparator subtracts the contig indices and then the starts.
/// Starts below zero, which a damaged file can have, make these differences wrap. Then the
/// comparisons contradict each other, and the order depends on the steps of the tree.
pub(crate) struct VariantTree<V>(ComparatorTree<(i32, i32, V)>);

impl<V> VariantTree<V> {
    pub(crate) fn new() -> Self {
        Self(ComparatorTree::new())
    }
    /// False, and the set unchanged, if it has a variant at this place.
    pub(crate) fn add(&mut self, contig: i32, start: i32, variant: V) -> bool {
        self.0.insert((contig, start, variant), |a, b| {
            match a.0.wrapping_sub(b.0) {
                0 => a.1.wrapping_sub(b.1),
                contigs => contigs,
            }
        })
    }
}

impl<V> Iterator for VariantTree<V> {
    type Item = V;
    /// Takes the first variant out of the set.
    fn next(&mut self) -> Option<V> {
        self.0.poll_first().map(|(_, _, variant)| variant)
    }
}
