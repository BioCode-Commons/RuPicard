//! Port of `picard/fingerprint/Fingerprint.java` (owner: U-FP).
#![allow(non_snake_case)]

// NativeFingerprint retains the original block and probability objects.
use super::{
    crosscheck_metric::DataType,
    fingerprint_id_details::{FingerprintIdDetails, Text},
    haplotype_probabilities::{HaplotypeProbabilities, SharedBlock},
};
use crate::helpers::{
    exceptions::{self, null},
    hts_fingerprint::path_uri,
};
use crate::picard::{
    nio::picard_hts_path::ResolvedPath,
    util::graph_utils::{groups_order, objects_order},
};
use rupicard_jdk::java::{
    lang::{j_str::JStr, throwable::JResult},
    util::{
        comparator_tree::ComparatorTree,
        hash_map::JavaKey,
        hash_set::JavaHashSet,
        tree_map::{Comparator, TreeMap},
    },
};
use std::{
    cell::RefCell,
    cmp::Ordering,
    collections::{BTreeSet, HashMap, HashSet},
    rc::Rc,
    sync::Arc,
};

pub type SharedProbabilities = Rc<dyn HaplotypeProbabilities>;
pub type FingerprintEntry = (Rc<RefCell<FingerprintIdDetails>>, Rc<NativeFingerprint>);
pub type GroupBy<'a> = dyn Fn(Option<&FingerprintIdDetails>) -> JResult<Option<Text>> + 'a;

/// An entry of the `TreeMap` that `Fingerprint` extends. A later `put` replaces only the value.
struct Call {
    block: SharedBlock,
    value: RefCell<Option<SharedProbabilities>>,
    /// The number of entries that were there before this one.
    before: usize,
}
/// The value of `Calls::Sorted`, as in `Call`.
struct Added {
    value: SharedProbabilities,
    before: usize,
}
/// An entry with the number of those that were there before it.
pub(super) type Numbered = (usize, SharedBlock, SharedProbabilities);
struct Key(SharedBlock);
impl Comparator<Key> for Key {
    fn compare(a: &Key, b: &Key) -> Ordering {
        compare_blocks(&a.0, &b.0).cmp(&0)
    }
}
// Equivalence: EQP-FINGERPRINT-ORDER
/// The entries of a fingerprint.
enum Calls {
    /// While no position is negative. Their differences do not wrap, so the order is a total one, and
    /// Java's tree has the entries of any sorted map.
    Sorted(TreeMap<Key, Added, Key>),
    /// With other blocks the order can contradict itself. Then the steps of Java's tree count.
    Tree(ComparatorTree<Call>),
}
impl Calls {
    fn len(&self) -> usize {
        match self {
            Self::Sorted(map) => map.size(),
            Self::Tree(tree) => tree.len(),
        }
    }
    /// All entries in the order of the map.
    fn list(&self) -> Vec<Numbered> {
        let shared = |before, block: &SharedBlock, value: &SharedProbabilities| {
            (before, block.clone(), value.clone())
        };
        match self {
            Self::Sorted(map) => {
                let entries = map.entrySet();
                entries
                    .map(|(k, v)| shared(v.before, &k.0, &v.value))
                    .collect()
            }
            Self::Tree(tree) => {
                let entry = |call: &Call| {
                    let value = call.value.borrow();
                    Some(shared(call.before, &call.block, value.as_ref()?))
                };
                tree.iter().filter_map(entry).collect()
            }
        }
    }
    // Equivalence: EQP-FINGERPRINT-ORDER
    /// The map with these entries.
    fn of(list: Vec<Numbered>) -> Self {
        if list.iter().any(|entry| entry.1.borrow().is_below_zero()) {
            return Self::Tree(java_tree(list));
        }
        let mut map = TreeMap::new();
        for (before, block, value) in list {
            map.put(Key(block), Added { value, before });
        }
        Self::Sorted(map)
    }
    fn tree(&mut self) -> &mut ComparatorTree<Call> {
        if let Self::Sorted(_) = self {
            *self = Self::Tree(java_tree(self.list()));
        }
        match self {
            Self::Tree(tree) => tree,
            Self::Sorted(_) => unreachable!("it has just been replaced"),
        }
    }
}
// Equivalence: EQP-FINGERPRINT-ORDER
/// Java's tree. It takes the entries in the order in which they were added.
fn java_tree(mut list: Vec<Numbered>) -> ComparatorTree<Call> {
    list.sort_by_key(|entry| entry.0);
    let mut tree = ComparatorTree::new();
    for (before, block, value) in list {
        let value = RefCell::new(Some(value));
        let call = Call {
            block,
            value,
            before,
        };
        tree.insert(call, compare_calls);
    }
    tree
}
fn compare_blocks(a: &SharedBlock, b: &SharedBlock) -> i32 {
    a.borrow()
        .compareTo(Some(&b.borrow()))
        .expect("block validated before insertion")
}
/// Starts are subtracted. If two of them lie 2^31 or more apart, the order contradicts itself, and
/// what `get` finds depends on the steps of the tree.
fn compare_calls(a: &Call, b: &Call) -> i32 {
    compare_blocks(&a.block, &b.block)
}
/// An element of the `HashSet<HaplotypeBlock>` of `merge`. In a crowded bucket the set looks for an
/// equal element by the order too. If the order contradicts itself, the set can hold a block twice.
struct Merged {
    block: SharedBlock,
    hash: i32,
}
impl Merged {
    fn new(block: &SharedBlock) -> Self {
        let block = block.clone();
        let hash = block.borrow().hashCode();
        let hash = hash.expect("block validated before insertion");
        Self { block, hash }
    }
}
impl JavaKey for Merged {
    fn hash_code(&self) -> i32 {
        self.hash
    }
    fn equals(&self, other: &Self) -> bool {
        compare_blocks(&self.block, &other.block) == 0
    }
    fn compare_to(&self, other: &Self) -> Option<Ordering> {
        Some(compare_blocks(&self.block, &other.block).cmp(&0))
    }
}

/// The value in this fingerprint, the one in the other, and their haplotype.
type Pair = (
    Option<SharedProbabilities>,
    Option<SharedProbabilities>,
    SharedBlock,
);

pub struct NativeFingerprint {
    sample: Option<Text>,
    source: Option<Rc<ResolvedPath>>,
    info: Option<Text>,
    calls: RefCell<Calls>,
}

fn printed(value: &Option<Text>) -> JStr {
    value.as_deref().cloned().unwrap_or_else(|| "null".into())
}

impl NativeFingerprint {
    pub fn new(sample: Option<Text>, source: Option<Rc<ResolvedPath>>, info: Option<Text>) -> Self {
        Self {
            sample,
            source,
            info,
            calls: RefCell::new(Calls::Sorted(TreeMap::new())),
        }
    }
    pub fn getSample(&self) -> Option<Text> {
        self.sample.clone()
    }
    pub fn getSource(&self) -> Option<Rc<ResolvedPath>> {
        self.source.clone()
    }
    pub fn getInfo(&self) -> Option<Text> {
        self.info.clone()
    }
    pub fn getPrintableId(&self) -> JResult<JStr> {
        let mut id = printed(&self.getSample());
        id.push_str("@");
        if let Some(p) = self.source.as_deref() {
            let uri = match p {
                ResolvedPath::Local(path) => path_uri(path)
                    .map_err(|e| exceptions::error("java.io.IOException", e.to_string()))?,
                ResolvedPath::Gcs { bucket, path } => rupicard_gcs_nio::path::uri(bucket, path),
            };
            id.push_str(&uri);
        }
        if let Some(info) = &self.info {
            id.push_str(":");
            id.push_jstr(info);
        }
        Ok(id)
    }
    pub fn add(&self, h: Option<SharedProbabilities>) -> JResult<()> {
        let h=h.ok_or_else(||null(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" because "h" is null"#))?;
        let block = h.getHaplotype().ok_or_else(|| {
            null(r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "k1" is null"#)
        })?;
        // TreeMap validates even its first key by comparing it to itself.
        block.borrow().compareTo(Some(&block.borrow()))?;
        self.put(block, h);
        Ok(())
    }
    /// The entry of a copy. Its block is another one than that of the model if the model has
    /// replaced that of an equal block.
    pub(super) fn put(&self, block: SharedBlock, model: SharedProbabilities) {
        let mut calls = self.calls.borrow_mut();
        let before = calls.len();
        if let Calls::Sorted(map) = &mut *calls
            && !block.borrow().is_below_zero()
        {
            let mut model = Some(model);
            let add = |_: &Key| model.take().map(|value| Added { value, before });
            let present = map.computeIfAbsent(Key(block), add);
            if let Some((present, model)) = present.zip(model) {
                present.value = model;
            }
            return;
        }
        let call = Call {
            block,
            value: RefCell::new(Some(model)),
            before,
        };
        let tree = calls.tree();
        match tree.get(&call, compare_calls) {
            Some(present) => present.value.swap(&call.value),
            None => _ = tree.insert(call, compare_calls),
        }
    }
    pub(super) fn lookup(&self, block: &SharedBlock) -> Option<SharedProbabilities> {
        let mut calls = self.calls.borrow_mut();
        let tree = match &mut *calls {
            Calls::Sorted(map) => {
                let found = map.get(&Key(block.clone()));
                return found.map(|added| added.value.clone());
            }
            Calls::Tree(tree) => tree,
        };
        let key = Call {
            block: block.clone(),
            value: RefCell::new(None),
            before: 0,
        };
        tree.get(&key, compare_calls)?.value.borrow().clone()
    }
    // Equivalence: EQP-FINGERPRINT-PAIRS
    pub(super) fn len(&self) -> usize {
        self.calls.borrow().len()
    }
    pub(super) fn is_empty(&self) -> bool {
        self.calls.borrow().len() == 0
    }
    pub fn entries(&self) -> Vec<(SharedBlock, SharedProbabilities)> {
        let list = self.calls.borrow().list();
        list.into_iter().map(|(_, block, p)| (block, p)).collect()
    }
    pub(super) fn numbered(&self) -> Vec<Numbered> {
        self.calls.borrow().list()
    }
    /// The entries of `numbered`, which make the same tree again.
    pub(super) fn set_numbered(&self, list: Vec<Numbered>) {
        self.calls.replace(Calls::of(list));
    }
    // Equivalence: EQP-FINGERPRINT-ORDER
    /// The haplotypes of `merge` in the order of its set, each with its value in both fingerprints.
    /// `None` if a fingerprint has Java's tree.
    fn sorted_pairs(&self, other: &Self) -> Option<Vec<Pair>> {
        let (own, others) = (self.calls.borrow(), other.calls.borrow());
        let (Calls::Sorted(own), Calls::Sorted(others)) = (&*own, &*others) else {
            return None;
        };
        let value = |added: &Added| added.value.clone();
        let mut pairs: Vec<_> = own
            .entrySet()
            .map(|(k, v)| (Some(value(v)), others.get(k).map(value), k.0.clone()))
            .collect();
        let new = others.entrySet().filter(|(k, _)| !own.containsKey(k));
        pairs.extend(new.map(|(k, v)| (None, Some(value(v)), k.0.clone())));
        let hash = |pair: &Pair| Merged::new(&pair.2).hash;
        let hashes: Vec<_> = pairs.iter().map(hash).collect();
        let order = objects_order(&hashes, |i, j| {
            compare_blocks(&pairs[i].2, &pairs[j].2).cmp(&0)
        });
        Some(order.into_iter().map(|i| pairs[i].clone()).collect())
    }
    pub fn merge(&self, other: Option<&Self>) -> JResult<&Self> {
        let other=other.ok_or_else(||null(r#"Cannot invoke "picard.fingerprint.Fingerprint.keySet()" because "other" is null"#))?;
        let steps: Box<dyn Iterator<Item = Pair>> = match self.sorted_pairs(other) {
            Some(pairs) => Box::new(pairs.into_iter()),
            None => {
                let mut haps = JavaHashSet::new();
                haps.add_all(self.entries().iter().map(|entry| Merged::new(&entry.0)));
                haps.add_all(other.entries().iter().map(|entry| Merged::new(&entry.0)));
                let blocks: Vec<_> = haps.iter().map(|merged| merged.block.clone()).collect();
                let values = |block| (self.lookup(&block), other.lookup(&block), block);
                Box::new(blocks.into_iter().map(values))
            }
        };
        for step in steps {
            match step {
                (None, Some(p), block) => self.put(block, Rc::from(p.deepCopy()?)),
                (Some(p), Some(q), _) => _ = p.merge(Some(q.as_ref()))?,
                (Some(_), None, _) => {}
                (None, None, _) => {
                    return Err(null(
                        r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.deepCopy()" because "otherProbabilities" is null"#,
                    ));
                }
            }
        }
        Ok(self)
    }

    pub fn getFingerprintIdDetailsStringFunction(
        by: Option<DataType>,
    ) -> JResult<Box<GroupBy<'static>>> {
        let by=by.ok_or_else(||null(r#"Cannot invoke "picard.fingerprint.CrosscheckMetric$DataType.ordinal()" because "CROSSCHECK_BY" is null"#))?;
        Ok(Box::new(move |detail| {
            let detail = detail.ok_or_else(|| {
                null(match by {
                    DataType::FILE => r#"Cannot read field "file" because "details" is null"#,
                    DataType::READGROUP => {
                        r#"Cannot read field "platformUnit" because "details" is null"#
                    }
                    _ => r#"Cannot read field "sample" because "details" is null"#,
                })
            })?;
            let pair = |a: &Option<Text>, b: &Option<Text>| {
                let mut name = printed(a);
                name.push_str("::");
                name.push_jstr(&printed(b));
                Some(Arc::new(name))
            };
            let key = match by {
                DataType::READGROUP => detail.platformUnit.clone(),
                DataType::LIBRARY => pair(&detail.sample, &detail.library),
                DataType::FILE => pair(&detail.file, &detail.sample),
                DataType::SAMPLE => detail.sample.clone(),
            };
            Ok(Some(key.unwrap_or_else(|| {
                Arc::new(detail.hashCode().to_string().into())
            })))
        }))
    }

    /// The slice represents the input map's entrySet in encounter order.
    /// The result contains the output map's entries, retaining key identity.
    // Equivalence: EQP-FINGERPRINT-PAIRS
    pub fn mergeFingerprintsBy(
        fingerprints: Option<&[FingerprintEntry]>,
        by: Option<&GroupBy<'_>>,
    ) -> JResult<Vec<FingerprintEntry>> {
        let entries = fingerprints.ok_or_else(|| {
            null(r#"Cannot invoke "java.util.Map.entrySet()" because "fingerprints" is null"#)
        })?;
        let apply = |key: &FingerprintIdDetails| {
            let function=by.ok_or_else(||null(r#"Cannot invoke "java.util.function.Function.apply(Object)" because "by" is null"#))?;
            function(Some(key))
        };
        // Standard collections are used only for lookup, never for traversal.
        let mut lookup = HashMap::new();
        let mut groups: Vec<(Text, Vec<&FingerprintEntry>)> = Vec::new();
        let mut events = Vec::with_capacity(entries.len());
        for entry in entries {
            let group = apply(&entry.0.borrow())?
                .ok_or_else(|| null("element cannot be mapped to a null key"))?;
            let i = *lookup.entry(group.clone()).or_insert_with(|| {
                let i = groups.len();
                groups.push((group, Vec::new()));
                i
            });
            events.push(groups[i].1.is_empty().then_some(i));
            groups[i].1.push(entry);
        }
        let hashes: Vec<_> = groups.iter().map(|(k, _)| k.hashCode()).collect();
        let order = groups_order(&hashes, events, |i, j| groups[i].0.cmp(&groups[j].0));
        let mut output = Vec::with_capacity(groups.len());
        let mut ids = HashSet::with_capacity(groups.len());
        let mut output_hashes = Vec::with_capacity(groups.len());
        for idx in order {
            let (group, list) = &groups[idx];
            let first = &list[0].0;
            let id = if list.len() == 1 {
                first.clone()
            } else {
                let mut id = FingerprintIdDetails::new();
                for (other, _) in list {
                    id.merge(Some(&other.borrow()))?;
                }
                Rc::new(RefCell::new(id))
            };
            id.borrow_mut().group = Some(group.clone());

            // Fingerprint inherits Map.equals. Probability objects have
            // identity equality. This also collapses all empty maps.
            // Keep encounter order for distinct members without inventing
            // JVM identity hashes. A different merge order can affect rounding.
            let mut seen = BTreeSet::new();
            let mut distinct = Vec::new();
            if let [(_, fp)] = list.as_slice() {
                distinct.push(fp);
            } else {
                for (_, fp) in list {
                    let entries = fp.entries();
                    let key: Vec<_> = entries
                        .iter()
                        .map(|(_, value)| Rc::as_ptr(value).cast::<()>())
                        .collect();
                    if seen.insert(key) {
                        distinct.push(fp);
                    }
                }
            }
            let fp = if distinct.len() == 1 {
                distinct[0].clone()
            } else {
                let original = first.borrow();
                let merged = Rc::new(Self::new(original.sample.clone(), None, apply(&original)?));
                drop(original);
                for fp in distinct {
                    merged.merge(Some(fp))?;
                }
                merged
            };
            let key = id.borrow().clone();
            let hash = key.hashCode();
            if !ids.insert(key) {
                return Err(exceptions::error(
                    "java.lang.IllegalStateException",
                    "Duplicate key",
                ));
            }
            output_hashes.push(hash);
            output.push((id, fp));
        }
        let positions = super::fingerprint_checker::id_order(&output_hashes);
        Ok(positions.into_iter().map(|i| output[i].clone()).collect())
    }
}

pub enum CrosscheckMode {
    CheckSameSample,
    CheckAllOthers,
}
pub struct CheckSameSample;
pub struct CheckAllOthers;
impl CrosscheckMode {
    pub fn getHelpDoc(&self) -> &'static str {
        match self {
            Self::CheckSameSample => CheckSameSample::getHelpDoc(),
            Self::CheckAllOthers => CheckAllOthers::getHelpDoc(),
        }
    }
}
impl CheckSameSample {
    pub fn getHelpDoc() -> &'static str {
        concat!(
            "In this mode, each sample in INPUT will only be checked against a single corresponding sample in SECOND_INPUT. ",
            "If a corresponding sample cannot be found, the program will proceed, but report the missing samples",
            " and return the value specified in EXIT_CODE_WHEN_MISMATCH. The corresponding samples are those that equal each other, after possible renaming ",
            "via INPUT_SAMPLE_MAP and SECOND_INPUT_SAMPLE_MAP. In this mode CROSSCHECK_BY must be SAMPLE."
        )
    }
}
impl CheckAllOthers {
    pub fn getHelpDoc() -> &'static str {
        "In this mode, each sample in INPUT will be checked against all the samples in SECOND_INPUT."
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::fingerprint::{
        haplotype_block::HaplotypeBlock,
        haplotype_probabilities_from_genotype::HaplotypeProbabilitiesFromGenotype as Genotype,
        snp::NativeSnp,
    };
    use rupicard_jdk::java::util::random::Random;

    fn fp() -> Rc<NativeFingerprint> {
        Rc::new(NativeFingerprint::new(None, None, None))
    }
    fn probability(pos: i32) -> SharedProbabilities {
        let snp = Rc::new(
            NativeSnp::new(
                Some(Rc::new("p".into())),
                Some(Rc::new("chr1".into())),
                pos,
                b'A',
                b'C',
                0.3,
                None,
            )
            .unwrap(),
        );
        let h = Rc::new(RefCell::new(HaplotypeBlock::new(0.3)));
        h.borrow_mut().addSnp(Some(snp.clone())).unwrap();
        Rc::new(Genotype::new(Some(snp), Some(h), 0.5, 0.25, 1.0))
    }
    fn id(unit: &str) -> Rc<RefCell<FingerprintIdDetails>> {
        let mut d = FingerprintIdDetails::from_platform_unit(Some(Arc::new(unit.into())), None);
        d.sample = Some(Arc::new("S".into()));
        Rc::new(RefCell::new(d))
    }

    #[test]
    fn insert_replace_merge_and_identity() {
        let a = fp();
        let b = fp();
        let p = probability(4);
        let q = probability(4);
        let r = probability(2);
        a.add(Some(p.clone())).unwrap();
        a.add(Some(q.clone())).unwrap();
        assert!(Rc::ptr_eq(&a.entries()[0].0, &p.getHaplotype().unwrap()));
        assert!(Rc::ptr_eq(&a.entries()[0].1, &q));
        b.add(Some(r.clone())).unwrap();
        assert!(std::ptr::eq(a.merge(Some(&b)).unwrap(), a.as_ref()));
        assert!(!Rc::ptr_eq(&a.entries()[0].1, &r));
        a.merge(Some(&a)).unwrap();
        assert_eq!(*r.getLikelihoods().unwrap().borrow(), [0.5, 0.25, 1.0]);
        assert_eq!(*q.getLikelihoods().unwrap().borrow(), [0.25, 0.0625, 1.0]);
        assert_eq!(a.getPrintableId().unwrap(), JStr::from("null@"));
    }

    /// CheckFingerprint of Picard 3.5.0 reports each of these four sites.
    #[test]
    fn contradictory_order_follows_the_tree() {
        const HALF: i32 = 1 << 30;
        let positions = [HALF, HALF - 2, -HALF, HALF - 1];
        let order = |fp: &NativeFingerprint| {
            let start = |p: &SharedProbabilities| {
                let snp = p.getRepresentativeSnp().unwrap();
                snp.unwrap().getPos()
            };
            let sorted: Vec<_> = fp.entries().iter().map(|(_, p)| start(p)).collect();
            let mut added = fp.numbered();
            added.sort_by_key(|entry| entry.0);
            let added: Vec<_> = added.iter().map(|(_, _, p)| start(p)).collect();
            (sorted, added)
        };
        let print = fp();
        for position in positions {
            print.add(Some(probability(position))).unwrap();
        }
        let sorted = vec![-HALF, HALF - 2, HALF - 1, HALF];
        assert_eq!(order(&print), (sorted, positions.to_vec()));
        for (block, _) in print.entries() {
            assert!(print.lookup(&block).is_some());
        }
        let again = fp();
        again.set_numbered(print.numbered());
        assert_eq!(order(&again), order(&print));
    }

    fn wide_block(chromosome: &str, start: i32, end: i32) -> SharedBlock {
        let mut block = HaplotypeBlock::new(0.3);
        for (name, at) in [("p", start), ("q", end)] {
            let name = Some(Rc::new(name.into()));
            let chromosome = Some(Rc::new(chromosome.into()));
            let snp = NativeSnp::new(name, chromosome, at, b'A', b'C', 0.3, None);
            block.addSnp(Some(Rc::new(snp.unwrap()))).unwrap();
        }
        Rc::new(RefCell::new(block))
    }

    /// Each step runs with fingerprints that have Java's tree from the beginning, and with others
    /// that take it only when they need it.
    #[test]
    fn a_sorted_map_and_the_tree_give_the_same() {
        let mut random = Random::new(11);
        let mut below = |n: i32| random.nextIntBounded(n).unwrap();
        let (mut sorted, mut changed, mut failed) = (0, 0, 0);
        for round in 0..600 {
            let blocks: Vec<_> = (0..80)
                .map(|i| {
                    // Many of them have one hash code, and some are equal.
                    let step = below(40);
                    let (start, end) = (5000 - step, 5000 + 31 * step);
                    let shift = match round % 3 {
                        0 => 0,
                        1 if i < 60 => 0,
                        1 => [0, -5000, i32::MIN + 1][below(3) as usize],
                        _ => [0, i32::MIN + 1, i32::MAX - 7000, -(1 << 30)][below(4) as usize],
                    };
                    let chromosome = ["chr1", "chr2"][usize::from(below(9) == 0)];
                    wide_block(chromosome, start + shift, end + shift)
                })
                .collect();
            let prints: [[_; 2]; 2] = std::array::from_fn(|_| [fp(), fp()]);
            for tree in &prints[1] {
                tree.calls.borrow_mut().tree();
            }
            let state = |fp: &NativeFingerprint| {
                let shown = |(number, block, p): Numbered| {
                    let own = p.getHaplotype().unwrap();
                    let values = p.getLikelihoods().unwrap().borrow().map(f64::to_bits);
                    (number, Rc::as_ptr(&block), Rc::as_ptr(&own), values)
                };
                fp.numbered().into_iter().map(shown).collect::<Vec<_>>()
            };
            for _ in 0..below(120) + 1 {
                let (block, sought) = (&blocks[below(80) as usize], &blocks[below(80) as usize]);
                let k = below(2) as usize;
                let value = 1.0 / f64::from(below(50) + 1);
                let step = below(40);
                if step == 1 {
                    let copy = prints[0][k].numbered();
                    prints[0][k].set_numbered(copy);
                }
                let results = prints.each_ref().map(|pair| {
                    if step == 0 {
                        let result = pair[k].merge(Some(&pair[1 - k]));
                        return result.err().map(|error| error.to_string());
                    }
                    let found = pair[k].lookup(sought).map(|p| p.getHaplotype());
                    let block = Some(block.clone());
                    let snp = block.as_ref().unwrap().borrow().getFirstSnp();
                    let p = Genotype::new(snp, block, 0.5, value, 1.0);
                    pair[k].add(Some(Rc::new(p))).unwrap();
                    found.map(|own| format!("{:?}", own.map(|own| Rc::as_ptr(&own))))
                });
                assert_eq!(results[0], results[1], "round {round}");
                failed += usize::from(step == 0 && results[0].is_some());
                for (one, other) in prints[0].iter().zip(&prints[1]) {
                    assert_eq!(state(one), state(other), "round {round}");
                }
            }
            for print in &prints[0] {
                match &*print.calls.borrow() {
                    Calls::Sorted(_) => sorted += 1,
                    Calls::Tree(_) => changed += 1,
                }
            }
            assert!(round % 3 != 0 || matches!(&*prints[0][0].calls.borrow(), Calls::Sorted(_)));
        }
        assert!(
            sorted > 400 && changed > 400 && failed > 20,
            "{sorted} {changed} {failed}"
        );
    }

    #[test]
    fn many_colliding_blocks_are_all_merged() {
        let a = fp();
        let b = fp();
        for pos in 1..=1024 {
            a.add(Some(probability(pos))).unwrap();
            b.add(Some(probability(pos + 512))).unwrap();
        }
        a.merge(Some(&b)).unwrap();
        let result = a.entries();
        assert_eq!(result.len(), 1536);
        for (i, (_, p)) in result.iter().enumerate() {
            let expected = if (512..1024).contains(&i) { 0.25 } else { 0.5 };
            assert_eq!(p.getLikelihoods().unwrap().borrow()[0], expected);
        }
    }
    #[test]
    fn groups_retain_singletons_and_collapse_equal_maps() {
        let key = id("U.1");
        let left = fp();
        let items = [(key.clone(), left.clone()), (id("U.2"), fp())];
        let readgroup =
            NativeFingerprint::getFingerprintIdDetailsStringFunction(Some(DataType::READGROUP))
                .unwrap();
        let result =
            NativeFingerprint::mergeFingerprintsBy(Some(&items), Some(&*readgroup)).unwrap();
        assert_eq!(result.len(), 2);
        assert!(
            result
                .iter()
                .any(|(k, v)| Rc::ptr_eq(k, &key) && Rc::ptr_eq(v, &left))
        );
        assert_eq!(key.borrow().group, key.borrow().platformUnit);
        let sample =
            NativeFingerprint::getFingerprintIdDetailsStringFunction(Some(DataType::SAMPLE))
                .unwrap();
        let result = NativeFingerprint::mergeFingerprintsBy(Some(&items), Some(&*sample)).unwrap();
        assert_eq!(result.len(), 1);
        assert!(Rc::ptr_eq(&result[0].1, &left));
        assert!(!Rc::ptr_eq(&result[0].0, &key));
        assert_eq!(result[0].0.borrow().runLane.as_deref(), Some(&i32::MIN));
    }

    #[test]
    fn dense_group_and_id_collisions_preserve_singletons() {
        let by = NativeFingerprint::getFingerprintIdDetailsStringFunction(Some(DataType::SAMPLE))
            .unwrap();
        for collide_names in [true, false] {
            let mut items = Vec::new();
            for i in 0..64u32 {
                let mut d = FingerprintIdDetails::new();
                let ch = |n| char::from_u32(n).unwrap().to_string();
                let (sample, file) = if collide_names {
                    (
                        (0..6)
                            .map(|bit| if i >> bit & 1 == 0 { "Aa" } else { "BB" })
                            .collect::<String>(),
                        ch(65 + i),
                    )
                } else {
                    (ch(65 + 31 * i), ch(90 - i))
                };
                d.sample = Some(Arc::new(sample.into()));
                d.file = Some(Arc::new(file.into()));
                items.push((Rc::new(RefCell::new(d)), fp()));
            }
            let hashes: HashSet<_> = items
                .iter()
                .map(|(id, _)| {
                    let d = id.borrow();
                    if collide_names {
                        d.sample.as_ref().unwrap().hashCode()
                    } else {
                        d.hashCode()
                    }
                })
                .collect();
            assert_eq!(hashes.len(), 1);
            let result = NativeFingerprint::mergeFingerprintsBy(Some(&items), Some(&*by)).unwrap();
            assert_eq!(result.len(), items.len());
            for (id, v) in &items {
                assert_eq!(id.borrow().group, id.borrow().sample);
                assert!(
                    result
                        .iter()
                        .any(|(k, w)| Rc::ptr_eq(k, id) && Rc::ptr_eq(w, v))
                );
            }
        }
    }

    #[test]
    fn grouping_null_fallback_and_invalid_arguments() {
        let blank = FingerprintIdDetails::new();
        for (mode, expected) in [
            (DataType::FILE, "null::null"),
            (DataType::READGROUP, "0"),
            (DataType::LIBRARY, "null::null"),
            (DataType::SAMPLE, "0"),
        ] {
            let by = NativeFingerprint::getFingerprintIdDetailsStringFunction(Some(mode)).unwrap();
            assert_eq!(
                by(Some(&blank)).unwrap().unwrap().as_ref(),
                &JStr::from(expected)
            );
            assert!(by(None).is_err());
        }
        assert!(
            NativeFingerprint::mergeFingerprintsBy(Some(&[]), None)
                .unwrap()
                .is_empty()
        );
        assert!(NativeFingerprint::mergeFingerprintsBy(None, None).is_err());
        assert!(fp().add(None).is_err());
        assert!(fp().merge(None).is_err());
    }
}
