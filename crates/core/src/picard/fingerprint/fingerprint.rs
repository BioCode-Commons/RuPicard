//! Port of `picard/fingerprint/Fingerprint.java` (owner: U-FP).
#![allow(non_snake_case)]

use super::{haplotype_probabilities::Likelihood, snp::Snp};
use std::collections::BTreeMap;

// Fingerprint is a TreeMap. Block starts are unique since the map
// rejects duplicate loci. String.compareTo compares UTF-16 units.
pub(super) type BlockKey = (Vec<u16>, i32);
pub(super) type Fingerprint<'a> = BTreeMap<BlockKey, Call<'a>>;

#[derive(Clone, Copy)]
pub(super) struct Call<'a> {
    pub snp: &'a Snp,
    pub maf: f64,
    pub likelihood: Likelihood,
    pub counts: [i32; 2],
}

// The batch representation above predates the mutable Java-facing model.
// NativeFingerprint retains the original block and probability objects.
use super::{
    crosscheck_metric::DataType,
    fingerprint_id_details::{FingerprintIdDetails, Text},
    haplotype_probabilities::{HaplotypeProbabilities, SharedBlock, null_arg},
};
use crate::picard::nio::picard_hts_path::ResolvedPath;
use rupicard_jdk::java::{
    io::file::path_uri,
    lang::{
        j_str::JStr,
        throwable::{JResult, JavaException, JdkUnsupported},
    },
    util::tree_map::{Comparator, TreeMap},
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

#[derive(Debug)]
pub enum MergeError {
    Java(JavaException),
    Unsupported(JdkUnsupported),
}
impl From<JavaException> for MergeError {
    fn from(error: JavaException) -> Self {
        Self::Java(error)
    }
}
impl From<JdkUnsupported> for MergeError {
    fn from(error: JdkUnsupported) -> Self {
        Self::Unsupported(error)
    }
}

#[derive(Clone)]
struct Key(SharedBlock);
impl Comparator<Key> for Key {
    fn compare(a: &Key, b: &Key) -> Ordering {
        a.0.borrow()
            .compareTo(Some(&b.0.borrow()))
            .expect("block validated before insertion")
            .cmp(&0)
    }
}
// HaplotypeBlock has a value hash and a Java comparator. Unlike arbitrary
// Object keys it can be ordered in a tree bin without an identity hash.
// Adapt the existing JDK StringValueMap tree insertion and split logic
// (third_party/JDK/src/java/util/hash_map.rs) to these comparable keys.
// The input is already deduplicated by the two source TreeMaps.
fn block_order(keys: &[Key]) -> JResult<Vec<usize>> {
    let hashes: Vec<_> = keys
        .iter()
        .map(|key| key.0.borrow().hashCode().map(spread))
        .collect::<JResult<_>>()?;
    Ok(ordered_slots(
        &hashes,
        (0..keys.len()).map(Some),
        false,
        |i, j| Key::compare(&keys[i], &keys[j]),
    ))
}

pub(super) fn spread(h: i32) -> i32 {
    let h = h as u32;
    (h ^ (h >> 16)) as i32
}

// Replay only the insertion order of distinct keys. None is a repeated
// lookup: computeIfAbsent can still resize the table on that call.
// groupingBy prepends nodes and tests the load *before* lookup. HashSet
// and toMap append them and test the load after a successful insertion.
pub(super) fn ordered_slots(
    hashes: &[i32],
    events: impl IntoIterator<Item = Option<usize>>,
    compute: bool,
    tie: impl Fn(usize, usize) -> Ordering,
) -> Vec<usize> {
    let compare = |i: usize, j: usize| hashes[i].cmp(&hashes[j]).then_with(|| tie(i, j));
    let mut bins = Vec::new();
    bins.resize_with(16, BlockBin::default);
    let mut size = 0;
    for event in events {
        if compute && size > bins.len() / 4 * 3 {
            grow_bins(&mut bins, hashes, &compare);
        }
        let Some(i) = event else { continue };
        debug_assert_eq!(i, size);
        let n = bins.len();
        let bin = &mut bins[hashes[i] as usize & (n - 1)];
        if bin.tree.is_some() {
            bin.add_to_tree(i, &compare);
        } else {
            if compute {
                bin.order.insert(0, i);
            } else {
                bin.order.push(i);
            }
            if bin.order.len() >= (if compute { 8 } else { 9 }) {
                if n < 64 {
                    grow_bins(&mut bins, hashes, &compare);
                } else {
                    bin.build_tree(&compare);
                }
            }
        }
        size += 1;
        if !compute && size > bins.len() / 4 * 3 {
            grow_bins(&mut bins, hashes, &compare);
        }
    }
    debug_assert_eq!(size, hashes.len());
    bins.into_iter().flat_map(|bin| bin.order).collect()
}

fn grow_bins(
    bins: &mut Vec<BlockBin>,
    hashes: &[i32],
    compare: &impl Fn(usize, usize) -> Ordering,
) {
    let n = bins.len();
    if n >= 1 << 30 {
        return;
    }
    let mut next = Vec::new();
    next.resize_with(2 * n, BlockBin::default);
    for (j, bin) in bins.drain(..).enumerate() {
        let Some(&first) = bin.order.first() else {
            continue;
        };
        let side = |k: usize| n & hashes[k] as usize;
        let bit = side(first);
        if bin.order.iter().all(|&k| side(k) == bit) {
            next[j + bit] = bin;
            continue;
        }
        for k in bin.order {
            next[j + side(k)].order.push(k);
        }
        if bin.tree.is_some() {
            for k in [j, j + n] {
                if next[k].order.len() > 6 {
                    next[k].build_tree(compare);
                }
            }
        }
    }
    *bins = next;
}

#[derive(Default)]
struct BlockBin {
    order: Vec<usize>,
    tree: Option<Box<BlockTree>>,
}

impl BlockBin {
    fn promote_root(&mut self) {
        if let Some(tree) = &self.tree {
            let root = tree.links[tree.root].node;
            if let Some(at) = self.order.iter().position(|&n| n == root) {
                self.order[..=at].rotate_right(1);
            }
        }
    }

    fn build_tree(&mut self, compare: &impl Fn(usize, usize) -> std::cmp::Ordering) {
        let mut tree = BlockTree {
            root: 0,
            links: vec![BlockLink {
                node: self.order[0],
                parent: None,
                children: [None; 2],
                red: false,
            }],
        };
        for &node in &self.order[1..] {
            tree.insert(node, compare);
        }
        self.tree = Some(Box::new(tree));
        self.promote_root();
    }

    fn add_to_tree(&mut self, node: usize, compare: &impl Fn(usize, usize) -> std::cmp::Ordering) {
        if let Some(tree) = &mut self.tree {
            // In a tree bin a new key enters the iteration chain immediately
            // after its search parent, then the balanced root moves to front.
            let parent = tree.insert(node, compare);
            let at = self
                .order
                .iter()
                .position(|&n| n == parent)
                .map_or(self.order.len(), |i| i + 1);
            self.order.insert(at, node);
            self.promote_root();
        }
    }
}

// Branch indices are local to this bucket. Only BlockLink::node indexes the block slots.
struct BlockTree {
    root: usize,
    links: Vec<BlockLink>,
}

struct BlockLink {
    node: usize,
    parent: Option<usize>,
    children: [Option<usize>; 2],
    red: bool,
}

impl BlockTree {
    fn insert(
        &mut self,
        node: usize,
        compare: &impl Fn(usize, usize) -> std::cmp::Ordering,
    ) -> usize {
        let mut parent = self.root;
        loop {
            let side = usize::from(compare(node, self.links[parent].node).is_gt());
            if let Some(child) = self.links[parent].children[side] {
                parent = child;
            } else {
                let child = self.links.len();
                self.links.push(BlockLink {
                    node,
                    parent: Some(parent),
                    children: [None; 2],
                    red: true,
                });
                self.links[parent].children[side] = Some(child);
                self.rebalance(child);
                return self.links[parent].node;
            }
        }
    }

    /// Rotate so the child on the specified side takes its parent's place.
    fn raise(&mut self, parent: usize, child: usize, side: usize) {
        let inner = self.links[child].children[1 - side];
        self.links[parent].children[side] = inner;
        if let Some(i) = inner {
            self.links[i].parent = Some(parent);
        }
        let above = self.links[parent].parent;
        self.links[child].parent = above;
        if let Some(g) = above {
            let branch = usize::from(self.links[g].children[1] == Some(parent));
            self.links[g].children[branch] = Some(child);
        } else {
            self.root = child;
        }
        self.links[child].children[1 - side] = Some(parent);
        self.links[parent].parent = Some(child);
    }

    fn rebalance(&mut self, mut child: usize) {
        while let Some(parent) = self.links[child].parent
            && self.links[parent].red
        {
            let Some(grand) = self.links[parent].parent else {
                break;
            };
            let side = usize::from(self.links[grand].children[1] == Some(parent));
            if let Some(uncle) = self.links[grand].children[1 - side]
                && self.links[uncle].red
            {
                self.links[parent].red = false;
                self.links[uncle].red = false;
                self.links[grand].red = true;
                child = grand;
                continue;
            }
            let middle = if self.links[parent].children[side] == Some(child) {
                parent
            } else {
                self.raise(parent, child, 1 - side);
                child
            };
            self.links[middle].red = false;
            self.links[grand].red = true;
            self.raise(grand, middle, side);
            break;
        }
        self.links[self.root].red = false;
    }
}

pub struct NativeFingerprint {
    sample: Option<Text>,
    source: Option<Rc<ResolvedPath>>,
    info: Option<Text>,
    calls: RefCell<TreeMap<Key, SharedProbabilities, Key>>,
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
            calls: RefCell::new(TreeMap::new()),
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
                ResolvedPath::Local(path) => path_uri(path).map_err(|e| JavaException {
                    class: "java.io.IOException",
                    message: Some(e.to_string().into()),
                })?,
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
        let h=h.ok_or_else(||null_arg(r#"Cannot invoke "picard.fingerprint.HaplotypeProbabilities.getHaplotype()" because "h" is null"#))?;
        let block = h.getHaplotype().ok_or_else(|| {
            null_arg(
                r#"Cannot invoke "java.lang.Comparable.compareTo(Object)" because "k1" is null"#,
            )
        })?;
        // TreeMap validates even its first key by comparing it to itself.
        block.borrow().compareTo(Some(&block.borrow()))?;
        self.calls.borrow_mut().put(Key(block), h);
        Ok(())
    }
    pub fn entries(&self) -> Vec<(SharedBlock, SharedProbabilities)> {
        self.calls
            .borrow()
            .entrySet()
            .map(|(key, p)| (key.0.clone(), p.clone()))
            .collect()
    }
    pub fn merge(&self, other: Option<&Self>) -> Result<&Self, MergeError> {
        let mut haps: Vec<_> = self.calls.borrow().keySet().cloned().collect();
        let other=other.ok_or_else(||null_arg(r#"Cannot invoke "picard.fingerprint.Fingerprint.keySet()" because "other" is null"#))?;
        {
            let existing = self.calls.borrow();
            haps.extend(
                other
                    .calls
                    .borrow()
                    .keySet()
                    .filter(|k| !existing.containsKey(k))
                    .cloned(),
            );
        }
        for i in block_order(&haps)? {
            let key = &haps[i];
            let current = self.calls.borrow().get(key).cloned();
            let rhs = other.calls.borrow().get(key).cloned();
            match (current, rhs) {
                (None, Some(p)) => {
                    self.calls
                        .borrow_mut()
                        .put(key.clone(), Rc::from(p.deepCopy()?));
                }
                (Some(p), Some(q)) => {
                    p.merge(Some(q.as_ref()))?;
                }
                _ => {}
            }
        }
        Ok(self)
    }

    pub fn getFingerprintIdDetailsStringFunction(
        by: Option<DataType>,
    ) -> JResult<Box<GroupBy<'static>>> {
        let by=by.ok_or_else(||null_arg(r#"Cannot invoke "picard.fingerprint.CrosscheckMetric$DataType.ordinal()" because "CROSSCHECK_BY" is null"#))?;
        Ok(Box::new(move |detail| {
            let detail = detail.ok_or_else(|| {
                null_arg(match by {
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
    pub fn mergeFingerprintsBy(
        fingerprints: Option<&[FingerprintEntry]>,
        by: Option<&GroupBy<'_>>,
    ) -> Result<Vec<FingerprintEntry>, MergeError> {
        let entries = fingerprints.ok_or_else(|| {
            null_arg(r#"Cannot invoke "java.util.Map.entrySet()" because "fingerprints" is null"#)
        })?;
        let apply = |key: &FingerprintIdDetails| {
            let function=by.ok_or_else(||null_arg(r#"Cannot invoke "java.util.function.Function.apply(Object)" because "by" is null"#))?;
            function(Some(key))
        };
        // Standard collections are used only for lookup, never for traversal.
        let mut lookup = HashMap::new();
        let mut groups: Vec<(Text, Vec<&FingerprintEntry>)> = Vec::new();
        let mut events = Vec::with_capacity(entries.len());
        for entry in entries {
            let group = apply(&entry.0.borrow())?
                .ok_or_else(|| null_arg("element cannot be mapped to a null key"))?;
            let i = *lookup.entry(group.clone()).or_insert_with(|| {
                let i = groups.len();
                groups.push((group, Vec::new()));
                i
            });
            events.push(groups[i].1.is_empty().then_some(i));
            groups[i].1.push(entry);
        }
        let hashes: Vec<_> = groups.iter().map(|(k, _)| spread(k.hashCode())).collect();
        let order = ordered_slots(&hashes, events, true, |i, j| groups[i].0.cmp(&groups[j].0));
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
            for (_, fp) in list {
                let key: Vec<_> = fp
                    .calls
                    .borrow()
                    .values()
                    .map(|p| Rc::as_ptr(p).cast::<()>())
                    .collect();
                if seen.insert(key) {
                    distinct.push(fp);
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
            let hash = spread(key.hashCode());
            if !ids.insert(key) {
                return Err(JavaException {
                    class: "java.lang.IllegalStateException",
                    message: Some("Duplicate key".into()),
                }
                .into());
            }
            output_hashes.push(hash);
            output.push((id, fp));
        }
        // FingerprintIdDetails is not Comparable. Equal-hash tree entries
        // use encounter indices as a stable tie-break, never JVM identities.
        let positions = ordered_slots(
            &output_hashes,
            (0..output.len()).map(Some),
            false,
            |i, j| i.cmp(&j),
        );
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

    #[test]
    fn dense_blocks_treeify_and_split_without_losing_keys() {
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
    fn repeated_compute_can_split_a_bin() {
        let hashes = [16, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12];
        let events = (0..hashes.len()).map(Some);
        let tie = |i: usize, j: usize| i.cmp(&j);
        assert_eq!(ordered_slots(&hashes, events.clone(), true, tie)[0], 0);
        let after = ordered_slots(&hashes, events.chain([None]), true, tie);
        assert_eq!(after[0], 1);
        assert_eq!(after[12], 0);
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
