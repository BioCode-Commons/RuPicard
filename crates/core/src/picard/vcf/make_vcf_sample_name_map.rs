//! Port of `picard/vcf/MakeVcfSampleNameMap.java` (owner: T05).

use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::util::IOUtil,
    tribble::{AbstractFeatureReader, FeatureReader, TribbleException},
    variant::{
        variantcontext::VariantContext,
        vcf::{VCFCodec, VCFHeader},
    },
};
use rupicard_jdk::java::{lang::object::JavaHash, util::hash_map::HashMap as JavaMap};
use std::{
    collections::HashMap,
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

type Reader = Box<dyn FeatureReader<Record = VariantContext, Header = Arc<VCFHeader>>>;

#[derive(Default)]
pub struct MakeVcfSampleNameMap;

#[allow(non_snake_case)]
impl MakeVcfSampleNameMap {
    pub fn doWork(inputs: Vec<&str>, output: &str) -> NativeResult<i32> {
        check_files(&[], Some(output))?;
        let count = inputs.len();
        let mut paths = Vec::with_capacity(count);
        let mut path_to_name = HashMap::with_capacity(count);
        let mut name_to_path = HashMap::with_capacity(count);
        for original in inputs {
            let path = Self::getVariantPath(original)?;
            let header = Self::getHeaderFromPath(&path)?;
            let n = header.getNGenotypeSamples();
            if n != 1 {
                return Err(format!(
                    "picard.PicardException: Input: {original} was expected to contain a single sample but actually contained {n} samples."
                ).into());
            }
            if Path::new(output).exists() {
                check_files(&[path.to_str().ok_or("Non-UTF8 file name")?], Some(output))?;
            }
            let sample = &header.getGenotypeSamples()[0];
            // Keep the caller's spelling, including a file URI. Repeated puts
            // update the value at the first occurrence's traversal position.
            if path_to_name.insert(original, sample.clone()).is_none() {
                paths.push(original);
            }
            if let Some(previous) = name_to_path.insert(sample.clone(), original) {
                eprintln!(
                    "Duplicate sample: {sample}. Sample was found in both {previous} and in {original}"
                );
            }
        }
        let order = path_order(paths, count)?;
        // Files.write emits plain UTF-8 lines even if OUTPUT ends with .gz.
        let write = || -> io::Result<()> {
            let mut output = BufWriter::new(File::create(output)?);
            for path in order {
                writeln!(output, "{path}\t{}", path_to_name[path])?;
            }
            output.flush()
        };
        write().map_err(|e| format!("picard.PicardException: Error while writing output: {e}"))?;
        Ok(0)
    }

    fn getVariantPath(raw: &str) -> NativeResult<PathBuf> {
        match IOUtil::getPath(raw) {
            Err(e) if e.className() == "java.io.IOException" => Err(format!(
                "picard.PicardException: Error while converting input {raw} to Path: {e}"
            )
            .into()),
            other => Ok(other?),
        }
    }

    fn getHeaderFromPath(path: &Path) -> NativeResult<Arc<VCFHeader>> {
        let mut reader = Self::getReaderFromPath(path)?;
        let header = reader.getHeader().cloned();
        let closed = reader.close();
        let Some(header) = header else {
            return Err(format!(
                "picard.PicardException: Null header found in {}.",
                uri(path)?
            )
            .into());
        };
        if let Err(e) = closed {
            return Err(format!(
                "picard.PicardException: Error while reading VCF header from {}: {e}",
                uri(path)?
            )
            .into());
        }
        Ok(header)
    }

    fn getReaderFromPath(path: &Path) -> NativeResult<Reader> {
        // Picard always uses the text codec here, even for a .bcf suffix.
        // No record iterator is opened for this header-only operation.
        let uri = uri(path)?;
        match AbstractFeatureReader::getFeatureReaderWithOptions(&uri, None, VCFCodec::new(), false)
        {
            Ok(reader) => {
                super::vcf_format_converter::check_compressed_header(path)?;
                Ok(reader)
            }
            Err(e)
                if e.get_ref()
                    .is_some_and(|cause| cause.is::<TribbleException>()) =>
            {
                Err(
                    format!("picard.PicardException: Failed to create reader from {uri}: {e}")
                        .into(),
                )
            }
            Err(e) => Err(format!(
                "picard.PicardException: Error while reading VCF header from {uri}: {e}"
            )
            .into()),
        }
    }
}

fn uri(path: &Path) -> NativeResult<String> {
    let absolute = std::env::current_dir()?.join(path);
    Ok(
        HtsPath::new(absolute.to_str().ok_or("Non-UTF8 file name")?)?
            .getURI()
            .to_owned(),
    )
}

fn spread(key: &str) -> i32 {
    let hash = key.java_hash() as u32;
    (hash ^ (hash >> 16)) as i32
}

fn path_order(paths: Vec<&str>, count: usize) -> NativeResult<Vec<&str>> {
    let initial = i32::try_from(count)?;
    let capacity = count.next_power_of_two().min(1 << 30);
    // A bin in a table of at least 64 slots can become a tree on its ninth
    // distinct key. Growth splits bins and never merges them. Detect that
    // possibility before inserting into the list-only JDK map.
    let mask = capacity.max(64) - 1;
    let mut sizes = vec![0u8; mask + 1];
    for &path in &paths {
        let size = &mut sizes[spread(path) as usize & mask];
        *size += 1;
        if *size == 9 {
            return Ok(tree_order(paths, capacity));
        }
    }
    let mut map = JavaMap::withCapacity(initial).map_err(|e| e.message())?;
    for path in paths {
        map.put(path, ())?;
    }
    Ok(map.keySet()?.copied().collect())
}

// Java HashMap traverses a tree bin in linked order. New nodes follow
// their insertion parent, then the balanced root moves to the front.
// String keys use signed spread hashes and UTF-16 comparison for ties.
const NIL: usize = usize::MAX;
struct Node<'a> {
    key: &'a str,
    hash: i32,
    parent: usize,
    child: [usize; 2],
    red: bool,
}

#[derive(Default)]
struct Bin {
    ids: Vec<usize>,
    tree: bool,
}

impl Bin {
    fn promote(&mut self, root: usize) {
        let pos = self
            .ids
            .iter()
            .position(|&id| id == root)
            .expect("bin root");
        self.ids[..=pos].rotate_right(1);
    }

    fn treeify(&mut self, nodes: &mut [Node<'_>]) {
        let mut root = NIL;
        for &id in &self.ids {
            attach(nodes, &mut root, id);
        }
        self.promote(root);
        self.tree = true;
    }

    fn add(&mut self, nodes: &mut [Node<'_>], id: usize) {
        if self.tree {
            let mut root = self.ids[0];
            let parent = attach(nodes, &mut root, id);
            let pos = self
                .ids
                .iter()
                .position(|&n| n == parent)
                .expect("bin parent");
            self.ids.insert(pos + 1, id);
            self.promote(root);
        } else {
            self.ids.push(id);
        }
    }
}

fn rotate(nodes: &mut [Node<'_>], root: &mut usize, old: usize, side: usize) {
    let top = nodes[old].child[side];
    let parent = nodes[old].parent;
    let middle = nodes[top].child[1 - side];
    nodes[old].child[side] = middle;
    if middle != NIL {
        nodes[middle].parent = old;
    }
    nodes[top].parent = parent;
    if parent == NIL {
        *root = top;
    } else {
        let branch = usize::from(nodes[parent].child[1] == old);
        nodes[parent].child[branch] = top;
    }
    nodes[top].child[1 - side] = old;
    nodes[old].parent = top;
}

fn attach(nodes: &mut [Node<'_>], root: &mut usize, id: usize) -> usize {
    let mut cursor = *root;
    let mut parent = NIL;
    let mut side = 0;
    while cursor != NIL {
        parent = cursor;
        let key = &nodes[id];
        let other = &nodes[parent];
        side = usize::from(
            key.hash
                .cmp(&other.hash)
                .then_with(|| key.key.encode_utf16().cmp(other.key.encode_utf16()))
                .is_gt(),
        );
        cursor = other.child[side];
    }
    nodes[id].child = [NIL; 2];
    nodes[id].parent = parent;
    nodes[id].red = true;
    if parent == NIL {
        *root = id;
    } else {
        nodes[parent].child[side] = id;
    }
    let mut x = id;
    while x != *root && nodes[nodes[x].parent].red {
        let p = nodes[x].parent;
        let g = nodes[p].parent;
        let d = usize::from(nodes[g].child[1] == p);
        let uncle = nodes[g].child[1 - d];
        if uncle != NIL && nodes[uncle].red {
            nodes[p].red = false;
            nodes[uncle].red = false;
            nodes[g].red = true;
            x = g;
        } else {
            let pivot = if nodes[p].child[d] == x {
                p
            } else {
                rotate(nodes, root, p, 1 - d);
                x
            };
            nodes[pivot].red = false;
            nodes[g].red = true;
            rotate(nodes, root, g, d);
            break;
        }
    }
    nodes[*root].red = false;
    parent
}

fn tree_order(paths: Vec<&str>, capacity: usize) -> Vec<&str> {
    let mut nodes: Vec<_> = paths
        .into_iter()
        .map(|key| Node {
            key,
            hash: spread(key),
            parent: NIL,
            child: [NIL; 2],
            red: false,
        })
        .collect();
    let mut bins: Vec<_> = (0..capacity).map(|_| Bin::default()).collect();
    for id in 0..nodes.len() {
        let n = bins.len();
        let bin = &mut bins[nodes[id].hash as usize & (n - 1)];
        bin.add(&mut nodes, id);
        let collision = !bin.tree && bin.ids.len() > 8;
        if collision && n >= 64 {
            bin.treeify(&mut nodes);
        }
        if (collision && n < 64) || (id + 1 > n * 3 / 4 && n < 1 << 30) {
            bins.resize_with(2 * n, Bin::default);
            for i in 0..n {
                let old = std::mem::take(&mut bins[i]);
                for id in old.ids {
                    let b = nodes[id].hash as usize & (2 * n - 1);
                    bins[b].ids.push(id);
                }
                if old.tree {
                    let split = !bins[i].ids.is_empty() && !bins[i + n].ids.is_empty();
                    for b in [i, i + n] {
                        if bins[b].ids.len() > 6 {
                            if split {
                                bins[b].treeify(&mut nodes);
                            } else {
                                bins[b].tree = true;
                            }
                        }
                    }
                }
            }
        }
    }
    bins.into_iter()
        .flat_map(|b| b.ids)
        .map(|id| nodes[id].key)
        .collect()
}
