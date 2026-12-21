//! Port of picard/vcf/AccumulateVariantCallingMetrics.java (owner T27).
use super::collect_variant_calling_metrics::{
    VariantCallingDetailMetrics as Detail, VariantCallingSummaryMetrics as Summary, write_metrics,
};
use crate::{
    helpers::hts_batch::read_native_beans, picard::cmdline::command_line_program::NativeResult,
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        metrics::{MetricBase, MetricsFile},
        util::{FormatType, FormatValue, IOUtil},
    },
};
use rupicard_jdk::java::lang::object::JavaHash;
use std::{collections::HashMap, io};

pub struct AccumulateVariantCallingMetrics<'a> {
    pub input: &'a [String],
    pub output: &'a str,
    pub headers: MetricsFile<i32>,
}

impl AccumulateVariantCallingMetrics<'_> {
    #[allow(non_snake_case)]
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let cwd = std::env::current_dir()?;
        let output = cwd.join(self.output);
        let output = absolute_prefix(&output)?;
        let detail_path = format!("{output}.{}", Detail::getFileExtension());
        let summary_path = format!("{output}.{}", Summary::getFileExtension());
        IOUtil::assertFileIsWritable(&detail_path)?;
        IOUtil::assertFileIsWritable(&summary_path)?;

        let mut samples = SampleMap::new();
        let mut summary = Summary::default();
        // PicardHtsPath.toPaths resolves the entire argument list before
        // opening the first pair. A bad later URI must fail here.
        let inputs = self
            .input
            .iter()
            .map(|raw| -> NativeResult<_> { Ok(cwd.join(HtsPath::new(raw)?.toPath()?)) })
            .collect::<NativeResult<Vec<_>>>()?;
        for path in inputs {
            let prefix = absolute_prefix(&path)?;
            let mut total_het_depth = 0i64;
            for bean in read_rows(prefix, true)? {
                let mut detail = calling_metric(&bean, true)?;
                detail.calculateFromDerivedFields();
                total_het_depth = total_het_depth.wrapping_add(detail.TOTAL_HET_DEPTH);
                samples
                    .compute_if_absent(detail.SAMPLE_ALIAS.clone(), Detail::default)
                    .merge(&detail)?;
            }

            let rows = read_rows(prefix, false)?;
            if rows.len() != 1 {
                return Err(format!(
                    "picard.PicardException: Expected 1 row in the summary metrics file but saw {}",
                    rows.len()
                )
                .into());
            }
            let mut shard = calling_metric(&rows[0], false)?.summary;
            shard.calculateFromDerivedFields(total_het_depth);
            summary.merge(&shard)?;
        }

        write_metrics(
            &self.headers,
            &detail_path,
            samples.into_values().map(|mut row| {
                row.calculateDerivedFields();
                row.as_metric()
            }),
        )?;
        summary.calculateDerivedFields();
        write_metrics(&self.headers, &summary_path, [summary.as_metric()])?;
        Ok(0)
    }
}

fn absolute_prefix(path: &std::path::Path) -> NativeResult<&str> {
    let raw = path.to_str().ok_or("Non-UTF8 file name")?;
    let trimmed = raw.trim_end_matches('/');
    Ok(if trimmed.is_empty() { "/" } else { trimmed })
}

fn read_rows(prefix: &str, detail: bool) -> NativeResult<Vec<MetricBase>> {
    let path = format!("{prefix}{}", suffix(detail));
    IOUtil::assertFileIsReadable(&path)?;
    // Parse the complete file (including any histograms) before casting a
    // row. This also supplies defaults for columns absent in older files.
    match read_native_beans(&path) {
        Ok(rows) => Ok(rows),
        Err(e) if e.kind() != io::ErrorKind::InvalidData => Err(format!(
            "picard.PicardException: Cannot read from metrics files with prefix {prefix}."
        )
        .into()),
        Err(e) => {
            let msg = e.to_string();
            if let Some(name) = msg.strip_prefix("Could not locate class with name ")
                && !name.contains('.')
            {
                let n = name.encode_utf16().count();
                return Err(format!(
                    "java.lang.StringIndexOutOfBoundsException: begin -1, end {n}, length {n}"
                )
                .into());
            }
            let class = if msg.starts_with("Don't know how to convert a String to a ") {
                "java.security.InvalidParameterException"
            } else if msg.starts_with("For input string:") {
                "java.lang.NumberFormatException"
            } else if msg.starts_with("Index ") {
                "java.lang.ArrayIndexOutOfBoundsException"
            } else if msg.starts_with("Consecutive header") || msg.starts_with("Header class must")
            {
                "java.lang.IllegalStateException"
            } else {
                "htsjdk.samtools.SAMException"
            };
            Err(format!("{class}: {msg}").into())
        }
    }
}

const DETAIL_CLASS: &str = "picard.vcf.CollectVariantCallingMetrics$VariantCallingDetailMetrics";
const SUMMARY_CLASS: &str = "picard.vcf.CollectVariantCallingMetrics$VariantCallingSummaryMetrics";

// A detail instance is also a summary. The reverse cast is illegal.
fn calling_metric(bean: &MetricBase, detail: bool) -> NativeResult<Detail> {
    let name = bean.getClassName();
    if name != DETAIL_CLASS && (detail || name != SUMMARY_CLASS) {
        let target = if detail { DETAIL_CLASS } else { SUMMARY_CLASS };
        return Err(format!("java.lang.ClassCastException: class {name} cannot be cast to class {target} ({name} and {target} are in unnamed module of loader 'app')").into());
    }
    let mut row = Detail::default();
    for field in bean.fields() {
        match (field.name.as_str(), &field.value) {
            ("SAMPLE_ALIAS", FormatValue::Null) => (),
            ("SAMPLE_ALIAS", FormatValue::String(s)) => row.SAMPLE_ALIAS = Some(s.clone()),
            ("TOTAL_SNPS", FormatValue::Long(v)) => row.TOTAL_SNPS = *v,
            ("NUM_IN_DB_SNP", FormatValue::Long(v)) => row.NUM_IN_DB_SNP = *v,
            ("NOVEL_SNPS", FormatValue::Long(v)) => row.NOVEL_SNPS = *v,
            ("FILTERED_SNPS", FormatValue::Long(v)) => row.FILTERED_SNPS = *v,
            ("PCT_DBSNP", FormatValue::Float(v)) => row.PCT_DBSNP = *v,
            ("DBSNP_TITV", FormatValue::Double(v)) => row.DBSNP_TITV = *v,
            ("NOVEL_TITV", FormatValue::Double(v)) => row.NOVEL_TITV = *v,
            ("TOTAL_INDELS", FormatValue::Long(v)) => row.TOTAL_INDELS = *v,
            ("NOVEL_INDELS", FormatValue::Long(v)) => row.NOVEL_INDELS = *v,
            ("FILTERED_INDELS", FormatValue::Long(v)) => row.FILTERED_INDELS = *v,
            ("PCT_DBSNP_INDELS", FormatValue::Float(v)) => row.PCT_DBSNP_INDELS = *v,
            ("NUM_IN_DB_SNP_INDELS", FormatValue::Long(v)) => row.NUM_IN_DB_SNP_INDELS = *v,
            ("DBSNP_INS_DEL_RATIO", FormatValue::Double(v)) => row.DBSNP_INS_DEL_RATIO = *v,
            ("NOVEL_INS_DEL_RATIO", FormatValue::Double(v)) => row.NOVEL_INS_DEL_RATIO = *v,
            ("TOTAL_MULTIALLELIC_SNPS", FormatValue::Double(v)) => row.TOTAL_MULTIALLELIC_SNPS = *v,
            ("NUM_IN_DB_SNP_MULTIALLELIC", FormatValue::Double(v)) => {
                row.NUM_IN_DB_SNP_MULTIALLELIC = *v
            }
            ("TOTAL_COMPLEX_INDELS", FormatValue::Double(v)) => row.TOTAL_COMPLEX_INDELS = *v,
            ("NUM_IN_DB_SNP_COMPLEX_INDELS", FormatValue::Double(v)) => {
                row.NUM_IN_DB_SNP_COMPLEX_INDELS = *v
            }
            ("SNP_REFERENCE_BIAS", FormatValue::Double(v)) => row.SNP_REFERENCE_BIAS = *v,
            ("NUM_SINGLETONS", FormatValue::Long(v)) => row.NUM_SINGLETONS = *v,
            ("HET_HOMVAR_RATIO", FormatValue::Double(v)) => row.HET_HOMVAR_RATIO = *v,
            ("PCT_GQ0_VARIANTS", FormatValue::Double(v)) => row.PCT_GQ0_VARIANTS = *v,
            ("TOTAL_GQ0_VARIANTS", FormatValue::Long(v)) => row.TOTAL_GQ0_VARIANTS = *v,
            ("TOTAL_HET_DEPTH", FormatValue::Long(v)) => row.TOTAL_HET_DEPTH = *v,
            (column, _) => return Err(format!(
                "htsjdk.samtools.SAMException: Error setting field {column} on class of type {name}"
            )
            .into()),
        }
    }
    Ok(row)
}

// The launcher uses this conservative preflight check on the legacy
// command path. Native metric parsing above accepts the full bean schema.
const OLD: &str = "SAMPLE_ALIAS\tHET_HOMVAR_RATIO\tTOTAL_HET_DEPTH";
pub fn suffix(detail: bool) -> &'static str {
    if detail {
        ".variant_calling_detail_metrics"
    } else {
        ".variant_calling_summary_metrics"
    }
}
fn bean(detail: bool) -> &'static str {
    if detail { DETAIL_CLASS } else { SUMMARY_CLASS }
}
fn columns(detail: bool) -> String {
    if detail {
        Detail::columns()
    } else {
        Summary::columns()
    }
    .join("\t")
}

fn kind(name: &str) -> FormatType<'static> {
    use FormatType::*;
    match name {
        "SAMPLE_ALIAS" => String,
        "PCT_DBSNP" | "PCT_DBSNP_INDELS" => Float,
        "DBSNP_TITV"
        | "NOVEL_TITV"
        | "DBSNP_INS_DEL_RATIO"
        | "NOVEL_INS_DEL_RATIO"
        | "TOTAL_MULTIALLELIC_SNPS"
        | "NUM_IN_DB_SNP_MULTIALLELIC"
        | "TOTAL_COMPLEX_INDELS"
        | "NUM_IN_DB_SNP_COMPLEX_INDELS"
        | "SNP_REFERENCE_BIAS"
        | "HET_HOMVAR_RATIO"
        | "PCT_GQ0_VARIANTS" => Double,
        _ => Long,
    }
}

// Check the language before launch. The second accepted detail schema
// predates the two GQ0 fields. No arbitrary class names or histograms.
pub fn supports(data: &[u8], detail: bool) -> bool {
    let Ok(text) = std::str::from_utf8(data) else {
        return false;
    };
    if !text.is_ascii()
        || text
            .bytes()
            .any(|b| b.is_ascii_control() && !matches!(b, b'\n' | b'\t'))
    {
        return false;
    }
    let mut lines = text.trim_end_matches('\n').lines().peekable();
    while lines.peek() == Some(&"## htsjdk.samtools.metrics.StringHeader") {
        lines.next();
        if !lines
            .next()
            .is_some_and(|s| s.starts_with("# ") && s.len() > 2)
        {
            return false;
        }
    }
    while lines.peek() == Some(&"") {
        lines.next();
    }
    if lines.next() != Some(format!("## METRICS CLASS\t{}", bean(detail)).as_str()) {
        return false;
    }
    let Some(header) = lines.next() else {
        return false;
    };
    if header != columns(detail) && !(detail && header == format!("{OLD}\t{}", columns(false))) {
        return false;
    }
    let fields: Vec<_> = header.split('\t').collect();
    for (i, line) in lines.enumerate() {
        if i >= 128 || line.split('\t').count() != fields.len() {
            return false;
        }
        for (&name, v) in fields.iter().zip(line.split('\t')) {
            let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
            let valid = match kind(name) {
                FormatType::String => {
                    !v.is_empty()
                        && v.len() <= 64
                        && v.bytes()
                            .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b))
                }
                FormatType::Long => digits(v) && v.len() <= 9,
                _ => {
                    v == "?"
                        || v == "NaN"
                        || v.len() <= 18
                            && (digits(v)
                                || v.split_once('.')
                                    .is_some_and(|(a, b)| digits(a) && digits(b)))
                            && v.parse::<f64>().is_ok_and(|x| {
                                x <= if name == "SNP_REFERENCE_BIAS" {
                                    1.
                                } else {
                                    1e9
                                }
                            })
                }
            };
            if !valid {
                return false;
            }
        }
    }
    true
}

// Java's get/put and computeIfAbsent disagree both on the placement of
// a new node in a list bin and on the point at which they resize. These
// details determine sample order in the metrics files. The native lookup
// index is never enumerated, so its random seed cannot affect output.
#[derive(Debug)]
pub(super) struct SampleMap<T> {
    bins: Vec<Bin>,
    nodes: Vec<Node>,
    data: Vec<Option<T>>,
    index: HashMap<String, usize>,
    null: Option<usize>,
}

impl<T> SampleMap<T> {
    pub(super) fn new() -> Self {
        Self::with_capacity(16)
    }

    pub(super) fn with_capacity(n: usize) -> Self {
        let capacity = n.min(1 << 30).next_power_of_two();
        Self {
            bins: (0..capacity).map(|_| Bin::default()).collect(),
            nodes: Vec::new(),
            data: Vec::new(),
            index: HashMap::new(),
            null: None,
        }
    }

    pub(super) fn compute_if_absent(
        &mut self,
        key: Option<String>,
        new: impl FnOnce() -> T,
    ) -> &mut T {
        self.lookup(key, new, true)
    }

    pub(super) fn get_or_insert(&mut self, key: Option<String>, new: impl FnOnce() -> T) -> &mut T {
        self.lookup(key, new, false)
    }

    pub(super) fn get_or_insert_str(&mut self, key: &str, new: impl FnOnce() -> T) -> &mut T {
        if let Some(&id) = self.index.get(key) {
            return self.data[id].as_mut().expect("occupied sample");
        }
        self.get_or_insert(Some(key.to_owned()), new)
    }

    fn lookup(&mut self, key: Option<String>, new: impl FnOnce() -> T, compute: bool) -> &mut T {
        if compute && self.nodes.len() > self.bins.len() * 3 / 4 {
            self.resize();
        }
        let found = match &key {
            Some(s) => self.index.get(s).copied(),
            None => self.null,
        };
        if let Some(id) = found {
            return self.data[id].as_mut().expect("occupied sample");
        }
        let id = self.nodes.len();
        let value = new();
        let hash = key.java_hash() as u32;
        let hash = (hash ^ (hash >> 16)) as i32;
        if let Some(s) = &key {
            self.index.insert(s.clone(), id);
        } else {
            self.null = Some(id);
        }
        self.data.push(Some(value));
        self.nodes.push(Node {
            key,
            hash,
            parent: NIL,
            child: [NIL; 2],
            red: false,
        });
        let n = self.bins.len();
        let bin = &mut self.bins[hash as usize & (n - 1)];
        if compute && !bin.tree {
            bin.ids.insert(0, id);
        } else {
            bin.add(&mut self.nodes, id);
        }
        let collision = !bin.tree && bin.ids.len() >= if compute { 8 } else { 9 };
        if collision {
            if n >= 64 {
                bin.treeify(&mut self.nodes);
            } else {
                self.resize();
            }
        }
        if !compute && self.nodes.len() > self.bins.len() * 3 / 4 {
            self.resize();
        }
        self.data[id].as_mut().expect("new sample")
    }

    fn resize(&mut self) {
        let n = self.bins.len();
        if n >= 1 << 30 {
            return;
        }
        self.bins.resize_with(2 * n, Bin::default);
        for i in 0..n {
            let old = std::mem::take(&mut self.bins[i]);
            for id in old.ids {
                let b = self.nodes[id].hash as usize & (2 * n - 1);
                self.bins[b].ids.push(id);
            }
            if old.tree {
                let split = !self.bins[i].ids.is_empty() && !self.bins[i + n].ids.is_empty();
                for b in [i, i + n] {
                    if self.bins[b].ids.len() > 6 {
                        if split {
                            self.bins[b].treeify(&mut self.nodes);
                        } else {
                            self.bins[b].tree = true;
                        }
                    }
                }
            }
        }
    }

    pub(super) fn values(&self) -> impl Iterator<Item = &T> {
        self.bins
            .iter()
            .flat_map(|b| &b.ids)
            .map(|&id| self.data[id].as_ref().expect("occupied sample"))
    }

    pub(super) fn into_values(self) -> impl Iterator<Item = T> {
        let mut data = self.data;
        self.bins
            .into_iter()
            .flat_map(|b| b.ids)
            .map(move |id| data[id].take().expect("occupied sample"))
    }
}

// Java HashMap traverses a tree bin in linked order. New nodes follow
// their insertion parent, then the balanced root moves to the front.
// String keys use signed spread hashes and UTF-16 comparison for ties.
const NIL: usize = usize::MAX;
#[derive(Debug)]
struct Node {
    key: Option<String>,
    hash: i32,
    parent: usize,
    child: [usize; 2],
    red: bool,
}

#[derive(Default, Debug)]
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

    fn treeify(&mut self, nodes: &mut [Node]) {
        let mut root = NIL;
        for &id in &self.ids {
            attach(nodes, &mut root, id);
        }
        self.promote(root);
        self.tree = true;
    }

    fn add(&mut self, nodes: &mut [Node], id: usize) {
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

fn rotate(nodes: &mut [Node], root: &mut usize, old: usize, side: usize) {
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

fn attach(nodes: &mut [Node], root: &mut usize, id: usize) -> usize {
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
                .then_with(|| {
                    key.key
                        .as_deref()
                        .map(str::encode_utf16)
                        .into_iter()
                        .flatten()
                        .cmp(
                            other
                                .key
                                .as_deref()
                                .map(str::encode_utf16)
                                .into_iter()
                                .flatten(),
                        )
                })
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
