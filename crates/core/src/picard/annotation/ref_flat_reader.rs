//! Port of `picard/annotation/RefFlatReader.java` (owner: T29).
use crate::helpers::{
    exceptions::{self, Outcome, error, null},
    lifecycle,
};
use crate::picard::util::tabbed_text_file_with_header_parser::TabbedTextFileWithHeaderParser;
use ruhtsjdk::htsjdk::samtools::util::{Interval, OverlapDetector};
use std::collections::{BTreeMap, BTreeSet};

const LABELS: [&str; 11] = [
    "GENE_NAME",
    "TRANSCRIPT_NAME",
    "CHROMOSOME",
    "STRAND",
    "TX_START",
    "TX_END",
    "CDS_START",
    "CDS_END",
    "EXON_COUNT",
    "EXON_STARTS",
    "EXON_ENDS",
];
use super::annotation_exception::AnnotationException;
use super::gene::{GeneTranscript, PicardGene};
use crate::picard::util::graph_utils::map_order;
use rupicard_jdk::java::lang::{
    integer,
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::{
    path::{Path, PathBuf},
    sync::Arc,
};

pub const REF_FLAT_COLUMNS: [&str; 11] = LABELS;
pub type RefFlatRow = Vec<Option<JStr>>;
pub struct RefFlatReader {
    pub file: Option<PathBuf>,
    pub names: Option<Vec<JStr>>,
    recognized: BTreeSet<JStr>,
}
fn annotation_error(message: JStr) -> JavaException {
    AnnotationException::new(Some(Arc::new(message))).as_exception()
}
fn cell(row: &RefFlatRow, i: usize) -> JResult<Option<&JStr>> {
    row.get(i).map(Option::as_ref).ok_or_else(|| {
        error(
            "java.lang.ArrayIndexOutOfBoundsException",
            format!("Index {i} out of bounds for length {}", row.len()),
        )
    })
}
fn ref_flat_number(row: &RefFlatRow, i: usize) -> JResult<i32> {
    let v=cell(row,i)?.ok_or_else(||null("Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"picard.util.TabbedTextFileWithHeaderParser$Row.getIntegerField(String)\" is null"))?;
    integer::parseInt(v)
}
fn split_list(row: &RefFlatRow, i: usize) -> JResult<Vec<JStr>> {
    let s=cell(row,i)?.ok_or_else(||null("Cannot invoke \"String.split(String)\" because the return value of \"picard.util.TabbedTextFileWithHeaderParser$Row.getField(String)\" is null"))?;
    let mut a: Vec<_> = s
        .as_units()
        .split(|&c| c == 44)
        .map(JStr::from_slice)
        .collect();
    if !s.isEmpty() {
        while a.last().is_some_and(JStr::isEmpty) {
            a.pop();
        }
    }
    Ok(a)
}

#[allow(non_snake_case)]
impl RefFlatReader {
    pub fn new(file: Option<&Path>, dictionary: Option<&[JStr]>) -> Self {
        Self {
            file: file.map(Path::to_path_buf),
            names: dictionary.map(<[JStr]>::to_vec),
            recognized: dictionary.unwrap_or_default().iter().cloned().collect(),
        }
    }
    pub fn load(file: Option<&Path>, dictionary: Option<&[JStr]>) -> Outcome<GeneDetector> {
        Self::new(file, dictionary).load_instance()
    }
    pub fn load_instance(&self) -> Outcome<GeneDetector> {
        let path = self.file.as_ref().ok_or_else(|| {
            null("Cannot invoke \"java.nio.file.Path.getFileName()\" because \"path\" is null")
        })?;
        let file = path.to_string_lossy();
        let headers = REF_FLAT_COLUMNS
            .iter()
            .map(|x| Some((*x).to_owned()))
            .collect();
        let parser = TabbedTextFileWithHeaderParser::file_with_headers(&file, headers)?;
        let it = parser.iterator()?;
        let log = lifecycle::log("RefFlatReader");
        let mut groups: Vec<Vec<RefFlatRow>> = Vec::new();
        let mut keys = Vec::new();
        let mut index = BTreeMap::new();
        while it.hasNext()? {
            let row = it.next()?.into_fields();
            if row.len() != REF_FLAT_COLUMNS.len() {
                return Err(annotation_error(format!("Wrong number of fields in refFlat file  {file} at line {}. Found '{}' but expected '{}'.",parser.getCurrentLineNumber(),row.len(),REF_FLAT_COLUMNS.len()).into()).into());
            }
            let row: RefFlatRow = row.into_iter().map(|v| v.map(JStr::from)).collect();
            if !self.isSequenceRecognized(row[2].as_ref())? {
                log.debugLazy(|| {
                    let [gene, transcript, chromosome] =
                        [0, 1, 2].map(|i| JStr::default().plus(&row[i].as_ref()));
                    format!(
                        "Skipping {gene}:{transcript} due to unrecognized sequence {chromosome}"
                    )
                });
                continue;
            }
            let slot = *index.entry(row[0].clone()).or_insert_with(|| {
                keys.push(row[0].clone());
                groups.push(vec![]);
                groups.len() - 1
            });
            groups[slot].push(row);
        }
        let mut detector = GeneDetector::new();
        let (mut longest, mut over_1mb) = (0, 0);
        for i in map_order(&keys) {
            match self.makeGeneFromRefFlatLines(&groups[i]) {
                Ok(g) => {
                    let length = g.getEnd().wrapping_sub(g.getStart()).wrapping_add(1);
                    detector.insert(g)?;
                    longest = length.max(longest);
                    over_1mb += i32::from(length > 1_000_000);
                }
                Err(e)
                    if exceptions::is_subclass(
                        e.class,
                        "picard.annotation.AnnotationException",
                    ) =>
                {
                    log.debugLazy(|| {
                        JStr::default()
                            .plus(&e.message.as_ref())
                            .plus(" -- skipping")
                    });
                }
                Err(e) => return Err(e.into()),
            }
        }
        log.debugLazy(|| format!("Longest gene: {longest}; number of genes > 1MB: {over_1mb}"));
        detector.finish();
        Ok(detector)
    }
    pub fn isSequenceRecognized(&self, sequence: Option<&JStr>) -> JResult<bool> {
        if self.names.is_none() {
            return Err(null(
                "Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequence(String)\" because \"this.sequenceDictionary\" is null",
            ));
        }
        Ok(sequence.is_some_and(|s| self.recognized.contains(s)))
    }
    pub fn makeGeneFromRefFlatLines(&self, lines: &[RefFlatRow]) -> JResult<PicardGene> {
        let first = lines.first().ok_or_else(|| {
            error(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        let name = cell(first, 0)?;
        let strand = cell(first, 3)?.ok_or_else(|| {
            null("Cannot invoke \"String.equals(Object)\" because \"strandStr\" is null")
        })?;
        let chr = cell(first, 2)?;
        let (mut start, mut end) = (i32::MAX, i32::MIN);
        for row in lines {
            start = start.min(ref_flat_number(row, 4)?.wrapping_add(1));
            end = end.max(ref_flat_number(row, 5)?);
        }
        let gene = PicardGene::new(chr.cloned(), start, end, strand == "-", name.cloned());
        for row in lines {
            if !strand.equals(cell(row, 3)?) {
                return Err(annotation_error(
                    JStr::from("Strand disagreement in refFlat file for gene ").plus(&name),
                ));
            }
            let seq = cell(row, 2)?;
            let seq0 = chr.ok_or_else(|| {
                null("Cannot invoke \"String.equals(Object)\" because \"chromosome\" is null")
            })?;
            if !seq0.equals(seq) {
                return Err(annotation_error(
                    JStr::from("Chromosome disagreement(")
                        .plus(seq0)
                        .plus(" != ")
                        .plus(&seq)
                        .plus(") in refFlat file for gene ")
                        .plus(&name),
                ));
            }
            self.makeTranscriptFromRefFlatLine(&gene, row)?;
        }
        Ok(gene)
    }
    pub fn makeTranscriptFromRefFlatLine(
        &self,
        gene: &PicardGene,
        row: &RefFlatRow,
    ) -> JResult<GeneTranscript> {
        let name = cell(row, 0)?;
        let tx = cell(row, 1)?;
        let description = JStr::default().plus(&name).plus(":").plus(&tx);
        let count = integer::parseInt(cell(row, 8)?)?;
        let starts = split_list(row, 9)?;
        let ends = split_list(row, 10)?;
        let bad = |why: &str| annotation_error(JStr::from(why).plus(&description));
        if count as usize != starts.len() {
            return Err(bad(
                "Number of exon starts does not agree with number of exons for ",
            ));
        }
        if count as usize != ends.len() {
            return Err(bad(
                "Number of exon ends does not agree with number of exons for ",
            ));
        }
        let t = gene.addTranscript(
            tx.cloned(),
            ref_flat_number(row, 4)?.wrapping_add(1),
            ref_flat_number(row, 5)?,
            ref_flat_number(row, 6)?.wrapping_add(1),
            ref_flat_number(row, 7)?,
            count,
        )?;
        let mut previous = None;
        for (start, end) in starts.iter().zip(&ends) {
            let e = t.addExon(
                integer::parseInt(start)?.wrapping_add(1),
                integer::parseInt(end)?,
            )?;
            if e.start > e.end {
                return Err(bad("Exon has 0 or negative extent for "));
            }
            if previous.is_some_and(|last| last >= e.start) {
                return Err(bad("Exons overlap for "));
            }
            previous = Some(e.end);
        }
        Ok(t)
    }
}

/// Stable handles preserve the object selected when equal spans and strands
/// were added under different names. The index holds only those handles.
pub struct GeneDetector {
    genes: Vec<PicardGene>,
    index: OverlapDetector<usize>,
    spans: BTreeSet<(JStr, i32, i32, bool)>,
    seq: BTreeMap<JStr, usize>,
    all_keys: Vec<JStr>,
    rank: Vec<usize>,
    hashes: Vec<i32>,
}
#[allow(non_snake_case)]
impl GeneDetector {
    fn new() -> Self {
        Self {
            genes: vec![],
            index: OverlapDetector::new(0, 0),
            spans: BTreeSet::new(),
            seq: BTreeMap::new(),
            all_keys: vec![],
            rank: vec![],
            hashes: vec![],
        }
    }
    fn insert(&mut self, g: PicardGene) -> JResult<()> {
        let chr = g.getContig().expect("validated refFlat contig");
        let rank = *self.seq.entry(chr.clone()).or_insert_with(|| {
            self.all_keys.push(chr.clone());
            self.all_keys.len() - 1
        });
        let (start, end) = (g.getStart(), g.getEnd());
        if start > end
            || !self
                .spans
                .insert((chr.clone(), start, end, g.isNegativeStrand()))
        {
            return Ok(());
        }
        let interval = Interval::new(chr.to_string_lossy().as_str(), start, end);
        self.index
            .addLhs(self.genes.len(), &interval)
            .map_err(|s| error("java.lang.IllegalArgumentException", s))?;
        self.hashes.push(g.hashCode()?);
        self.genes.push(g);
        self.rank.push(rank);
        Ok(())
    }
    fn finish(&mut self) {
        let mut position = vec![0; self.all_keys.len()];
        for (i, id) in map_order(&self.all_keys).into_iter().enumerate() {
            position[id] = i
        }
        for r in &mut self.rank {
            *r = position[*r]
        }
        self.spans.clear();
        self.seq.clear();
        self.all_keys.clear();
    }
    fn collect(&self, ids: impl IntoIterator<Item = usize>) -> Vec<PicardGene> {
        let mut ids = ids.into_iter().collect::<Vec<_>>();
        ids.sort_unstable_by_key(|&id| {
            let g = &self.genes[id];
            (self.rank[id], g.getStart(), g.getEnd(), id)
        });
        let hashes: Vec<_> = ids.iter().map(|&i| self.hashes[i]).collect();
        map_order(&hashes)
            .into_iter()
            .map(|k| self.genes[ids[k]].clone())
            .collect()
    }
    /// `getAll().size()`
    pub fn size(&self) -> usize {
        self.genes.len()
    }
    pub fn getAll(&self) -> Vec<PicardGene> {
        self.collect(self.index.getAll())
    }
    pub fn getOverlaps(&self, seq: &JStr, start: i32, end: i32) -> Vec<PicardGene> {
        self.collect(self.index.getOverlaps(&Interval::new(
            seq.to_string_lossy().as_str(),
            start,
            end,
        )))
    }
    pub fn overlapsAny(&self, seq: &JStr, start: i32, end: i32) -> bool {
        self.index
            .overlapsAny(&Interval::new(seq.to_string_lossy().as_str(), start, end))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn line() -> RefFlatRow {
        [
            "a", "t", "chr1", "+", "0", "12", "3", "7", "2", "0,8,", "5,12,",
        ]
        .into_iter()
        .map(|s| Some(s.into()))
        .collect()
    }
    #[test]
    fn inclusive_intervals_and_omitted_terminal_fields() {
        let r = RefFlatReader::new(None, Some(&["chr1".into()]));
        let mut a = line();
        a[9] = Some("0,8,,".into());
        let g = r.makeGeneFromRefFlatLines(&[a]).unwrap();
        let t = g.iterator().next_java().unwrap();
        assert_eq!(
            (g.getStart(), g.getEnd(), t.codingStart, t.codingEnd),
            (1, 12, 4, 7)
        );
        assert_eq!(
            (t.start().unwrap(), t.end().unwrap(), t.length()),
            (1, 12, 9)
        );
        assert!(r.isSequenceRecognized(g.getContig()).unwrap());
        assert!(!r.isSequenceRecognized(None).unwrap());
    }
    #[test]
    fn a_line_with_too_many_columns_has_the_index_as_its_cause() {
        let name = format!("rupicard-long-line-{}.refFlat", std::process::id());
        let path = std::env::temp_dir().join(name);
        // The first line sets the number of columns.
        let row = "a\tt\tchr1\t+\t0\t12\t3\t7\t2\t0,8,\t5,12,";
        std::fs::write(&path, format!("{row}\n{row}\tx\ty\n")).unwrap();
        let error = RefFlatReader::load(Some(&path), None).err().unwrap();
        std::fs::remove_file(path).unwrap();
        let text = crate::helpers::uncaught::describe(&error);
        let (message, cause) = text.split_once('\n').unwrap();
        let start =
            "picard.PicardException: Unexpected number of elements found when parsing file ";
        assert!(message.starts_with(start), "{message}");
        let class = "java.lang.ArrayIndexOutOfBoundsException";
        // The message names index 12, because the parser has counted on.
        let expected = format!("Caused by: {class}: Index 11 out of bounds for length 11");
        assert_eq!(cause, expected);
    }
    #[test]
    fn overlap_failure_keeps_both_exons_in_the_enclosing_gene() {
        let g = PicardGene::new(None, 1, 12, false, None);
        let mut a = line();
        a[9] = Some("0,4,".into());
        let r = RefFlatReader::new(None, None);
        let err = r.makeTranscriptFromRefFlatLine(&g, &a).err().unwrap();
        assert_eq!(err.message, Some("Exons overlap for a:t".into()));
        let t = g.iterator().next_java().unwrap();
        assert_eq!(t.length(), 13);
        assert_eq!(t.end().unwrap(), 12);
    }
    #[test]
    fn failed_extent_parse_precedes_the_strand_check() {
        let r = RefFlatReader::new(None, None);
        let mut second = line();
        second[3] = Some("-".into());
        second[4] = Some("XX".into());
        let err = r.makeGeneFromRefFlatLines(&[line(), second]).err().unwrap();
        assert_eq!(err.class, "java.lang.NumberFormatException");
        assert_eq!(err.message, Some("For input string: \"XX\"".into()));
    }
    #[test]
    fn overlapping_equal_genes_keep_the_first_of_each_strand() {
        let mut detector = GeneDetector::new();
        let g = |n: &str, neg: bool| PicardGene::new(Some("s".into()), 3, 9, neg, Some(n.into()));
        let first = g("a", false);
        let opposite = g("b", true);
        detector.insert(first.clone()).unwrap();
        detector.insert(g("duplicate", false)).unwrap();
        detector.insert(opposite.clone()).unwrap();
        detector.finish();
        assert_eq!(detector.getAll().len(), 2);
        let hits = detector.getOverlaps(&"s".into(), 9, 12);
        assert!(hits.iter().any(|x| x.ptr_eq(&first)));
        assert!(hits.iter().any(|x| x.ptr_eq(&opposite)));
        assert!(!detector.overlapsAny(&"s".into(), 10, 12));
    }
}
