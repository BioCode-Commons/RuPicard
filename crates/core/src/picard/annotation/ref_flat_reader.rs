//! Port of `picard/annotation/RefFlatReader.java` (owner: T29).
use super::gene::{Gene, Transcript, iteration};
use crate::{
    helpers::hts_records::exception,
    picard::util::tabbed_text_file_with_header_parser::TabbedTextFileWithHeaderParser,
};
use ruhtsjdk::htsjdk::samtools::{
    SAMSequenceDictionary,
    util::{Interval, OverlapDetector},
};
use rupicard_boundary::{
    batch::Caps,
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    functions::{Container, Key},
    runtime::{self, Level, Number},
};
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
pub(crate) struct Annotation {
    pub genes: Vec<Gene>,
    pub transcripts: Vec<Transcript>,
    pub gene_count: usize,
    pub detector: OverlapDetector<usize>,
}
fn debug<T: Transport>(ch: &mut Channel<T>, message: String) -> Result<(), Fault> {
    runtime::log(
        ch,
        "picard.annotation.RefFlatReader",
        Level::Debug,
        None,
        &[Value::str(&message)],
    )
}

pub(crate) fn load<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    file: &JavaString,
    dict: &SAMSequenceDictionary,
) -> Result<Annotation, Fault> {
    let labels = LABELS.iter().map(|s| Some(s.to_string())).collect();
    use crate::picard::util::tabbed_text_file_with_header_parser::HeaderError;
    let parser = TabbedTextFileWithHeaderParser::file_with_headers(&file.to_string_lossy(), labels)
        .map_err(|e| header_fault(ch, e))?;
    let rows = parser.iterator().map_err(|e| header_fault(ch, e))?;
    fn header_fault<T: Transport>(ch: &mut Channel<T>, e: HeaderError) -> Fault {
        match e {
            HeaderError::Parser(error) => crate::picard::picard_exception::parser_fault(ch, error),
            HeaderError::ConcurrentModificationException => exception(
                ch,
                "java.util.ConcurrentModificationException",
                Some(e.to_string()),
            ),
            _ => exception(ch, "picard.PicardException", Some(e.to_string())),
        }
    }
    let mut index = BTreeMap::new();
    let mut groups: Vec<Vec<Vec<String>>> = Vec::new();
    while rows.hasNext().map_err(|e| header_fault(ch, e))? {
        let row = rows.next().map_err(|e| header_fault(ch, e))?;
        if row.getFields().len() != LABELS.len() {
            return Err(exception(
                ch,
                "picard.annotation.AnnotationException",
                Some(format!(
                    "Wrong number of fields in refFlat file  {file} at line {}. Found '{}' but expected '11'.",
                    parser.getCurrentLineNumber(),
                    row.getFields().len()
                )),
            ));
        }
        let fields: Vec<_> = row
            .into_fields()
            .into_iter()
            .map(Option::unwrap_or_default)
            .collect();
        if dict.getSequence(fields[2].as_str()).is_none() {
            debug(
                ch,
                format!(
                    "Skipping {}:{} due to unrecognized sequence {}",
                    fields[0], fields[1], fields[2]
                ),
            )?;
            continue;
        }
        let pos = index.entry(fields[0].clone()).or_insert_with(|| {
            groups.push(vec![]);
            groups.len() - 1
        });
        groups[*pos].push(fields);
    }
    let mut data = Annotation {
        genes: vec![],
        transcripts: vec![],
        gene_count: 0,
        detector: OverlapDetector::new(0, 0),
    };
    let mut spans = BTreeSet::new();
    let mut longest = 0;
    let mut large = 0;
    let keys = groups.iter().map(|g| Key::Value(Value::str(&g[0][0])));
    for i in iteration(ch, caps, Container::HashMap(None), keys)? {
        match gene(ch, &groups[i], data.genes.len(), data.transcripts.len()) {
            Ok((gene, tx)) => {
                let interval = Interval::new(gene.chr.as_str(), gene.start, gene.end);
                // Gene.equals ignores the name. For an equal span and strand
                // HTSJDK keeps the first object added to the interval node.
                if gene.start <= gene.end
                    && spans.insert((gene.chr.clone(), gene.start, gene.end, gene.negative))
                {
                    data.detector
                        .addLhs(data.genes.len(), &interval)
                        .map_err(Fault::Internal)?;
                    data.gene_count += 1;
                }
                longest = longest.max(interval.length());
                if interval.length() > 1_000_000 {
                    large += 1;
                }
                data.genes.push(gene);
                data.transcripts.extend(tx);
            }
            Err(Error::Skip(msg)) => debug(ch, format!("{msg} -- skipping"))?,
            Err(Error::Raise(e)) => return Err(e),
        }
    }
    debug(
        ch,
        format!("Longest gene: {longest}; number of genes > 1MB: {large}"),
    )?;
    Ok(data)
}

enum Error {
    Skip(String),
    Raise(Fault),
}
impl From<Fault> for Error {
    fn from(e: Fault) -> Self {
        Self::Raise(e)
    }
}

fn number<T: Transport>(ch: &mut Channel<T>, s: &str) -> Result<i32, Fault> {
    // Read the ordinary ASCII integers in Rust. Only an unrecognized or
    // out-of-range token needs the JVM result or exception.
    if let Ok(value) = s.parse::<i32>() {
        return Ok(value);
    }
    match runtime::parse_number(ch, Number::Integer, &JavaString::of(s))? {
        Value::Int(n) => Ok(n),
        _ => Err(Fault::Internal("expected Integer".into())),
    }
}

fn gene<T: Transport>(
    ch: &mut Channel<T>,
    rows: &[Vec<String>],
    gene_index: usize,
    base: usize,
) -> Result<(Gene, Vec<Transcript>), Error> {
    use Error::Skip;
    let first = &rows[0];
    let name = &first[0];
    let chr = &first[2];
    let mut coords = vec![];
    let mut start = i32::MAX;
    let mut end = i32::MIN;
    for row in rows {
        let lo = number(ch, &row[4])?.wrapping_add(1);
        let hi = number(ch, &row[5])?;
        start = start.min(lo);
        end = end.max(hi);
        coords.push((lo, hi));
    }
    let mut tx = vec![];
    let mut seen = BTreeSet::new();
    for (row, (lo, hi)) in rows.iter().zip(coords) {
        let id = &row[1];
        if first[3] != row[3] {
            return Err(Skip(format!(
                "Strand disagreement in refFlat file for gene {name}"
            )));
        }
        if chr != &row[2] {
            return Err(Skip(format!(
                "Chromosome disagreement({chr} != {}) in refFlat file for gene {name}",
                row[2]
            )));
        }
        let count = number(ch, &row[8])?;
        // refFlat encodes each exon list as comma-separated decimal
        // coordinates with an optional trailing comma.
        let lists =
            [&row[9], &row[10]].map(|column| column.split_terminator(',').collect::<Vec<_>>());
        for (column, list) in ["starts", "ends"].iter().zip(&lists) {
            if list.len() != count as usize {
                return Err(Skip(format!(
                    "Number of exon {column} does not agree with number of exons for {name}:{id}"
                )));
            }
        }
        let coding_start = number(ch, &row[6])?.wrapping_add(1);
        let coding_end = number(ch, &row[7])?;
        if !seen.insert(id) {
            return Err(Skip(format!(
                "Transcript {id} for gene {name} appears more than once"
            )));
        }
        let mut exons = vec![];
        let mut length = 0;
        for (left, right) in lists[0].iter().zip(&lists[1]) {
            let a = number(ch, left)?.wrapping_add(1);
            let b = number(ch, right)?;
            if a > b {
                return Err(Skip(format!(
                    "Exon has 0 or negative extent for {name}:{id}"
                )));
            }
            if exons.last().is_some_and(|&(_, prev)| prev >= a) {
                return Err(Skip(format!("Exons overlap for {name}:{id}")));
            }
            length += (b - a + 1) as usize;
            exons.push((a, b));
        }
        tx.push(Transcript {
            gene: gene_index,
            name: id.clone(),
            start: lo,
            end: hi,
            coding_start,
            coding_end,
            exons,
            length,
        });
    }
    // Keep refFlat insertion order. Only reached isoforms are sent to
    // Gene.addTranscript, at finish, to recover Gene.iterator() order.
    let transcripts = (base..base + tx.len()).collect();
    Ok((
        Gene {
            name: name.clone(),
            chr: chr.clone(),
            start,
            end,
            negative: first[3] == "-",
            transcripts,
        },
        tx,
    ))
}
