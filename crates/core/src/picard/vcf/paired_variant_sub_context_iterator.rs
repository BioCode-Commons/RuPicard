//! Port of picard/vcf/PairedVariantSubContextIterator.java.
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::{SAMSequenceDictionary, util::IteratorError},
    variant::variantcontext::{VariantContext, VariantContextComparator},
};

pub type VariantRows<'a> = Box<dyn Iterator<Item = NativeResult<VariantContext>> + 'a>;

struct Peek<'a> {
    rows: VariantRows<'a>,
    sample: &'a str,
    head: Option<VariantContext>,
}
impl<'a> Peek<'a> {
    fn open(mut rows: VariantRows<'a>, sample: &'a str) -> NativeResult<Self> {
        let head = rows.next().transpose()?;
        Ok(Self { rows, sample, head })
    }
    // Equivalence: EQP-VCF-SUBSET
    fn take(&mut self) -> NativeResult<VariantContext> {
        let current = self
            .head
            .take()
            .ok_or(IteratorError::NoSuchElementException)?;
        // Picard's PeekableIterator reads ahead before subsetting the record.
        self.head = self.rows.next().transpose()?;
        // See EQP-VCF-SUBSET.
        // A single sample can still lose an unused alternate. Verify the
        // genotype and the builder's validation conditions before reusing it.
        if current.isBiallelic()
            && !current.isFiltered()
            && !current.hasAttribute("END")
            && i64::from(current.getEnd()) - i64::from(current.getStart()) + 1
                == i64::from(current.getReference().length())
            && let Some(gt) = current.getGenotype(self.sample)?
            && current.getNSamples() == 1
            && gt.getSampleName() == Some(self.sample)
            && let [a, b] = gt.getAlleles()
            && let [reference, alt] = current.getAlleles()
            && alt.isCalled()
            && ((a == alt && (b == reference || b == alt)) || (a == reference && b == alt))
        {
            return Ok(current);
        }
        Ok(current.subContextFromSample(self.sample)?)
    }
}

pub struct PairedVariantSubContextIterator<'a> {
    left: Peek<'a>,
    right: Peek<'a>,
    comparator: VariantContextComparator,
}

#[allow(non_snake_case)]
impl<'a> PairedVariantSubContextIterator<'a> {
    pub fn new(
        left: VariantRows<'a>,
        left_sample: &'a str,
        right: VariantRows<'a>,
        right_sample: &'a str,
        dict: Option<&SAMSequenceDictionary>,
    ) -> NativeResult<Self> {
        let left = Peek::open(left, left_sample)?;
        let right = Peek::open(right, right_sample)?;
        let dictionary=dict.ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"dictionary\" is null"))?;
        let comparator = VariantContextComparator::fromDictionary(dictionary)?;
        Ok(Self {
            left,
            right,
            comparator,
        })
    }
    pub fn hasNext(&self) -> bool {
        self.left.head.is_some() || self.right.head.is_some()
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<VcfTuple> {
        if !self.hasNext() {
            return Err(exceptions::error(
                "java.lang.IllegalStateException",
                "next() called while hasNext() is false.",
            )
            .into());
        }
        let order = match (&self.left.head, &self.right.head) {
            (Some(a), Some(b)) => self.comparator.compare(a, b)?,
            (None, Some(_)) => 1,
            (Some(_), None) => -1,
            _ => {
                return Err(exceptions::error(
                    "java.lang.IllegalStateException",
                    "BUG: Both contexts empty.",
                )
                .into());
            }
        };
        Ok(if order == 0 {
            VcfTuple::both(self.left.take()?, self.right.take()?)
        } else if order < 0 {
            VcfTuple::withLeft(self.left.take()?, None)
        } else {
            VcfTuple::withRight(None, self.right.take()?)
        })
    }
    pub fn remove(&self) -> NativeResult<()> {
        Err(IteratorError::UnsupportedOperationException(None).into())
    }
}

pub struct VcfTuple {
    pub left_variant_context: Option<VariantContext>,
    pub right_variant_context: Option<VariantContext>,
}

#[allow(non_snake_case)]
impl VcfTuple {
    fn new(
        left_variant_context: Option<VariantContext>,
        right_variant_context: Option<VariantContext>,
    ) -> Self {
        Self {
            left_variant_context,
            right_variant_context,
        }
    }
    pub fn both(left: VariantContext, right: VariantContext) -> Self {
        Self::new(Some(left), Some(right))
    }
    pub fn withRight(left: Option<VariantContext>, right: VariantContext) -> Self {
        Self::new(left, Some(right))
    }
    pub fn withLeft(left: VariantContext, right: Option<VariantContext>) -> Self {
        Self::new(Some(left), right)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ruhtsjdk::htsjdk::variant::{
        variantcontext::{VariantAttribute, VariantContextBuilder},
        vcf::{VCFFileReader, VCFReader},
    };
    use std::path::Path;

    /// SplitMix64
    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            ((z ^ (z >> 31)) % n as u64) as usize
        }
        fn pick<T: Copy>(&mut self, values: &[T]) -> T {
            values[self.below(values.len())]
        }

        /// A record, and whether its subset is the record itself
        fn line(&mut self, samples: usize, position: usize) -> (String, bool) {
            let reference = self.pick(&["A", "A", "A", "AC", "ACG"]);
            let alternates = self.pick(&[
                &["C"][..],
                &["T"],
                &["G"],
                &["AT"],
                &["*"],
                &["T", "G"],
                &["<DEL>"],
                &["<DEL>", "C"],
                &[],
            ]);
            let stop = position + reference.len() - 1;
            let (info, has_end) = match self.below(64) {
                0..36 => ("DB;ZZ=1;AF=0.5,.;a=%3B;AN=9;AC=1".to_owned(), false),
                36..55 => (".".to_owned(), false),
                55..60 => (format!("AN=2;END={stop}"), true),
                60..63 => (format!("END={}", stop + 1), true),
                _ => ("END=x".to_owned(), true),
            };
            // A filter outside ASCII is an error.
            let filter = match self.below(80) {
                0 => "q\u{e9}",
                _ => self.pick(&[".", "PASS", ".", "PASS", ".", "PASS", "q1", "q2;q1"]),
            };
            let alternate = if alternates.is_empty() {
                ".".into()
            } else {
                alternates.join(",")
            };
            let quality = self.pick(&[".", "0", "12.345"]);
            // The reader takes the end from END, then the test changes or removes END.
            let id = match self.below(96) {
                0..4 => "moved",
                4 => "blank",
                _ => "rs",
            };
            let (info, has_end) = match (id, self.below(3)) {
                ("moved", 0) => (info, has_end),
                ("moved", _) => (format!("END={}", stop + 1), true),
                _ => (info, has_end),
            };
            let filter = if id == "rs" { filter } else { "." };
            let mut line = format!(
                "c\t{position}\t{id}\t{reference}\t{alternate}\t{quality}\t{filter}\t{info}\tGT:DP"
            );
            let mut unchanged = id == "rs"
                && samples == 1
                && !has_end
                && !filter.contains('q')
                && alternates.len() == 1;
            for _ in 0..samples {
                let ploidy = self.pick(&[2, 2, 2, 2, 2, 2, 2, 1, 3]);
                let missing = self.pick(&[0, 0, 0, 1]);
                let call: Vec<_> = (0..ploidy)
                    .map(|_| self.below(alternates.len() + 1 + missing))
                    .collect();
                let name = |&i: &usize| {
                    if i > alternates.len() {
                        ".".into()
                    } else {
                        i.to_string()
                    }
                };
                let text = call
                    .iter()
                    .map(name)
                    .collect::<Vec<_>>()
                    .join(self.pick(&["/", "|"]));
                // A depth that is no whole number is an error.
                let depth = if self.below(60) == 0 {
                    "3.5"
                } else {
                    self.pick(&[".", "7"])
                };
                line += &format!("\t{text}:{depth}");
                unchanged &= [&[0, 1][..], &[1, 0], &[1, 1]].contains(&&call[..]);
            }
            // The length of a symbolic allele is that of its reference allele.
            (line + "\n", unchanged)
        }
    }

    /// The records of a file
    fn rows(file: &Path) -> Vec<NativeResult<VariantContext>> {
        let mut reader = VCFFileReader::withRequirement(file, false).unwrap();
        let change = |record: VariantContext| match record.getID() {
            "moved" => with_wrong_end(&record),
            "blank" => with_blank_filter(&record),
            _ => record,
        };
        match reader.iterator() {
            Ok(rows) => rows.map(|record| Ok(change(record?))).collect(),
            Err(error) => vec![Err(error.into())],
        }
    }

    /// A record whose end is not the one that END or the reference allele states. The readers
    /// check that, so none of them returns such a record. A copy without filters is not checked.
    fn with_wrong_end(record: &VariantContext) -> VariantContext {
        let length = record.getEnd() - record.getStart() + 1;
        let mut builder = VariantContextBuilder::fromVariant(record);
        if length == record.getReference().length() {
            let end = (record.getEnd() + 1).to_string();
            builder.attribute("END", VariantAttribute::String(end));
        } else {
            builder.rmAttribute("END");
        }
        builder.make().unwrap()
    }

    /// A filter with a name that VCF does not allow. The reader for BCF adds each filter by itself
    /// and does not check it, but the subset does.
    fn with_blank_filter(record: &VariantContext) -> VariantContext {
        let mut builder = VariantContextBuilder::fromVariant(record);
        builder.filter("a b").unwrap();
        builder.make().unwrap()
    }

    /// What GenotypeConcordance reads of a record
    fn describe(result: NativeResult<VariantContext>, sample: &str) -> Result<String, String> {
        let describe = || -> NativeResult<String> {
            let record = result?;
            let genotype = record.getGenotype(sample)?;
            let genotype = genotype.map(|gt| (gt.toString(), gt.getSampleName(), gt.getAlleles()));
            let place = (
                record.getContig(),
                record.getStart(),
                record.getEnd(),
                record.getID(),
            );
            let filters = (record.isFiltered(), record.filtersWereApplied());
            let quality = (record.hasLog10PError(), record.getLog10PError().to_bits());
            // The attributes of this text are sorted by name.
            let text = record.toStringDecodeGenotypes()?;
            let kind = (record.getType(), record.getNSamples(), record.getSource());
            Ok(format!(
                "{text}\n{place:?} {:?} {filters:?} {quality:?} {kind:?} {genotype:?}",
                record.getAlleles()
            ))
        };
        describe().map_err(|e| e.to_string())
    }

    #[test]
    fn a_record_of_one_sample_equals_its_subset() {
        let file = std::env::temp_dir().join(format!("one-sample-{}.vcf", std::process::id()));
        let mut header = "##fileformat=VCFv4.2\n##contig=<ID=c>\n".to_owned();
        for (kind, key, number) in [
            ("INFO", "END", "1"),
            ("INFO", "AN", "1"),
            ("FORMAT", "DP", "1"),
        ] {
            header +=
                &format!("##{kind}=<ID={key},Number={number},Type=Integer,Description=\"d\">\n");
        }
        header += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"d\">\n";
        header += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
        let mut random = Random(1);
        let (mut same, mut others, mut failed) = (0, 0, 0);
        for round in 0..300 {
            let samples = random.pick(&[1, 1, 1, 2]);
            let sample = random.pick(&["s0", "s1"][..samples]);
            let columns = &"\ts0\ts1"[..3 * samples];
            let lines: Vec<_> = (0..12).map(|i| random.line(samples, 5 + i)).collect();
            let mut text = format!("{header}{columns}\n");
            text.extend(lines.iter().map(|(line, _)| line.as_str()));
            std::fs::write(&file, text).unwrap();
            let mut plain = rows(&file).into_iter().peekable();
            let Ok(mut peek) = Peek::open(Box::new(rows(&file).into_iter()), sample) else {
                assert!(plain.next().unwrap().is_err());
                continue;
            };
            for (line, unchanged) in &lines {
                let Some(record) = plain.next() else { break };
                // The next record is read before the subset is made.
                let expected = match plain.next_if(|next| next.is_err()) {
                    Some(error) => error,
                    None => record.and_then(|record| Ok(record.subContextFromSample(sample)?)),
                };
                let expected = describe(expected, sample);
                let found = describe(peek.take(), sample);
                assert_eq!(found, expected, "round {round}, {sample}: {line}");
                match (found, unchanged) {
                    (Err(_), _) => {
                        failed += 1;
                        break;
                    }
                    (_, true) => same += 1,
                    _ => others += 1,
                }
            }
        }
        std::fs::remove_file(file).unwrap();
        assert!(
            same > 300 && others > 300 && failed > 20,
            "{same} {others} {failed}"
        );
    }
}
