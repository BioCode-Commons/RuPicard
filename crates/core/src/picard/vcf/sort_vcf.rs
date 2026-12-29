//! Port of picard/vcf/SortVcf.java (owner: T05).

use crate::helpers::paths::absolute_path;
use crate::helpers::progress::position_logger;
use crate::helpers::{exceptions, lifecycle};
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, local_path};
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary, SamReaderFactory, ValidationStringency,
        util::{IOUtil, SortingCollection, SortingError, fast_hash::FastHashMap},
    },
    variant::{
        variantcontext::{
            VariantContext,
            writer::{Options, VariantContextWriterBuilder},
        },
        vcf::{VCFFileReader, VCFHeader, VCFHeaderLineError, VCFReader, VCFRecordCodec, VCFUtils},
    },
};
use std::{
    fs,
    path::PathBuf,
    sync::{Arc, Mutex},
};

pub struct SortVcf {
    pub create_index: bool,
    pub reference_sequence: Option<String>,
}

impl Default for SortVcf {
    fn default() -> Self {
        Self::new()
    }
}

type Compare = Box<dyn Fn(&VariantContext, &VariantContext) -> i32 + Send + Sync>;

/// The variants of a command that sorts them. The comparator of a `SortingCollection` cannot return
/// an error: `checked` reports a contig that the header lacks at the operation that first compares
/// it, including a spill or a merge.
pub(super) struct Sorter {
    pub records: SortingCollection<VariantContext, VCFRecordCodec, Compare>,
    failure: Arc<Mutex<Option<VCFHeaderLineError>>>,
}

fn checked<T>(
    failure: &Mutex<Option<VCFHeaderLineError>>,
    result: Result<T, SortingError>,
) -> NativeResult<T> {
    if let Some(error) = failure.lock().unwrap().take() {
        return Err(error.into());
    }
    Ok(result?)
}

impl Sorter {
    // Equivalence: EQP-SORT-USERS
    pub fn new(
        header: &Arc<VCFHeader>,
        allow_missing: bool,
        max_records: Option<i32>,
        tmp_dirs: &[String],
    ) -> NativeResult<Self> {
        let codec = VCFRecordCodec::withMissingFields(Arc::clone(header), allow_missing)?;
        let order = header.getVCFRecordComparator()?;
        let failure = Arc::new(Mutex::new(None));
        let reported = Arc::clone(&failure);
        // Equal starts remain equal. Stable in-memory runs and the spill
        // reader's run-number tie breaker preserve insertion order.
        let compare: Compare = Box::new(move |a, b| {
            order.compareOr(a, b, |error| {
                reported.lock().unwrap().get_or_insert(error);
            })
        });
        let directories = if tmp_dirs.is_empty() {
            vec![IOUtil::getDefaultTmpDir()]
        } else {
            tmp_dirs.iter().map(PathBuf::from).collect()
        };
        for directory in &directories {
            // Picard defers a directory creation error until a spill needs it.
            let _ = fs::create_dir_all(directory);
        }
        let null = r#"Cannot invoke "java.lang.Integer.intValue()" because "this.MAX_RECORDS_IN_RAM" is null"#;
        let max_records = max_records.ok_or_else(|| exceptions::null(null))?;
        let records =
            SortingCollection::newInstanceFromPaths(codec, compare, max_records, directories)?
                // The difference of two starts overflows only if one is negative.
                .withJava17RunSortIf(|v| v.getStart() < 0);
        Ok(Self { records, failure })
    }
    pub fn checked<T>(&self, result: Result<T, SortingError>) -> NativeResult<T> {
        checked(&self.failure, result)
    }
    pub fn add(&mut self, record: VariantContext) -> NativeResult<()> {
        let added = self.records.add(record);
        self.checked(added)
    }
    /// Can spill the final run or sort the records in memory.
    pub fn iterator(
        &mut self,
    ) -> NativeResult<impl Iterator<Item = NativeResult<VariantContext>> + '_> {
        let Self { records, failure } = self;
        let rows = checked(failure, records.iterator())?;
        Ok(rows.map(|row| checked(failure, row)))
    }
}

#[allow(non_snake_case)]
impl SortVcf {
    pub fn new() -> Self {
        Self {
            create_index: true,
            reference_sequence: None,
        }
    }

    pub fn doWork(
        &self,
        inputs: &[String],
        output: &str,
        dict: Option<&str>,
        max_records: i32,
        tmp_dirs: &[String],
    ) -> NativeResult<i32> {
        let paths: Vec<_> = inputs.iter().map(String::as_str).chain(dict).collect();
        check_files(&paths, None)?;
        let dictionary = if let Some(path) = dict {
            let reference = self
                .reference_sequence
                .as_deref()
                .map(local_path)
                .transpose()?;
            let header = SamReaderFactory::makeDefault()
                .referenceSequenceNullable(
                    crate::helpers::hts_records::absolute_reference(reference.as_deref())?
                        .as_deref(),
                )?
                .getFileHeader(path)?;
            Some(header.getSequenceDictionary().clone())
        } else {
            None
        };

        let mut samples = Vec::new();
        let (readers, mut headers) =
            Self::collectFileReadersAndHeaders(inputs, &mut samples, dictionary)?;
        let merged = VCFUtils::smartMergeHeaders(&mut headers, false)?;
        let header = Arc::new(VCFHeader::fromMetaDataAndSamples(merged, samples)?);
        let sorted = Self::sortInputs(readers, &header, max_records, tmp_dirs)?;
        // All inputs were read, so OUTPUT may be one of them.
        self.writeSortedOutput(output, &header, sorted)?;
        Ok(0)
    }

    fn collectFileReadersAndHeaders(
        inputs: &[String],
        samples: &mut Vec<String>,
        mut dictionary: Option<SAMSequenceDictionary>,
    ) -> NativeResult<(Vec<VCFFileReader>, Vec<VCFHeader>)> {
        let mut readers = Vec::with_capacity(inputs.len());
        let mut headers = Vec::with_capacity(inputs.len());
        for path in inputs {
            let reader = super::vcf_format_converter::open_variant_reader(path, false)?;
            let mut header = reader.getFileHeader().clone();
            if let Some(current) = header.getSequenceDictionary()?.filter(|d| !d.isEmpty()) {
                if let Some(expected) = &dictionary {
                    expected.assertSameDictionary(&current).map_err(|message| {
                        let cause = exceptions::error("java.lang.AssertionError", message);
                        let message = cause.to_string();
                        exceptions::caused(exceptions::illegal_argument(message), cause)
                    })?;
                } else {
                    dictionary = Some(current);
                }
            } else if let Some(expected) = &dictionary {
                header.setSequenceDictionary(expected)?;
            } else {
                return Err(exceptions::error("java.lang.IllegalArgumentException", format!("Sequence dictionary was missing or empty for the VCF: {} Please add a sequence dictionary to this VCF or specify SEQUENCE_DICTIONARY.", absolute_path(path.as_ref()).display())).into());
            }

            // Picard uses sorted sample names here, and an empty first list
            // can still be populated by a later input.
            let names = header.getSampleNamesInOrder().unwrap_or_default();
            if samples.is_empty() {
                samples.extend_from_slice(names);
            } else if samples.as_slice() != names {
                return Err(exceptions::error(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "Input file {} has sample names that don't match the other files.",
                        absolute_path(path.as_ref()).display()
                    ),
                )
                .into());
            }
            readers.push(reader);
            headers.push(header);
        }
        Ok((readers, headers))
    }

    // Equivalence: EQP-SORT-USERS
    fn sortInputs(
        readers: Vec<VCFFileReader>,
        header: &Arc<VCFHeader>,
        max_records: i32,
        tmp_dirs: &[String],
    ) -> NativeResult<Sorter> {
        let allow_missing =
            SamReaderFactory::makeDefault().validationStringency() != ValidationStringency::STRICT;
        let mut sorter = Sorter::new(header, allow_missing, Some(max_records), tmp_dirs)?;
        // Use the indices of the very same contig lines as the comparator.
        // Sorting compact keys avoids moving whole contexts and looking up
        // both contigs at every comparison. A missing contig must still fail
        // at its first comparison, so decline the entire run in that case.
        let indices: FastHashMap<_, _> = header
            .getContigLines()
            .into_iter()
            .map(|line| (line.getID().to_owned(), line.getContigIndex()))
            .collect();
        sorter.records.sort_runs_by_key(move |v| {
            let start = v.getStart();
            let index = *indices.get(v.getContig())?;
            (start >= 0).then_some((index, start))
        });
        let log = lifecycle::log("SortVcf");
        let mut progress = position_logger("SortVcf", 25_000, "read", "records");
        for (index, mut reader) in readers.into_iter().enumerate() {
            log.infoLazy(|| format!("Reading entries from input file {}", index + 1));
            for row in reader.streamingIterator()? {
                let context = row?;
                let place = progress.place(&context);
                sorter.add(context)?;
                place.record();
            }
            reader.close()?;
        }
        Ok(sorter)
    }

    fn writeSortedOutput(
        &self,
        output: &str,
        header: &VCFHeader,
        mut sorter: Sorter,
    ) -> NativeResult<()> {
        // Only the spill codec inherits lenient validation. The final
        // writer receives an explicit option set containing at most INDEX.
        let options = self.create_index.then_some(Options::INDEX_ON_THE_FLY);
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setReferenceDictionary(header.getSequenceDictionary()?)
            .setOptions(options)
            .setOutputFile(output)?;
        let mut writer = builder.build()?;
        writer.writeHeader(header)?;
        // Java sorts only after opening the output and writing its header.
        let rows = sorter.iterator()?;
        let mut progress = position_logger("SortVcf", 25_000, "wrote", "records");
        for row in rows {
            let context = row?;
            let place = progress.place(&context);
            writer.add(context)?;
            place.record();
        }
        writer.close()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn different_dictionaries_fail_an_assertion() -> NativeResult<()> {
        let paths = ["z", "a"].map(|contig| {
            let name = format!("rupicard-sort-vcf-{contig}-{}.vcf", std::process::id());
            (contig, std::env::temp_dir().join(name))
        });
        for (contig, path) in &paths {
            let version = "##fileformat=VCFv4.2";
            let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";
            fs::write(
                path,
                format!("{version}\n##contig=<ID={contig},length=9>\n{columns}\n"),
            )?;
        }
        let names = paths.each_ref().map(|(_, path)| path.display().to_string());
        let read = SortVcf::collectFileReadersAndHeaders(&names, &mut Vec::new(), None);
        let text = crate::helpers::uncaught::describe(&*read.err().unwrap());
        for (_, path) in &paths {
            fs::remove_file(path)?;
        }
        let assertion = "java.lang.AssertionError: SAM dictionaries are not the same: ";
        let (message, cause) = text.split_once("\nCaused by: ").unwrap();
        assert!(cause.starts_with(assertion), "{cause}");
        assert_eq!(
            message,
            format!("java.lang.IllegalArgumentException: {cause}")
        );
        Ok(())
    }

    #[test]
    fn sort_keys_follow_header_order_and_keep_ties_across_spills() -> NativeResult<()> {
        let dir = std::env::temp_dir().join(format!("rupicard-sort-vcf-{}", std::process::id()));
        fs::create_dir(&dir)?;
        let input = dir.join("input.vcf");
        let output = dir.join("output.vcf");
        let header = "##fileformat=VCFv4.2\n##contig=<ID=z,length=100>\n##contig=<ID=a,length=100>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let mut text = header.to_owned();
        for (id, (contig, start)) in [("a", 1), ("z", 2), ("z", 2), ("z", 1)].iter().enumerate() {
            text.push_str(&format!("{contig}\t{start}\t{id}\tA\tC\t.\tPASS\t.\n"));
        }
        fs::write(&input, text)?;
        let tool = SortVcf {
            create_index: false,
            ..Default::default()
        };
        let sort = |limit| {
            tool.doWork(
                &[input.display().to_string()],
                output.to_str().unwrap(),
                None,
                limit,
                &[dir.display().to_string()],
            )
        };
        for limit in [2, 4] {
            sort(limit)?;
            let vcf = fs::read_to_string(&output)?;
            let ids: Vec<_> = vcf
                .lines()
                .filter(|l| !l.starts_with('#'))
                .map(|l| l.split('\t').nth(2).unwrap())
                .collect();
            assert_eq!(ids, ["3", "1", "2", "0"]);
        }
        // No comparison occurs for a singleton, even with a missing contig.
        let unknown = format!("{header}x\t1\t.\tA\tC\t.\tPASS\t.\n");
        fs::write(&input, &unknown)?;
        sort(4)?;
        fs::write(&input, format!("{unknown}a\t1\t.\tA\tC\t.\tPASS\t.\n"))?;
        assert!(
            sort(4)
                .unwrap_err()
                .to_string()
                .contains("java.lang.Integer.intValue()")
        );
        fs::remove_dir_all(dir)?;
        Ok(())
    }

    /// From 8,193 records the order of equal records asks the comparator again, after it has
    /// failed. `sort_by` may panic if the answers contradict each other.
    #[test]
    fn an_unknown_contig_ends_a_long_sort_with_an_exception() -> NativeResult<()> {
        let dir = std::env::temp_dir().join(format!("rupicard-sort-long-{}", std::process::id()));
        fs::create_dir(&dir)?;
        let input = dir.join("input.vcf");
        let output = dir.join("output.vcf");
        let header = "##fileformat=VCFv4.2\n##contig=<ID=z,length=99999>\n##contig=<ID=a,length=99999>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        let tool = SortVcf {
            create_index: false,
            ..Default::default()
        };
        const ROWS: u32 = 12_000;
        for unknown in [&[ROWS / 2][..], &[ROWS / 3, ROWS / 2], &[ROWS - 1]] {
            let mut text = header.to_owned();
            let mut random = 1u32;
            for i in 0..ROWS {
                random = random.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                let contig = match unknown.contains(&i) {
                    true => "q",
                    false => ["z", "a"][(random >> 31) as usize],
                };
                let position = 1 + (random >> 8) % 99_999;
                text.push_str(&format!("{contig}\t{position}\t.\tA\tC\t.\tPASS\t.\n"));
            }
            fs::write(&input, text)?;
            // In memory, and in a run that goes to a file
            for limit in [500_000, 10_000] {
                let error = tool.doWork(
                    &[input.display().to_string()],
                    output.to_str().unwrap(),
                    None,
                    limit,
                    &[dir.display().to_string()],
                );
                let error = crate::helpers::uncaught::describe(&*error.unwrap_err());
                let expected = "java.lang.NullPointerException: Cannot invoke \"java.lang.Integer.intValue()\"";
                assert!(error.starts_with(expected), "{error}");
            }
        }
        fs::remove_dir_all(dir)?;
        Ok(())
    }
}
