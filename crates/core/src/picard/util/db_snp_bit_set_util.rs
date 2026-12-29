//! Port of `picard/util/DbSnpBitSetUtil.java` (owner: U-VCFUTIL).

#![allow(non_snake_case)]

use super::{sequence_dictionary_utils::SequenceDictionaryUtils, variant_type::VariantType};
use crate::helpers::{exceptions, progress::PositionLogger};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    vcf::{
        by_interval_list_variant_context_iterator::ByIntervalListVariantContextIterator,
        vcf_utils::open_variant_reader,
    },
};
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        SAMSequenceDictionary,
        util::{IntervalList, Locatable, Log, ProgressLogger, fast_hash::FastHashMap},
    },
    variant::{
        variantcontext::{VariantContext, VariantType as SiteType},
        vcf::{VCFFileReader, VCFReader, VCFSiteReader},
    },
};
use rupicard_jdk::java::io::file;
use std::path::Path;

#[derive(Default, Debug)]
struct Selection {
    snps: bool,
    indels: bool,
}

impl Selection {
    fn copy_of(types: Option<&[VariantType]>) -> NativeResult<Self> {
        let mut selection = Self::default();
        let types = types.ok_or_else(|| {
            exceptions::null(
                "Cannot invoke \"java.util.Collection.isEmpty()\" because \"<parameter1>\" is null",
            )
        })?;
        for &kind in types {
            selection.include(kind);
        }
        Ok(selection)
    }

    fn include(&mut self, kind: VariantType) {
        match kind {
            VariantType::SNP => self.snps = true,
            // Picard uses isIndel for both types, including when only one is requested.
            VariantType::insertion | VariantType::deletion => self.indels = true,
        }
    }

    fn matches(&self, kind: SiteType) -> bool {
        (!self.snps && !self.indels)
            || (self.snps && kind == SiteType::SNP)
            || (self.indels && kind == SiteType::INDEL)
    }
}

#[derive(Debug)]
struct Sites {
    words: Vec<u64>,
    length: i32,
}

impl Sites {
    fn new(size: i32) -> NativeResult<Self> {
        if size < 0 {
            return Err(exceptions::error(
                "java.lang.NegativeArraySizeException",
                format!("nbits < 0: {size}"),
            )
            .into());
        }
        Ok(Self {
            words: vec![0; (size as usize).div_ceil(64)],
            length: 0,
        })
    }

    fn check_index(pos: i32) -> NativeResult<()> {
        if pos < 0 {
            return Err(exceptions::error(
                "java.lang.IndexOutOfBoundsException",
                format!("bitIndex < 0: {pos}"),
            )
            .into());
        }
        Ok(())
    }

    fn set_range(&mut self, start: i32, end: i32) -> NativeResult<()> {
        if start > end {
            return Ok(());
        }
        Self::check_index(start)?;
        if end == i32::MAX {
            // Java increments the inclusive loop counter to MIN_VALUE and
            // attempts one more BitSet.set before it can leave the loop.
            return Self::check_index(i32::MIN);
        }
        let first = start as usize / 64;
        let last = end as usize / 64;
        if last >= self.words.len() {
            self.words.resize(last + 1, 0);
        }
        let from = u64::MAX << (start & 63);
        let through = u64::MAX >> (63 - (end & 63));
        if first == last {
            self.words[first] |= from & through;
        } else {
            self.words[first] |= from;
            self.words[first + 1..last].fill(u64::MAX);
            self.words[last] |= through;
        }
        self.length = self.length.max(end + 1);
        Ok(())
    }

    fn get(&self, pos: i32) -> NativeResult<bool> {
        Self::check_index(pos)?;
        Ok(self
            .words
            .get(pos as usize / 64)
            .is_some_and(|word| word & (1u64 << (pos & 63)) != 0))
    }
}

#[derive(Debug)]
pub struct DbSnpBitSetUtil {
    sequence_to_bit_set: FastHashMap<String, Sites>,
}

#[derive(Debug)]
pub struct DbSnpBitSets {
    pub snps: DbSnpBitSetUtil,
    pub indels: DbSnpBitSetUtil,
}

type Dictionary<'a> = Option<&'a SAMSequenceDictionary>;
type OptionalLog<'a> = Option<Option<&'a Log>>;

fn file_uri(file: Option<&Path>) -> NativeResult<String> {
    let file = file.ok_or_else(|| {
        exceptions::error(
            "java.lang.NullPointerException",
            "Cannot invoke \"java.io.File.toURI()\" because \"file\" is null",
        )
    })?;
    Ok(file::file_uri(file)?)
}

impl DbSnpBitSetUtil {
    fn new() -> Self {
        Self {
            sequence_to_bit_set: FastHashMap::default(),
        }
    }

    pub fn fromFile(file: Option<&Path>, dict: Dictionary<'_>) -> NativeResult<Self> {
        Self::fromFileWithTypes(file, dict, Some(&[]))
    }

    pub fn fromPath(file: Option<&Path>, dict: Dictionary<'_>) -> NativeResult<Self> {
        Self::fromPathWithTypes(file, dict, Some(&[]))
    }

    pub fn fromFileWithTypes(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<&[VariantType]>,
    ) -> NativeResult<Self> {
        Self::fromFileWithIntervals(file, dict, types, None)
    }

    pub fn fromPathWithTypes(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<&[VariantType]>,
    ) -> NativeResult<Self> {
        Self::fromPathWithIntervals(file, dict, types, None)
    }

    pub fn fromFileWithIntervals(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<&[VariantType]>,
        intervals: Option<&IntervalList>,
    ) -> NativeResult<Self> {
        Self::fromFileWithLog(file, dict, types, intervals, Some(None))
    }

    pub fn fromPathWithIntervals(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<&[VariantType]>,
        intervals: Option<&IntervalList>,
    ) -> NativeResult<Self> {
        Self::fromPathWithLog(file, dict, types, intervals, Some(None))
    }

    pub fn fromFileWithLog(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<&[VariantType]>,
        intervals: Option<&IntervalList>,
        log: OptionalLog<'_>,
    ) -> NativeResult<Self> {
        let file = file.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"java.io.File.toPath()\" because \"dbSnpFile\" is null",
            )
        })?;
        Self::fromPathWithLog(Some(file), dict, types, intervals, log)
    }

    pub fn fromPathWithLog(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<&[VariantType]>,
        intervals: Option<&IntervalList>,
        log: OptionalLog<'_>,
    ) -> NativeResult<Self> {
        let file = file.ok_or_else(|| {
            exceptions::error("java.lang.IllegalArgumentException", "null dbSnpFile")
        })?;
        let mut bitset = Self::new();
        let selection = Selection::copy_of(types)?;
        let raw = file::path_uri(&IOUtil::filePath(file))?;
        Self::loadVcf(
            Some(&raw),
            dict,
            &mut [(&mut bitset, selection)],
            intervals,
            log,
        )?;
        Ok(bitset)
    }

    pub fn createSnpAndIndelBitSets(
        file: Option<&Path>,
        dict: Dictionary<'_>,
    ) -> NativeResult<DbSnpBitSets> {
        Self::createSnpAndIndelBitSetsWithIntervals(file, dict, None)
    }

    pub fn createSnpAndIndelBitSetsWithIntervals(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        intervals: Option<&IntervalList>,
    ) -> NativeResult<DbSnpBitSets> {
        Self::createSnpAndIndelBitSetsFromPath(Some(&file_uri(file)?), dict, intervals)
    }

    pub fn createSnpAndIndelBitSetsFromPath(
        file: Option<&str>,
        dict: Dictionary<'_>,
        intervals: Option<&IntervalList>,
    ) -> NativeResult<DbSnpBitSets> {
        Self::createSnpAndIndelBitSetsFromPathWithLog(file, dict, intervals, Some(None))
    }

    pub fn createSnpAndIndelBitSetsWithLog(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        intervals: Option<&IntervalList>,
        log: OptionalLog<'_>,
    ) -> NativeResult<DbSnpBitSets> {
        Self::createSnpAndIndelBitSetsFromPathWithLog(Some(&file_uri(file)?), dict, intervals, log)
    }

    pub fn createSnpAndIndelBitSetsFromPathWithLog(
        file: Option<&str>,
        dict: Dictionary<'_>,
        intervals: Option<&IntervalList>,
        log: OptionalLog<'_>,
    ) -> NativeResult<DbSnpBitSets> {
        let mut snps = Self::new();
        let mut indels = Self::new();
        Self::loadVcf(
            file,
            dict,
            &mut [
                (
                    &mut snps,
                    Selection {
                        snps: true,
                        indels: false,
                    },
                ),
                (
                    &mut indels,
                    Selection {
                        snps: false,
                        indels: true,
                    },
                ),
            ],
            intervals,
            log,
        )?;
        Ok(DbSnpBitSets { snps, indels })
    }

    fn loadVcf(
        file: Option<&str>,
        dict: Dictionary<'_>,
        targets: &mut [(&mut Self, Selection)],
        intervals: Option<&IntervalList>,
        log: OptionalLog<'_>,
    ) -> NativeResult<()> {
        let mut progress=log.ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"java.util.Optional.map(java.util.function.Function)\" because \"log\" is null"))?
            .map(|log|ProgressLogger::withNames(log.clone(),100_000,"Read","variants")).transpose()?
            .map(|logger|PositionLogger::new(logger.withoutLog()));
        let raw = file.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "Cannot invoke \"picard.nio.PicardHtsPath.toPath()\" because \"dbSnpFile\" is null",
            )
        })?;
        let spec = HtsPath::new(raw)?;
        let path = spec.toPath()?;
        let mut reader = open_variant_reader(path, intervals.is_some())?;
        let header_dict = reader.getFileHeader().getSequenceDictionary()?;
        let label = format!("DBSNP: {raw}");
        SequenceDictionaryUtils::assertSequenceDictionariesEqual(
            header_dict.as_ref(),
            &label,
            dict,
            "INPUT",
        )?;

        let mut consume = |contig: &str,
                           start: i32,
                           end: i32,
                           kind: SiteType|
         -> NativeResult<()> {
            for (bitset, selection) in targets.iter_mut() {
                // Picard creates a contig entry even for records excluded by
                // the type filter. This affects negative-position lookups.
                if !bitset.sequence_to_bit_set.contains_key(contig) {
                    let length=match dict {
                        None=>end,
                        Some(dict)=>dict.getSequence(contig)
                            .ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because the return value of \"htsjdk.samtools.SAMSequenceDictionary.getSequence(String)\" is null"))?
                            .getSequenceLength(),
                    };
                    bitset
                        .sequence_to_bit_set
                        .insert(contig.to_owned(), Sites::new(length.wrapping_add(1))?);
                }
                if selection.matches(kind) {
                    bitset
                        .sequence_to_bit_set
                        .get_mut(contig)
                        .expect("initialized contig")
                        .set_range(start, end)?;
                }
            }
            if let Some(progress) = progress.as_mut() {
                progress.recordPosition(Some(contig), start);
            }
            Ok(())
        };
        let mut consume_record = |record: VariantContext| {
            let kind = record.getType();
            consume(record.getContig(), record.getStart(), record.getEnd(), kind)
        };
        if let Some(intervals) = intervals {
            let mut it = ByIntervalListVariantContextIterator::new(&mut reader, intervals)?;
            while it.hasNext() {
                consume_record(it.next()?)?;
            }
        } else if path.is_file() && !VCFFileReader::isBCF(path) {
            // The site reader gives the place and type of each record that the reader above
            // would give, and the same error where that fails.
            let mut sites = VCFSiteReader::new(path)?;
            let mut it = sites.iterator()?;
            for site in it.by_ref() {
                let site = site?;
                let contig = site.getContig().unwrap_or_default();
                consume(contig, site.getStart(), site.getEnd(), site.getType())?;
            }
        } else {
            let mut it = reader.iterator()?;
            for record in it.by_ref() {
                consume_record(record?)?;
            }
        }
        reader.close()?;
        Ok(())
    }

    pub fn isDbSnpSite(&self, sequence_name: Option<&str>, pos: i32) -> NativeResult<bool> {
        let Some(bits) = sequence_name.and_then(|name| self.sequence_to_bit_set.get(name)) else {
            return Ok(false);
        };
        Ok(pos <= bits.length && bits.get(pos)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::uncaught::describe;

    #[test]
    fn a_file_of_sites_that_cannot_be_read_names_the_reason() {
        let read = |path: &Path| {
            let error = DbSnpBitSetUtil::fromFile(Some(path), None).err().unwrap();
            describe(&*error)
        };
        let class = "htsjdk.tribble.TribbleException$MalformedFeatureFile";
        let header = "Unable to parse header with error";
        let missing = format!(
            "{class}: {header}: /none/x.vcf, for input source: file:///none/x.vcf\n\
             Caused by: java.nio.file.NoSuchFileException: /none/x.vcf"
        );
        assert_eq!(read(Path::new("/none/x.vcf")), missing);
        let folder = std::env::temp_dir();
        let reason = "java.io.IOException: Is a directory";
        let directory = format!(
            "{class}: {header}: {reason}, for input source: file://{}/\n\
             Caused by: htsjdk.samtools.util.RuntimeIOException: {reason}\nCaused by: {reason}",
            folder.display().to_string().trim_end_matches('/')
        );
        assert_eq!(read(&folder), directory);
    }
}
