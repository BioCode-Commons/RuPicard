//! Port of `picard/util/DbSnpBitSetUtil.java` (owner: U-VCFUTIL).

#![allow(non_snake_case)]

use super::{sequence_dictionary_utils::SequenceDictionaryUtils, variant_type::VariantType};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    vcf::{
        by_interval_list_variant_context_iterator::ByIntervalListVariantContextIterator,
        vcf_utils::open_variant_reader,
    },
};
use ruhtsjdk::htsjdk::{
    io::{HtsPath, IOPath},
    samtools::{
        SAMSequenceDictionary,
        util::{IntervalList, Log, ProgressLogger},
    },
    tribble::TribbleException,
    variant::{variantcontext::VariantContext, vcf::VCFReader},
};
use std::{collections::HashMap, error::Error, path::Path};

/// EnumSet.copyOf can recover the element type from an empty EnumSet.
/// A general collection must supply a first, non-null element.
#[derive(Clone, Copy, Debug)]
pub enum VariantTypes<'a> {
    EnumSet(&'a [VariantType]),
    Collection(&'a [Option<VariantType>]),
}

#[derive(Default, Debug)]
struct Selection {
    snps: bool,
    indels: bool,
}

impl Selection {
    fn copy_of(types: Option<VariantTypes<'_>>) -> NativeResult<Self> {
        let mut selection = Self::default();
        match types.ok_or("java.lang.NullPointerException: Cannot invoke \"java.util.Collection.isEmpty()\" because \"<parameter1>\" is null")? {
            VariantTypes::EnumSet(types) => {
                for &kind in types { selection.include(kind); }
            }
            VariantTypes::Collection(types) => {
                if types.is_empty() {
                    return Err("java.lang.IllegalArgumentException: Collection is empty".into());
                }
                for (i,kind) in types.iter().enumerate() {
                    let value=kind.ok_or(if i==0 {
                        "java.lang.NullPointerException: Cannot invoke \"java.lang.Enum.getDeclaringClass()\" because \"<parameter1>\" is null"
                    } else {
                        "java.lang.NullPointerException: Cannot invoke \"Object.getClass()\" because \"<parameter1>\" is null"
                    })?;
                    selection.include(value);
                }
            }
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

    fn matches(&self, record: &VariantContext) -> bool {
        (!self.snps && !self.indels)
            || (self.snps && record.isSNP())
            || (self.indels && record.isIndel())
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
            return Err(format!("java.lang.NegativeArraySizeException: nbits < 0: {size}").into());
        }
        Ok(Self {
            words: vec![0; (size as usize).div_ceil(64)],
            length: 0,
        })
    }

    fn check_index(pos: i32) -> NativeResult<()> {
        if pos < 0 {
            return Err(format!("java.lang.IndexOutOfBoundsException: bitIndex < 0: {pos}").into());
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
    sequence_to_bit_set: HashMap<String, Sites>,
}

#[derive(Debug)]
pub struct DbSnpBitSets {
    pub snps: DbSnpBitSetUtil,
    pub indels: DbSnpBitSetUtil,
}

type Dictionary<'a> = Option<&'a SAMSequenceDictionary>;
type OptionalLog<'a> = Option<Option<&'a Log>>;

fn path_uri(file: &Path) -> NativeResult<String> {
    let absolute = std::env::current_dir()?.join(file);
    let path = HtsPath::new(absolute.to_str().ok_or("Non-UTF8 file name")?)?;
    Ok(path.getURI().to_owned())
}

fn file_uri(file: Option<&Path>) -> NativeResult<String> {
    let file=file.ok_or("java.lang.NullPointerException: Cannot invoke \"java.io.File.toURI()\" because \"file\" is null")?;
    Ok(path_uri(file)?.replacen("file:///", "file:/", 1))
}

fn vcf_error(error: Box<dyn Error>) -> Box<dyn Error> {
    if let Some(cause) = error
        .downcast_ref::<std::io::Error>()
        .and_then(|e| e.get_ref())
        .and_then(|e| e.downcast_ref::<TribbleException>())
    {
        return cause.toString().into();
    }
    error
}

impl DbSnpBitSetUtil {
    fn new() -> Self {
        Self {
            sequence_to_bit_set: HashMap::new(),
        }
    }

    pub fn fromFile(file: Option<&Path>, dict: Dictionary<'_>) -> NativeResult<Self> {
        Self::fromFileWithTypes(file, dict, Some(VariantTypes::EnumSet(&[])))
    }

    pub fn fromPath(file: Option<&Path>, dict: Dictionary<'_>) -> NativeResult<Self> {
        Self::fromPathWithTypes(file, dict, Some(VariantTypes::EnumSet(&[])))
    }

    pub fn fromFileWithTypes(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<VariantTypes<'_>>,
    ) -> NativeResult<Self> {
        Self::fromFileWithIntervals(file, dict, types, None)
    }

    pub fn fromPathWithTypes(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<VariantTypes<'_>>,
    ) -> NativeResult<Self> {
        Self::fromPathWithIntervals(file, dict, types, None)
    }

    pub fn fromFileWithIntervals(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<VariantTypes<'_>>,
        intervals: Option<&IntervalList>,
    ) -> NativeResult<Self> {
        Self::fromFileWithLog(file, dict, types, intervals, Some(None))
    }

    pub fn fromPathWithIntervals(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<VariantTypes<'_>>,
        intervals: Option<&IntervalList>,
    ) -> NativeResult<Self> {
        Self::fromPathWithLog(file, dict, types, intervals, Some(None))
    }

    pub fn fromFileWithLog(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<VariantTypes<'_>>,
        intervals: Option<&IntervalList>,
        log: OptionalLog<'_>,
    ) -> NativeResult<Self> {
        let file=file.ok_or("java.lang.NullPointerException: Cannot invoke \"java.io.File.toPath()\" because \"dbSnpFile\" is null")?;
        Self::fromPathWithLog(Some(file), dict, types, intervals, log)
    }

    pub fn fromPathWithLog(
        file: Option<&Path>,
        dict: Dictionary<'_>,
        types: Option<VariantTypes<'_>>,
        intervals: Option<&IntervalList>,
        log: OptionalLog<'_>,
    ) -> NativeResult<Self> {
        let file = file.ok_or("java.lang.IllegalArgumentException: null dbSnpFile")?;
        let mut bitset = Self::new();
        let selection = Selection::copy_of(types)?;
        let raw = path_uri(file)?;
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
        let mut progress=log.ok_or("java.lang.NullPointerException: Cannot invoke \"java.util.Optional.map(java.util.function.Function)\" because \"log\" is null")?
            .map(|log|ProgressLogger::withNames(log.clone(),100_000,"Read","variants")).transpose()?;
        let raw=file.ok_or("java.lang.NullPointerException: Cannot invoke \"picard.nio.PicardHtsPath.toPath()\" because \"dbSnpFile\" is null")?;
        let spec = HtsPath::new(raw).map_err(|e| format!("{}: {e}", e.className()))?;
        let path = spec
            .toPath()
            .map_err(|e| format!("{}: {e}", e.className()))?;
        let mut reader = open_variant_reader(path, intervals.is_some()).map_err(|error| {
            // NIO's NoSuchFileException reports the path, while std::io
            // supplies the operating system message for the same failure.
            let error=vcf_error(error);
            if matches!(path.try_exists(), Ok(false)) {
                let description=error.to_string();
                if let Some((prefix,source))=description.rsplit_once(", for input source: ")
                    && let Some((class,_))=prefix.split_once(": Unable to parse header with error: ")
                {
                    return format!("{class}: Unable to parse header with error: {}, for input source: {source}",path.display()).into();
                }
            }
            error
        })?;
        let header_dict = reader
            .getFileHeader()
            .getSequenceDictionary()
            .map_err(|e| format!("{}: {e}", e.className()))?;
        let label = format!("DBSNP: {raw}");
        SequenceDictionaryUtils::assertSequenceDictionariesEqual(header_dict.as_ref(),&label,dict,"INPUT")
            .map_err(|_| format!("picard.PicardException: Sequence dictionary for ({label}) does not match sequence dictionary for (INPUT)"))?;

        let mut consume = |record: VariantContext| -> NativeResult<()> {
            let contig = record.getContig();
            for (bitset, selection) in targets.iter_mut() {
                // Picard creates a contig entry even for records excluded by
                // the type filter. This affects negative-position lookups.
                if !bitset.sequence_to_bit_set.contains_key(contig) {
                    let length=match dict {
                        None=>record.getEnd(),
                        Some(dict)=>dict.getSequence(contig)
                            .ok_or("java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMSequenceRecord.getSequenceLength()\" because the return value of \"htsjdk.samtools.SAMSequenceDictionary.getSequence(String)\" is null")?
                            .getSequenceLength(),
                    };
                    bitset
                        .sequence_to_bit_set
                        .insert(contig.to_owned(), Sites::new(length.wrapping_add(1))?);
                }
                if selection.matches(&record) {
                    bitset
                        .sequence_to_bit_set
                        .get_mut(contig)
                        .expect("initialized contig")
                        .set_range(record.getStart(), record.getEnd())?;
                }
            }
            if let Some(progress) = progress.as_mut() {
                progress.recordPosition(Some(contig), record.getStart());
            }
            Ok(())
        };
        if let Some(intervals) = intervals {
            let mut it = ByIntervalListVariantContextIterator::new(&mut reader, intervals)
                .map_err(vcf_error)?;
            while it.hasNext() {
                consume(it.next().map_err(vcf_error)?)?;
            }
        } else {
            let mut it = reader.iterator().map_err(|e| vcf_error(e.into()))?;
            for record in it.by_ref() {
                consume(record.map_err(|e| vcf_error(e.into()))?)?;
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
