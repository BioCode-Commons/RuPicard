//! Port of picard/vcf/MendelianViolations/FindMendelianViolations.java (owner T28).
#![allow(non_snake_case)]

use super::{
    mendelian_violation_detector::{DetectorResult, MendelianViolationDetector as Detector},
    mendelian_violation_metrics::MendelianViolationMetrics as Metric,
};
use crate::picard::{
    cmdline::command_line_program::{NativeResult, check_files},
    pedigree::ped_file::PedFile,
    vcf::{
        accumulate_variant_calling_metrics::SampleMap,
        collect_variant_calling_metrics::write_metrics,
        processor::variant_processor::Builder,
        vcf_format_converter::{VariantOutput, open_variant_reader},
    },
};
use ruhtsjdk::htsjdk::{
    samtools::{
        metrics::MetricsFile,
        util::{IOUtil, Interval, Log, ProgressLogger},
    },
    variant::{
        variantcontext::writer::{Options, VariantContextWriterBuilder},
        vcf::{
            VCFHeader, VCFHeaderLineCount, VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFReader,
        },
    },
};
use std::{
    cell::OnceCell,
    collections::{BTreeMap, HashSet},
    path::Path,
    rc::Rc,
    sync::{Arc, Mutex},
};

const CLASS: &str = "picard.vcf.MendelianViolations.FindMendelianViolations";

pub struct FindMendelianViolations {
    pub input: String,
    pub trios: String,
    pub output: String,
    pub vcf_dir: Option<String>,
    pub min_gq: i32,
    pub min_dp: i32,
    pub min_het_fraction: f64,
    pub skip: Vec<String>,
    pub male: Vec<String>,
    pub female: Vec<String>,
    pub par: Vec<String>,
    pub thread_count: i32,
    pub tab_mode: bool,
    pub headers: MetricsFile<i32>,
}

// These are initialized on the calling thread when the executor constructs
// its first accumulator. In particular, an invalid thread count or a missing
// VCF index can fail before the first PED row or PAR interval is parsed.
struct Inputs {
    pedigree: PedFile,
    header: VCFHeader,
    intervals: Vec<Interval>,
    logger: Arc<Mutex<ProgressLogger>>,
}

impl FindMendelianViolations {
    pub const CHROMOSOMES: [(&'static str, &'static [&'static str]); 4] = [
        ("SKIP_CHROMS", &["MT", "chrM"]),
        ("MALE_CHROMS", &["Y", "chrY"]),
        ("FEMALE_CHROMS", &["X", "chrX"]),
        (
            "PSEUDO_AUTOSOMAL_REGIONS",
            &[
                "X:60001-2699520",
                "X:154931044-155260560",
                "chrX:10001-2781479",
                "chrX:155701383-156030895",
            ],
        ),
    ];

    // CollectionUtil.makeSet creates an empty HashSet then adds each string.
    // The resulting order is visible in both styles of metrics command lines.
    pub fn ordered_values(values: &[String]) -> Vec<String> {
        let mut members = SampleMap::new();
        for value in values {
            members.get_or_insert_str(value, || value.clone());
        }
        members.into_values().collect()
    }

    fn parseIntervalLists(raw: &[String]) -> NativeResult<Vec<Interval>> {
        fn parts(raw: &str, delimiter: char) -> Vec<&str> {
            let mut fields = raw.split(delimiter).collect::<Vec<_>>();
            if !raw.is_empty() {
                while fields.last() == Some(&"") {
                    fields.pop();
                }
            }
            fields
        }
        fn at<'a>(v: &[&'a str], index: usize) -> NativeResult<&'a str> {
            v.get(index).copied().ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",v.len()).into())
        }
        fn number(raw: &str) -> NativeResult<i32> {
            use rupicard_jdk::java::lang::{integer::parseInt, j_str::JStr};
            Ok(parseInt(&JStr::from(raw))?)
        }
        let mut seen = HashSet::new();
        let mut intervals = Vec::new();
        for par in raw {
            let chr = parts(par, ':');
            let pos = parts(at(&chr, 1)?, '-');
            let (contig, start, end) = (at(&chr, 0)?, number(at(&pos, 0)?)?, number(at(&pos, 1)?)?);
            if seen.insert((contig, start, end)) {
                intervals.push(Interval::new(contig, start, end));
            }
        }
        Ok(intervals)
    }

    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let overlap = self
            .female
            .iter()
            .filter(|v| self.male.contains(v))
            .cloned()
            .collect::<Vec<_>>();
        (!overlap.is_empty()).then(||vec![format!("The following chromosomes were listed as both male and female sex chromosomes: [{}]",overlap.join(", "))])
    }

    pub fn doWork(self) -> NativeResult<i32> {
        if let Some(errors) = self.customCommandLineValidation() {
            return Err(errors.join("\n").into());
        }
        check_files(&[&self.input, &self.trios], Some(&self.output))?;
        if let Some(dir) = &self.vcf_dir {
            IOUtil::assertDirectoryIsWritable(dir)?;
        }
        let job = Rc::new(self);
        let inputs = Rc::new(OnceCell::new());
        let mut builder = Builder::<Detector, DetectorResult>::generatingAccumulatorsBy({
            let job = Rc::clone(&job);
            let inputs = Rc::clone(&inputs);
            move || job.buildDetector(&inputs)
        });
        let mut result = builder
            .withInput([&job.input])?
            .combiningResultsBy(DetectorResult::merge)?
            .multithreadingBy(job.thread_count)?
            .build()?
            .process()?;
        let rows = result.metrics().iter_mut().map(|m| {
            m.calculateDerivedFields();
            m.as_metric()
        });
        write_metrics(&job.headers, &job.output, rows)?;
        job.writeAllViolations(inputs.get().ok_or("Missing trio data")?, &mut result)?;
        Ok(0)
    }

    fn writeAllViolations(&self, inputs: &Inputs, result: &mut DetectorResult) -> NativeResult<()> {
        let Some(dir) = self.vcf_dir.as_deref() else {
            return Ok(());
        };
        let _comparator = inputs.header.getVCFRecordComparator()?;
        let contigs = inputs
            .header
            .getContigLines()
            .into_iter()
            .map(|l| (l.getID(), l.getContigIndex()))
            .collect::<std::collections::HashMap<_, _>>();
        let mut lines = inputs.header.getMetaDataInInputOrder();
        for line in [
            VCFInfoHeaderLine::new(
                Detector::MENDELIAN_VIOLATION_KEY,
                1,
                Type::String,
                "Type of mendelian violation.",
            )?,
            VCFInfoHeaderLine::new(
                Detector::ORIGINAL_AC,
                VCFHeaderLineCount::A,
                Type::Integer,
                "Original AC",
            )?,
            VCFInfoHeaderLine::new(
                Detector::ORIGINAL_AF,
                VCFHeaderLineCount::A,
                Type::Float,
                "Original AF",
            )?,
            VCFInfoHeaderLine::new(Detector::ORIGINAL_AN, 1, Type::Integer, "Original AN")?,
        ] {
            let item = line.into();
            if !lines.contains(&item) {
                lines.push(item);
            }
        }
        // Picard also writes a file for each filtered trio. Families shared
        // by several children are deliberately reopened on each iteration.
        for trio in inputs.pedigree.values() {
            let family = trio.getFamilyId();
            let file = Path::new(dir).join(IOUtil::makeFileNameSafe(&format!("{family}.vcf")));
            let path = file.to_str().ok_or("Non-UTF8 family name")?;
            let mut builder = VariantContextWriterBuilder::new();
            builder
                .setOutputFile(path)?
                .unsetOption(Options::INDEX_ON_THE_FLY);
            let mut writer = VariantOutput::build(&mut builder, path)?;
            let samples = vec![trio.mother.clone(), trio.father.clone(), trio.child.clone()];
            let header = VCFHeader::fromMetaDataAndSamples(lines.clone(), samples)?;
            // TreeSet uses the VCF comparator's contig index and start only.
            // Preserve its first entry for ties instead of replacing it.
            let mut ordered = BTreeMap::new();
            for vc in result.violations().get(family).iter() {
                let index = *contigs
                    .get(vc.getContig())
                    .ok_or("java.lang.NullPointerException: Missing contig index")?;
                ordered.entry((index, vc.getStart())).or_insert(vc);
            }
            writer.writeHeader(&header)?;
            for vc in ordered.into_values() {
                writer.add(vc.clone())?;
            }
            writer.close()?;
        }
        Ok(())
    }

    fn buildDetector(&self, lazy: &OnceCell<Inputs>) -> NativeResult<Detector> {
        if lazy.get().is_none() {
            let pedigree = PedFile::fromFile(&self.trios, self.tab_mode)?;
            let mut reader = open_variant_reader(&self.input, true)?;
            let header = reader.getFileHeader().clone();
            reader.close()?;
            let intervals = Self::parseIntervalLists(&self.par)?;
            let logger = Arc::new(Mutex::new(ProgressLogger::withVerb(
                Log::getInstance(CLASS),
                10000,
                "variants analyzed",
            )?));
            let _ = lazy.set(Inputs {
                pedigree,
                header,
                intervals,
                logger,
            });
        }
        let inputs = lazy.get().ok_or("Missing trio data")?;
        let trios = Self::generateTrioMetricsBase(inputs);
        Ok(Detector::new(
            self.skip.iter().cloned().collect(),
            self.male.iter().cloned().collect(),
            self.female.iter().cloned().collect(),
            self.min_het_fraction,
            self.min_gq,
            self.min_dp,
            trios,
            inputs.intervals.clone(),
            Arc::clone(&inputs.logger),
        ))
    }

    fn generateTrioMetricsBase(inputs: &Inputs) -> Vec<Metric> {
        let samples = inputs
            .header
            .getSampleNamesInOrder()
            .unwrap_or_default()
            .iter()
            .map(String::as_str)
            .collect::<HashSet<_>>();
        inputs
            .pedigree
            .values()
            .filter_map(|trio| {
                let missing = [
                    trio.getMaternalId(),
                    trio.getPaternalId(),
                    trio.getIndividualId(),
                ]
                .into_iter()
                .filter(|id| !samples.contains(id))
                .collect::<Vec<_>>();
                if !missing.is_empty() {
                    eprintln!(
                        "Removing trio due to the following missing samples in VCF: [{}]",
                        missing.join(", ")
                    );
                    return None;
                }
                Some(Metric {
                    MOTHER: Some(trio.mother.clone()),
                    FATHER: Some(trio.father.clone()),
                    OFFSPRING: Some(trio.child.clone()),
                    FAMILY_ID: Some(trio.family.clone()),
                    OFFSPRING_SEX: Some(trio.getSex()),
                    ..Metric::default()
                })
            })
            .collect()
    }
}
