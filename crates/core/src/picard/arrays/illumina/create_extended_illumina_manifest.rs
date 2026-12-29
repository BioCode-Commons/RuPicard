//! Port of picard.arrays.illumina.CreateExtendedIlluminaManifest.
#![allow(non_snake_case)]

use super::{
    build37_extended_illumina_manifest::Build37ExtendedIlluminaManifest as Header,
    build37_extended_illumina_manifest_record::{
        Build37ExtendedIlluminaManifestRecord as Record, Flag,
    },
    build37_extended_illumina_manifest_record_creator::Build37ExtendedIlluminaManifestRecordCreator as Creator,
    illumina_manifest::IlluminaManifest,
    infinium_egt_file::InfiniumEGTFile,
};
use crate::helpers::lifecycle;
use crate::helpers::progress::position_logger;
const CLASS: &str = "CreateExtendedIlluminaManifest";
use crate::helpers::{
    exceptions::caused,
    exceptions::{self, picard_error},
};
use crate::picard::{
    cmdline::command_line_program::NativeResult,
    vcf::by_interval_list_variant_context_iterator::ByIntervalListVariantContextIterator,
};
use ruhtsjdk::htsjdk::{
    samtools::{
        reference::ReferenceSequenceFileFactory,
        util::{IOUtil, Interval, IntervalList},
    },
    tribble::{TribbleException, annotation::Strand},
    variant::{utils::SAMSequenceDictionaryExtractor, vcf::VCFFileReader},
};
use rupicard_jdk::java::io::file::absolute;
use rupicard_jdk::java::util::date::now_string;
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fs::File,
    io::{BufWriter, Write},
    path::Path,
};

pub struct ReferenceArgumentCollection<'a>(&'a str);
impl<'a> ReferenceArgumentCollection<'a> {
    pub fn getReferenceFile(&self) -> &'a str {
        self.0
    }
}

pub struct CreateExtendedIlluminaManifest<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub report: &'a str,
    pub reference: ReferenceArgumentCollection<'a>,
    pub bad: Option<&'a str>,
    pub cluster: Option<&'a str>,
    pub db: Option<&'a str>,
    pub duplicates: bool,
    pub target: &'a str,
    pub builds: &'a [String],
    pub references: &'a [String],
    pub chains: &'a [String],
}

fn output(path: &str) -> NativeResult<BufWriter<File>> {
    let file = File::create(path).map_err(|e| {
        let text = format!("{path} ({})", exceptions::reason(&e));
        caused(
            picard_error(text.as_str()),
            exceptions::error("java.io.FileNotFoundException", text.as_str()),
        )
    })?;
    Ok(BufWriter::new(file))
}

impl<'a> CreateExtendedIlluminaManifest<'a> {
    pub fn makeReferenceArgumentCollection(file: &'a str) -> ReferenceArgumentCollection<'a> {
        ReferenceArgumentCollection(file)
    }
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        for path in std::iter::once(self.input)
            .chain(self.cluster)
            .chain(self.db)
            .chain(std::iter::once(self.reference.getReferenceFile()))
            .chain(
                self.references
                    .iter()
                    .chain(self.chains)
                    .map(String::as_str),
            )
        {
            IOUtil::assertFileIsReadable(path)?;
        }
        let mut errors = Vec::new();
        if self.target != Creator::BUILD_37 {
            errors.push("Currently this tool only supports Build 37");
        }
        if self.duplicates && self.cluster.is_none() {
            errors.push("In order to flag duplicates, a CLUSTER_FILE must be supplied");
        }
        let n = self.builds.len();
        let m = self.references.len();
        let k = self.chains.len();
        if (n, m, k) != (0, 0, 0) {
            if n == 0 || m == 0 || k == 0 {
                errors.push("Parameters for 'SUPPORTED_BUILD', 'SUPPORTED_REFERENCE_FILE', and 'SUPPORTED_CHAIN_FILE' must ALL be specified or not at all.");
            } else {
                if n != m {
                    errors.push("The number of inputs for 'SUPPORTED_BUILD' does not match the number of inputs for 'SUPPORTED_REFERENCE_FILE'");
                }
                if n != k {
                    errors.push("The number of inputs for 'SUPPORTED_BUILD' does not match the number of inputs for 'SUPPORTED_CHAIN_FILE'");
                }
            }
        }
        let errors: Vec<_> = errors.into_iter().map(str::to_owned).collect();
        Ok((!errors.is_empty()).then_some(errors))
    }

    pub fn doWork(&self) -> NativeResult<i32> {
        let reference = self.reference.getReferenceFile();
        let dict = SAMSequenceDictionaryExtractor::extractDictionary(reference)
            .map_err(exceptions::sam_exception)?;
        // Picard opens the target first and opens each supported build in argument
        // order, even when a later entry replaces the reader for the same build.
        let mut readers = BTreeMap::new();
        let mut chains = BTreeMap::new();
        let open = |path: &str| {
            ReferenceSequenceFileFactory::getReferenceSequenceFile(path).map_err(|e| e.toString())
        };
        readers.insert(self.target.to_owned(), open(reference)?);
        for ((build, path), chain) in self.builds.iter().zip(self.references).zip(self.chains) {
            readers.insert(build.clone(), open(path)?);
            chains.insert(build.clone(), chain.into());
        }
        let manifest = IlluminaManifest::new(self.input)?;
        for path in std::iter::once(self.output)
            .chain(self.bad)
            .chain(std::iter::once(self.report))
        {
            IOUtil::assertFileIsWritable(path)?;
        }
        let dict = dict.ok_or_else(|| {
            exceptions::error(
                "java.lang.NullPointerException",
                "missing reference dictionary",
            )
        })?;
        let mut sites = [
            IntervalList::withDictionary(dict.clone()),
            IntervalList::withDictionary(dict),
        ];
        let mut creator = Creator::from_readers(self.target, readers, chains);
        let mut records = Vec::new();
        let log = lifecycle::log(CLASS);
        let mut progress = position_logger(CLASS, 10_000, "Processed", "records");
        log.info(["Phase 1.  First Pass through the manifest.  Build coordinate map for dupe flagging and make SNP and indel-specific interval lists for parsing dbSnp"]);
        let mut first = manifest.iterator();
        while first.hasNext()? {
            progress.recordPosition(Some("0"), 0);
            let r = creator.createRecord(&first.next()?)?;
            if !r.isFail() {
                let length = r.getAlleleA()?.length().max(r.getAlleleB()?.length());
                let chr = r.getB37Chr().ok_or_else(|| {
                    exceptions::error("java.lang.NullPointerException", "missing b37Chr")
                })?;
                let pos = r.getB37Pos().ok_or_else(|| {
                    exceptions::error("java.lang.NullPointerException", "missing b37Pos")
                })?;
                sites[usize::from(!r.isSnp())]
                    .add(Interval::new(chr, pos, pos.wrapping_add(length)))
                    .map_err(|e| {
                        exceptions::error("java.lang.IllegalArgumentException", e.to_string())
                    })?;
            }
            records.push(r);
        }
        for list in &mut sites {
            list.sort().map_err(exceptions::illegal_argument)?;
        }
        log.info(["Phase 2.  Parse dbSnpVCF and build SNP and indel-specific locus to rsId maps"]);
        let rs = if let Some(db) = self.db {
            log.info(["SNP-specific"]);
            let snps = Self::generateLocusToRsidMap(db, &sites[0])?;
            log.info(["indel-specific"]);
            [snps, Self::generateLocusToRsidMap(db, &sites[1])?]
        } else {
            [HashMap::new(), HashMap::new()]
        };
        let dupes = self
            .duplicates
            .then(|| self.flagDuplicates(&records))
            .transpose()?;
        let mut out = output(self.output)?;
        let mut stats = ManifestStatistics::new(self.target);
        let result = (|| -> NativeResult<()> {
            self.writeExtendedIlluminaManifestHeaders(&manifest, &mut out)?;
            log.info(["Phase 3.  Generate the Extended Illumina Manifest"]);
            let mut progress = position_logger(CLASS, 10_000, "Processed", "records");
            for r in &mut records {
                progress.recordPosition(Some("0"), 0);
                // Picard queries the unshifted source locus even after a successful liftover.
                let locus = format!("{}.{}", r.getChr()?, r.getPosition());
                r.setRsId(rs[usize::from(!r.isSnp())].get(&locus).cloned());
                if !r.isFail()
                    && let Some(ids) = &dupes
                {
                    r.setDupe(ids.contains(&r.getIndex()));
                }
                stats.updateStatistics(r)?;
                writeln!(out, "{}", r.getLine()?)?;
            }
            out.flush()?;
            Ok(())
        })();
        if let Err(e) = result {
            // The Java method leaves this writer unclosed on a record or header failure.
            let _ = out.into_parts();
            return Err(e);
        }
        drop(out);
        if let Some(path) = self.bad {
            self.writeBadAssaysFile(path, &records)?;
        }
        let name = Path::new(self.output)
            .file_name()
            .unwrap_or_default()
            .to_string_lossy();
        let mut s = format!(
            "CreateExtendedIlluminaManifest (version: 2.0) Report For: {name}\nGenerated on: {}\nUsing Illumina Manifest: {}\n",
            now_string(),
            absolute(Path::new(self.input))?
        );
        if self.duplicates {
            s.push_str("Duplicates were flagged\n");
        }
        if let Some(path) = self.cluster {
            s.push_str(&format!(
                "Using Illumina EGT: {}\n",
                absolute(Path::new(path))?
            ));
        }
        s.push('\n');
        let inferred = !creator.isRefStrandDefinedInManifest();
        let unsupported = creator.getUnsupportedBuilds();
        if inferred || !unsupported.is_empty() {
            s.push_str("NOTES / Warnings:\n");
            if inferred {
                s.push_str("REF_STRAND was NOT defined in the manifest.  We have inferred it from sequence / strand information in the manifest.\n");
            }
            if !unsupported.is_empty() {
                s.push_str("Records were found within the manifest on Genome Builds for which you have not provided liftover information.\n They have been failed with the flag: UNSUPPORTED_GENOME_BUILD\n The following unexpected Genome Builds were found: ");
                let mut names: Vec<_> = unsupported.iter().map(String::as_str).collect();
                names.sort_by(|a, b| a.encode_utf16().cmp(b.encode_utf16()));
                s.push_str(&names.join(", "));
                s.push('\n');
            }
            s.push('\n');
        }
        stats.logStatistics(self.report, s)?;
        Ok(0)
    }

    fn flagDuplicates(&self, records: &[Record]) -> NativeResult<BTreeSet<i32>> {
        lifecycle::log(CLASS).info(["Loading the egt file for duplicate resolution"]);
        let path = self.cluster.ok_or("java.lang.NullPointerException")?;
        let file = InfiniumEGTFile::new(path).map_err(|e| -> Box<dyn std::error::Error> {
            if exceptions::is_instance(&*e, "java.io.IOException") {
                {
                    let path = absolute(Path::new(path)).unwrap_or_else(|_| path.to_owned());
                    caused(
                        picard_error(format!("Error reading cluster file '{}'", path)),
                        e,
                    )
                    .into()
                }
            } else {
                e
            }
        })?;
        let scores = file
            .rsNameToIndex
            .iter()
            .map(|(k, &i)| (k.as_str(), file.totalScore[i as usize]))
            .collect();
        Self::flagDuplicatesWithScores(records, &scores)
    }
    pub fn flagDuplicatesWithScores(
        records: &[Record],
        scores: &HashMap<&str, f32>,
    ) -> NativeResult<BTreeSet<i32>> {
        // Groups are independent. Within each group Java's max keeps the first
        // encounter on equal scores and Double.compare orders NaN after infinity.
        let mut groups: BTreeMap<String, Vec<&Record>> = BTreeMap::new();
        for r in records {
            let reference = r.getSnpRefAllele().unwrap_or("null");
            let a = r.getSnpAlleleA().ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing allele A")
            })?;
            let b = r.getSnpAlleleB().ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing allele B")
            })?;
            let pos = r
                .getB37Pos()
                .map_or_else(|| "null".to_owned(), |v| v.to_string());
            let mut key = format!("{}:{pos}.{reference}", r.getB37Chr().unwrap_or("null"));
            if a != reference {
                key.push('.');
                key.push_str(a);
            }
            if b != a && b != reference {
                key.push('.');
                key.push_str(b);
            }
            if !r.isFail() {
                groups.entry(key).or_default().push(r);
            }
        }
        let mut ids = BTreeSet::new();
        for group in groups.values().filter(|g| g.len() > 1) {
            let mut best = None;
            for record in group {
                let &score=record.getName().and_then(|name|scores.get(name)).ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "java.lang.Float.floatValue()" because the return value of "java.util.Map.get(Object)" is null"#))?;
                if best.is_none_or(|(_, s): (_, f32)| {
                    !s.is_nan() && (score.is_nan() || score.total_cmp(&s).is_gt())
                }) {
                    best = Some((record.getIndex(), score));
                }
            }
            for r in group {
                if Some(r.getIndex()) != best.map(|(i, _)| i) {
                    ids.insert(r.getIndex());
                }
            }
        }
        Ok(ids)
    }

    fn writeBadAssaysFile(&self, path: &str, records: &[Record]) -> NativeResult<()> {
        let mut out = output(path)?;
        writeln!(
            out,
            "## The following assays were marked by CreateExtendedIlluminaManifest as Unparseable (input file: {})\n#IlmnId,Name,GenomeBuild,Chr,MapInfo,FailureFlag",
            absolute(Path::new(self.input))?
        )?;
        for r in records.iter().filter(|r| r.isFail()) {
            writeln!(
                out,
                "{},{},{},{},{},{}",
                r.getIlmnId().unwrap_or_default(),
                r.getName().unwrap_or_default(),
                r.getGenomeBuild(),
                r.getChr()?,
                r.getPosition(),
                r.getFlag().ok_or("java.lang.NullPointerException")?.name()
            )?;
        }
        out.flush()?;
        Ok(())
    }

    pub fn generateLocusToRsidMap(
        path: &str,
        sites: &IntervalList,
    ) -> NativeResult<HashMap<String, String>> {
        let mut progress = position_logger(CLASS, 10_000, "Processed", "records");
        let mut ids = HashMap::new();
        let mut reader = VCFFileReader::withRequirement(path, true).map_err(|e| {
            // RuHTSJDK carries the Java feature-reader error inside an io::Error.
            let failure = e.get_ref();
            if failure.is_some_and(|e| e.is::<TribbleException>()) {
                return e.into();
            }
            let error = exceptions::error("java.io.IOException", e.to_string());
            Box::<dyn std::error::Error>::from(error)
        })?;
        let mut rows = ByIntervalListVariantContextIterator::new(&mut reader, sites)?;
        while rows.hasNext() {
            let vc = rows.next()?;
            progress.recordPosition(Some(vc.getContig()), vc.getStart());
            for pos in vc.getStart()..=vc.getEnd() {
                ids.insert(format!("{}.{pos}", vc.getContig()), vc.getID().to_owned());
            }
        }
        Ok(ids)
    }

    pub fn writeExtendedIlluminaManifestHeaders(
        &self,
        manifest: &IlluminaManifest,
        out: &mut impl Write,
    ) -> NativeResult<()> {
        let (last, header) = manifest.getHeaderContents().split_last().ok_or_else(|| {
            exceptions::error(
                "java.lang.IndexOutOfBoundsException",
                "Index -1 out of bounds for length 0",
            )
        })?;
        let width = header
            .first()
            .ok_or_else(|| exceptions::error("java.lang.NegativeArraySizeException", "-1"))?
            .len();
        let add = Self::addHeaderLine;
        for row in header {
            add(out, width, row)?;
        }
        let mut pair =
            |name: &str, value: String| add(out, width, &[Some(name.to_owned()), Some(value)]);
        pair(Header::EXTENDED_MANIFEST_VERSION_HEADER_NAME, "2.0".into())?;
        pair(
            Header::EXTENDED_MANIFEST_TARGET_BUILD_HEADER_NAME,
            self.target.into(),
        )?;
        pair(
            Header::EXTENDED_MANIFEST_TARGET_REFERENCE_HEADER_NAME,
            absolute(Path::new(self.reference.getReferenceFile()))?,
        )?;
        if let Some(path) = self.cluster {
            pair(
                Header::EXTENDED_MANIFEST_CLUSTER_FILE_HEADER_NAME,
                absolute(Path::new(path))?,
            )?;
        }
        if let Some(path) = self.db {
            pair(
                Header::EXTENDED_MANIFEST_DBSNP_FILE_HEADER_NAME,
                absolute(Path::new(path))?,
            )?;
        }
        if !self.builds.is_empty() {
            let mut builds = vec![Some(
                Header::EXTENDED_MANIFEST_SUPPORTED_BUILD_HEADER_NAME.to_owned(),
            )];
            let mut refs = vec![Some(
                Header::EXTENDED_MANIFEST_SUPPORTED_REFERENCE_HEADER_NAME.to_owned(),
            )];
            let mut chains = vec![Some(
                Header::EXTENDED_MANIFEST_SUPPORTED_CHAIN_FILE_HEADER_NAME.to_owned(),
            )];
            for ((build, path), chain) in self.builds.iter().zip(self.references).zip(self.chains) {
                builds.push(Some(build.clone()));
                refs.push(Some(absolute(Path::new(path))?));
                chains.push(Some(absolute(Path::new(chain))?));
            }
            for row in [builds, refs, chains] {
                add(out, width, &row)?;
            }
        }
        add(out, width, last)?;
        add(out, width, &[Some("[Assay]".to_owned())])?;
        writeln!(
            out,
            "{},{}",
            manifest.getManifestFileHeaderNames().join(","),
            Header::EXTENDED_MANIFEST_HEADERS.join(",")
        )?;
        Ok(())
    }

    fn addHeaderLine(
        out: &mut impl Write,
        width: usize,
        fields: &[Option<String>],
    ) -> NativeResult<()> {
        if fields.len() > width {
            return Err(exceptions::error(
                "java.lang.ArrayIndexOutOfBoundsException",
                format!(
                    "arraycopy: last destination index {} out of bounds for object array[{width}]",
                    fields.len()
                ),
            )
            .into());
        }
        for i in 0..width {
            if i != 0 {
                out.write_all(b",")?;
            }
            if let Some(Some(text)) = fields.get(i) {
                out.write_all(text.as_bytes())?;
            }
        }
        out.write_all(b"\n")?;
        Ok(())
    }
}

#[derive(Default)]
struct ManifestStatistics {
    target: String,
    builds: BTreeMap<String, i32>,
    counts: BTreeMap<(usize, Flag), i32>,
    total: [i32; 2],
    failed: [i32; 2],
    ambiguous: [i32; 2],
}
impl ManifestStatistics {
    fn new(target: &str) -> Self {
        Self {
            target: target.to_owned(),
            ..Self::default()
        }
    }
    fn updateStatistics(&mut self, r: &Record) -> NativeResult<()> {
        let i = usize::from(!r.isSnp());
        self.total[i] += 1;
        *self
            .builds
            .entry(r.getMajorGenomeBuild().to_owned())
            .or_default() += 1;
        let flag = r.getFlag().ok_or("java.lang.NullPointerException")?;
        *self.counts.entry((i, flag)).or_default() += 1;
        if r.isFail() {
            self.failed[i] += 1;
            match (r.isSnp(), flag) {
                (
                    _,
                    Flag::ILLUMINA_FLAGGED
                    | Flag::PROBE_SEQUENCE_MISMATCH
                    | Flag::UNSUPPORTED_GENOME_BUILD
                    | Flag::LIFTOVER_FAILED,
                )
                | (true, Flag::MISSING_ALLELE_B_PROBESEQ)
                | (
                    false,
                    Flag::SOURCE_SEQUENCE_INVALID | Flag::INDEL_NOT_FOUND | Flag::INDEL_CONFLICT,
                ) => {}
                _ => {
                    return Err(exceptions::error(
                        "picard.PicardException",
                        format!("Unhandled Flag: {}", flag.name()),
                    )
                    .into());
                }
            }
        } else if r.isAmbiguous() {
            match r.getRefStrand() {
                Strand::POSITIVE => self.ambiguous[0] += 1,
                Strand::NEGATIVE => self.ambiguous[1] += 1,
                _ => {}
            }
        }
        Ok(())
    }
    fn logStatistics(self, path: &str, mut s: String) -> NativeResult<()> {
        let mut out = output(path)?;
        let Self {
            target,
            mut builds,
            counts,
            total,
            failed,
            ambiguous,
        } = self;
        let n = total[0] + total[1];

        let count = |i, flag| counts.get(&(i, flag)).copied().unwrap_or(0);
        let unsupported =
            count(0, Flag::UNSUPPORTED_GENOME_BUILD) + count(1, Flag::UNSUPPORTED_GENOME_BUILD);

        let mut line = |name: &str, num: i32| {
            s.push_str(&format!("{name}: {num}\n"));
        };
        line("Total Number of Assays", n);
        line(
            &format!("Number of Assays on Build {target}"),
            builds.remove(&target).unwrap_or(0),
        );
        let mut builds: Vec<_> = builds.into_iter().collect();
        builds.sort_by(|(a, _), (b, _)| a.encode_utf16().cmp(b.encode_utf16()));
        for (build, num) in builds {
            line(&format!("Number of Assays on Build {build}"), num);
        }
        line("Number of Assays on unsupported genome build", unsupported);
        let liftover_failed = count(0, Flag::LIFTOVER_FAILED) + count(1, Flag::LIFTOVER_FAILED);
        line("Number of Assays failing liftover", liftover_failed);
        line(
            &format!("\nNumber of Assays on Build {target} or successfully lifted over"),
            n - unsupported - liftover_failed,
        );
        line("Number of Passing Assays", n - failed[0] - failed[1]);
        line(
            "Number of Duplicated Assays",
            count(0, Flag::DUPE) + count(1, Flag::DUPE),
        );
        line("Number of Failing Assays", failed[0] + failed[1]);
        for (i, kind) in ["SNPs", "Indels"].into_iter().enumerate() {
            line(&format!("\nNumber of {kind}"), total[i]);
            line(&format!("Number of Passing {kind}"), total[i] - failed[i]);
            line(
                &format!("Number of Duplicated {kind}"),
                count(i, Flag::DUPE),
            );
            line(&format!("\nNumber of Failing {kind}"), failed[i]);
            line(
                &format!("Number of {kind} failed by Illumina"),
                count(i, Flag::ILLUMINA_FLAGGED),
            );
            if i == 0 {
                line("Number of SNPs failed for refStrand mismatch", 0);
                line(
                    "Number of SNPs failed for missing AlleleB ProbeSeq",
                    count(i, Flag::MISSING_ALLELE_B_PROBESEQ),
                );
                line(
                    "Number of SNPs failed for alleleA probe sequence mismatch",
                    count(i, Flag::PROBE_SEQUENCE_MISMATCH),
                );
                line("Number of ambiguous SNPs on Positive Strand", ambiguous[0]);
                line("Number of ambiguous SNPs on Negative Strand", ambiguous[1]);
            } else {
                line(
                    "Number of Indels failed for probe sequence mismatch",
                    count(i, Flag::PROBE_SEQUENCE_MISMATCH),
                );
                line(
                    "Number of Indels failed for source sequence invalid",
                    count(i, Flag::SOURCE_SEQUENCE_INVALID),
                );
                line(
                    "Number of Indels not found",
                    count(i, Flag::INDEL_NOT_FOUND),
                );
                line(
                    "Number of Indels failed for conflict",
                    count(i, Flag::INDEL_CONFLICT),
                );
            }
        }

        out.write_all(s.as_bytes())?;
        out.flush()?;
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::CreateExtendedIlluminaManifest as Job;
    #[test]
    fn header_padding_and_overflow() {
        let mut out = Vec::new();
        Job::addHeaderLine(
            &mut out,
            4,
            &[Some("Target Build".into()), Some("37".into())],
        )
        .unwrap();
        assert_eq!(out, b"Target Build,37,,\n");
        let e = Job::addHeaderLine(&mut out, 1, &[None, None]).unwrap_err();
        assert_eq!(
            e.to_string(),
            "java.lang.ArrayIndexOutOfBoundsException: arraycopy: last destination index 2 out of bounds for object array[1]"
        );
        assert_eq!(out, b"Target Build,37,,\n");
    }
}
