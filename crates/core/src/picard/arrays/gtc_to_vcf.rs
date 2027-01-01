//! Port of picard/arrays/GtcToVcf.java.
#![allow(non_snake_case)]

use super::illumina::{
    build37_extended_illumina_manifest::Build37ExtendedIlluminaManifest,
    build37_extended_illumina_manifest_record::Build37ExtendedIlluminaManifestRecord,
    illumina_manifest_record::IlluminaManifestRecord, infinium_egt_file::InfiniumEGTFile,
    infinium_gtc_file::InfiniumGTCFile, infinium_gtc_record::InfiniumGTCRecord,
    infinium_vcf_fields::InfiniumVcfFields,
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::{
        SAMSequenceDictionary,
        reference::ReferenceSequenceFileFactory,
        util::{IOUtil, SortingCollection, SortingError},
    },
    tribble::TribbleException,
    variant::{
        variantcontext::{
            Allele, Genotype, VariantContext, VariantContextBuilder, VariantContextComparator,
            writer::VariantContextWriterBuilder,
        },
        vcf::{
            VCFFileReader, VCFHeader, VCFHeaderLine, VCFHeaderLineError, VCFReader, VCFRecordCodec,
        },
    },
};
use rupicard_commons_io::filename_utils::{remove_extension, try_remove_extension};
use rupicard_jdk::java::lang::{double, j_str::JStr};
use std::{
    cell::Cell,
    path::{Path, PathBuf},
    rc::Rc,
};

#[derive(Default)]
pub struct GtcToVcf<'a> {
    pub input: &'a str,
    pub output: &'a str,
    pub reference: &'a str,
    pub manifest: &'a str,
    pub cluster: &'a str,
    pub bpm: &'a str,
    pub sample_alias: &'a str,
    pub expected_gender: Option<&'a str>,
    pub pipeline_version: Option<&'a str>,
    pub analysis_version_number: Option<i32>,
    pub gender_gtc: Option<&'a str>,
    pub fingerprint_vcf: Option<&'a str>,
    pub strict: bool,
    pub max_records: i32,
    pub tmp_dirs: &'a [String],
    pub picard_version: &'a str,
}

type Compare = Box<dyn Fn(&VariantContext, &VariantContext) -> i32>;
struct Contexts {
    records: SortingCollection<VariantContext, VCFRecordCodec, Compare>,
    failure: Rc<Cell<Option<VCFHeaderLineError>>>,
}

// A dictionary lookup can first fail during a spill or during iteration.
fn checked<T>(
    failure: &Cell<Option<VCFHeaderLineError>>,
    result: Result<T, SortingError>,
) -> NativeResult<T> {
    if let Some(e) = failure.take() {
        return Err(format!("{}: {}", e.className(), e.getMessage()).into());
    }
    Ok(result.map_err(sort_failure)?)
}

fn sort_failure(e: SortingError) -> String {
    match e.getMessage() {
        Some(message) => format!("{}: {message}", e.className()),
        None => e.className().to_string(),
    }
}

fn writer_failure(e: std::io::Error) -> String {
    use ruhtsjdk::htsjdk::variant::{bcf2::BCF2Error, variantcontext::VariantContextError};
    let inner = e.get_ref();
    // Typed BCF failures travel inside an io::Error. Interval indexing
    // reports invalid coordinates directly as InvalidInput.
    if let Some(v) = inner.and_then(|cause| cause.downcast_ref::<BCF2Error>()) {
        return format!("{}: {v}", v.className());
    }
    if let Some(v) = inner.and_then(|cause| cause.downcast_ref::<VariantContextError>()) {
        return format!("{}: {v}", v.className());
    }
    if e.kind() == std::io::ErrorKind::InvalidInput {
        return format!("java.lang.IllegalArgumentException: {e}");
    }
    e.to_string()
}

fn file_name(path: &str) -> &str {
    path.trim_end_matches('/').rsplit('/').next().unwrap_or("")
}

fn io_failure<T>(result: NativeResult<T>, path: Option<&str>) -> NativeResult<T> {
    let Err(e) = result else {
        return result;
    };
    let message = e.to_string();
    if !message.starts_with("java.io.") && !e.is::<std::io::Error>() {
        return Err(e);
    }
    let which = match path {
        Some(path) => format!("Error processing GTC File: {}", absolute(path)?),
        None => "Error during setup".to_owned(),
    };
    Err(format!("picard.PicardException: {which}\nCaused by: {message}").into())
}

fn same_manifest(a: &str, b: &str) -> bool {
    let u = JStr::from_units(a.encode_utf16().collect());
    let v = JStr::from_units(b.encode_utf16().collect());
    u.equalsIgnoreCase(Some(&v)).unwrap_or_else(|| {
        // Character.toUpperCase does not expand a single code point into several.
        let fold = |c: char| {
            let mut upper = c.to_uppercase();
            let first = upper.next().unwrap_or(c);
            let value = if upper.next().is_none() { first } else { c };
            value.to_lowercase().next().unwrap_or(value)
        };
        a.chars().map(fold).eq(b.chars().map(fold))
    })
}

impl GtcToVcf<'_> {
    pub fn requiresReference() -> bool {
        true
    }

    pub fn doWork(&self, dict: SAMSequenceDictionary) -> NativeResult<i32> {
        let fingerprint_sex = Self::getFingerprintSex(self.fingerprint_vcf)?;
        let gender = self.getGenderFromGtcFile(self.gender_gtc, self.bpm)?;
        let mut gtc = io_failure(InfiniumGTCFile::new(self.input, self.bpm), Some(self.input))?;
        let mut egt = io_failure(InfiniumEGTFile::new(self.cluster), Some(self.input))?;
        let manifest = self.setupAndGetManifest(&gtc)?;
        let mut header =
            self.createVCFHeader(&manifest, &gtc, gender.as_deref(), &fingerprint_sex, &dict)?;
        let codec = VCFRecordCodec::new(header.clone())?;
        let order = VariantContextComparator::fromDictionary(&dict)?;
        let failure = Rc::new(Cell::new(None));
        let reported = Rc::clone(&failure);
        let compare: Compare = Box::new(move |a, b| {
            order.compare(a, b).unwrap_or_else(|error| {
                reported.set(Some(error));
                0
            })
        });
        let directories = if self.tmp_dirs.is_empty() {
            vec![IOUtil::getDefaultTmpDir()]
        } else {
            self.tmp_dirs.iter().map(PathBuf::from).collect()
        };
        for directory in &directories {
            let _ = std::fs::create_dir_all(directory);
        }
        let records =
            SortingCollection::newInstanceFromPaths(codec, compare, self.max_records, directories)
                .map_err(sort_failure)?;
        let mut contexts = Contexts { records, failure };
        let zeroed = self.fillContexts(&mut contexts, &gtc, &manifest, &egt)?;
        let rate =
            f64::from(gtc.getNumCalls()) / f64::from(gtc.getNumberOfSnps().wrapping_sub(zeroed));
        header.addMetaDataLine(VCFHeaderLine::new(
            InfiniumVcfFields::GTC_CALL_RATE,
            double::toString(rate),
        )?);
        header.addMetaDataLine(VCFHeaderLine::new(InfiniumVcfFields::GTC_CALL_RATE_DETAIL,
        "The gtcCallRate is the Call Rate reported in the Illumina GTC file, corrected for the presence of Zeroed-Out SNPs")?);
        self.writeVcf(&mut contexts, &dict, &header)?;
        contexts.records.cleanup();
        io_failure(egt.close(), Some(self.input))?;
        io_failure(gtc.close(), Some(self.input))?;
        Ok(0)
    }

    pub fn customCommandLineValidation(&self) -> NativeResult<SAMSequenceDictionary> {
        for path in [self.input, self.manifest, self.bpm] {
            IOUtil::assertFileIsReadable(path).map_err(|e| format!("{}: {e}", e.className()))?;
        }
        IOUtil::assertFileIsWritable(self.output).map_err(|e| format!("{}: {e}", e.className()))?;
        let reference = ReferenceSequenceFileFactory::getReferenceSequenceFile(self.reference)
            .map_err(|e| e.toString())?;
        let dict=reference.getSequenceDictionary().ok_or(r#"java.lang.NullPointerException: Cannot invoke "htsjdk.samtools.SAMSequenceDictionary.getSequence(int)" because "sequenceDictionary" is null"#)?;
        match dict.getSequenceByIndex(0).and_then(|s|s.getAssembly()){
            Some("GRCh37")=>{},
            None=>return Err("Assembly tag ('AS') is required in the sequence dictionary).".into()),
            Some(s)=>return Err(format!("The selected reference sequence ('{s}') is not supported.  This tool is currently only implemented to support NCBI Build 37 / HG19 Reference Sequence.").into()),
        }
        for path in [self.fingerprint_vcf, self.gender_gtc]
            .into_iter()
            .flatten()
        {
            IOUtil::assertFileIsReadable(path).map_err(|e| format!("{}: {e}", e.className()))?;
        }
        Ok(dict.clone())
    }

    fn setupAndGetManifest(
        &self,
        gtc: &InfiniumGTCFile,
    ) -> NativeResult<Build37ExtendedIlluminaManifest> {
        let manifest = io_failure(Build37ExtendedIlluminaManifest::new(self.manifest), None)?;
        let gtc_name = try_remove_extension(gtc.getSnpManifest())?;
        let name = try_remove_extension(manifest.getDescriptorFileName())?;
        let gtc_name = gtc_name.ok_or(r#"java.lang.NullPointerException: Cannot invoke "String.equalsIgnoreCase(String)" because "gtcManifestName" is null"#)?;
        if !name.is_some_and(|n| same_manifest(gtc_name, n)) {
            return Err(format!("picard.PicardException: The GTC's manifest name {gtc_name} does not match the Illumina manifest name {}",name.unwrap_or("null")).into());
        }
        Ok(manifest)
    }

    pub fn getFingerprintSex(path: Option<&str>) -> NativeResult<String> {
        let Some(path) = path else {
            return Ok("Unknown".to_owned());
        };
        let mut reader = VCFFileReader::withRequirement(path, false).map_err(|e| {
            e.get_ref()
                .and_then(|err| err.downcast_ref::<TribbleException>())
                .map_or_else(
                    || format!("java.io.IOException: {e}"),
                    TribbleException::toString,
                )
        })?;
        let sex = reader
            .getFileHeader()
            .getMetaDataLine("gender")
            .and_then(|v| v.getValue())
            .unwrap_or("Unknown")
            .to_owned();
        reader.close()?;
        if !matches!(sex.as_str(), "Male" | "Female" | "Unknown" | "NotReported") {
            return Err(format!(
                "java.lang.IllegalArgumentException: No enum constant picard.pedigree.Sex.{sex}"
            )
            .into());
        }
        Ok(sex)
    }

    fn getGenderFromGtcFile(&self, path: Option<&str>, bpm: &str) -> NativeResult<Option<String>> {
        let Some(path) = path else { return Ok(None) };
        let mut other = io_failure(InfiniumGTCFile::new(path, bpm), Some(path))?;
        let gender = other.getGender().map(str::to_owned);
        io_failure(other.close(), Some(path))?;
        Ok(gender)
    }

    fn sample_name(&self) -> &str {
        remove_extension(Some(file_name(self.input))).unwrap_or_default()
    }

    fn fillContexts(
        &self,
        contexts: &mut Contexts,
        gtc: &InfiniumGTCFile,
        manifest: &Build37ExtendedIlluminaManifest,
        egt: &InfiniumEGTFile,
    ) -> NativeResult<i32> {
        let mut it = manifest.extendedIterator();
        let mut index = 0i32;
        let mut zeroed = 0i32;
        let sample = self.sample_name();
        while it.hasNext()? {
            let r = it.next()?;
            let name = r.getName();
            let &cluster=name.and_then(|n|egt.rsNameToIndex.get(n)).ok_or_else(||format!("picard.PicardException: Found no record in cluster file for manifest entry '{}'",name.unwrap_or("null")))?;
            let cluster = cluster as usize;
            // A failed assay still consumes its GTC slot and can affect the call rate.
            if egt.totalScore[cluster] == 0.0 {
                zeroed = zeroed.wrapping_add(1);
            }
            if !r.isFail() {
                let g = gtc.getRecord(index)?;
                let v = self.makeVariantContext(sample, &r, &g, egt, cluster)?;
                checked(&contexts.failure, contexts.records.add(v))?;
            }
            index = index.wrapping_add(1);
        }
        Ok(zeroed)
    }

    fn writeVcf(
        &self,
        contexts: &mut Contexts,
        dict: &SAMSequenceDictionary,
        header: &VCFHeader,
    ) -> NativeResult<()> {
        let mut builder = VariantContextWriterBuilder::new();
        builder
            .setOutputFile(self.output)?
            .setReferenceDictionary(dict.clone())
            .setOptions(VariantContextWriterBuilder::DEFAULT_OPTIONS);
        let mut writer = builder.build()?;
        let result = (|| -> NativeResult<()> {
            writer.writeHeader(header).map_err(writer_failure)?;
            let rows = checked(&contexts.failure, contexts.records.iterator())?;
            for row in rows {
                let mut v = checked(&contexts.failure, row)?;
                if v.getAlternateAlleles().len() > 1 {
                    let mut b = VariantContextBuilder::fromVariant(&v);
                    b.filter(InfiniumVcfFields::TRIALLELIC)?;
                    v = b.make()?;
                }
                writer.add(v).map_err(writer_failure)?;
            }
            Ok(())
        })();
        let close = writer.close();
        result?;
        close?;
        Ok(())
    }
}
// java.io.File.getAbsolutePath preserves embedded dot components.
fn absolute(path: &str) -> NativeResult<String> {
    let path = if Path::new(path).is_absolute() {
        path.to_owned()
    } else {
        std::env::current_dir()?.join(path).display().to_string()
    };
    let mut result = String::with_capacity(path.len());
    for part in path.split('/').filter(|s| !s.is_empty()) {
        result.push('/');
        result.push_str(part);
    }
    if result.is_empty() {
        result.push('/');
    }
    Ok(result)
}

// Java's substring(0, lastIndexOf('.')) differs from removeExtension on a name without a dot.
fn header_stem(name: &str) -> NativeResult<&str> {
    name.rsplit_once('.').map(|(stem, _)| stem).ok_or_else(|| {
        format!(
            "java.lang.StringIndexOutOfBoundsException: begin 0, end -1, length {}",
            name.encode_utf16().count()
        )
        .into()
    })
}

impl GtcToVcf<'_> {
    fn createVCFHeader(
        &self,
        manifest: &Build37ExtendedIlluminaManifest,
        gtc: &InfiniumGTCFile,
        gtc_gender: Option<&str>,
        fingerprint_sex: &str,
        dict: &SAMSequenceDictionary,
    ) -> NativeResult<VCFHeader> {
        use super::illumina::{
            arrays_control_info::ArraysControlInfo,
            infinium_vcf_fields::{GENOTYPE_VALUES, InfiniumVcfFields as F},
        };
        use ruhtsjdk::htsjdk::variant::vcf::{
            VCFConstants, VCFFilterHeaderLine, VCFFormatHeaderLine, VCFHeaderLine,
            VCFHeaderLineError, VCFHeaderLineType as Type, VCFInfoHeaderLine, VCFMetadataLine,
            VCFStandardHeaderLines,
        };

        let sample = header_stem(file_name(self.input))?;
        let mut lines: Vec<VCFMetadataLine> = Vec::new();
        let failure = |e: VCFHeaderLineError| format!("{}: {}", e.className(), e.getMessage());
        let mut meta = |key: &str, value: Option<&str>| -> NativeResult<()> {
            // A present key with a null value is distinct from an absent key or an empty string.
            let line = VCFHeaderLine::fromOptional(Some(key.to_owned()), value.map(str::to_owned))
                .map_err(failure)?;
            lines.push(line.into());
            Ok(())
        };

        meta(
            "fileDate",
            Some(&rupicard_jdk::java::util::date::now_string()),
        )?;
        meta("source", Some("GtcToVcf"))?;
        let descriptor = manifest.getDescriptorFileName().ok_or(
            r#"java.lang.NullPointerException: Cannot invoke "String.lastIndexOf(String)" because "descriptorFileName" is null"#,
        )?;
        meta(F::ARRAY_TYPE, Some(header_stem(descriptor)?))?;
        meta(
            F::EXTENDED_ILLUMINA_MANIFEST_FILE,
            Some(file_name(self.manifest)),
        )?;
        meta(
            F::EXTENDED_ILLUMINA_MANIFEST_VERSION,
            manifest.getExtendedManifestVersion()?,
        )?;
        meta(F::CHIP_WELL_BARCODE, Some(sample))?;
        if let Some(version) = self.analysis_version_number {
            meta(F::ANALYSIS_VERSION_NUMBER, Some(&version.to_string()))?;
        }
        meta(F::SAMPLE_ALIAS, Some(self.sample_alias))?;
        if let Some(gender) = self.expected_gender {
            meta(F::EXPECTED_GENDER, Some(gender))?;
        }
        if let Some(version) = self.pipeline_version {
            meta(F::PIPELINE_VERSION, Some(version))?;
        }

        let controls = &ArraysControlInfo::CONTROL_INFO;
        let raw_x = gtc.getRawControlXIntensities().ok_or(
            r#"java.lang.NullPointerException: Cannot read the array length because the return value of "picard.arrays.illumina.InfiniumGTCFile.getRawControlXIntensities()" is null"#,
        )?;
        // Integer division can yield zero. Picard then reads element zero for every control.
        let measurement_count = raw_x.len() / controls.len();
        for (i, control) in controls.iter().enumerate() {
            let offset = (i * measurement_count) as i32;
            let red = gtc.getRawControlXIntensity(offset)?;
            let green = gtc.getRawControlYIntensity(offset)?;
            meta(
                control.getControl(),
                Some(&format!("{}|{red}|{green}", control.toString())),
            )?;
        }
        meta(F::FINGERPRINT_GENDER, Some(fingerprint_sex))?;
        meta(F::AUTOCALL_GENDER, gtc_gender.or_else(|| gtc.getGender()))?;
        meta(F::AUTOCALL_DATE, gtc.getAutoCallDate())?;
        meta(F::IMAGING_DATE, gtc.getImagingDate())?;
        meta(F::CLUSTER_FILE, Some(file_name(self.cluster)))?;
        meta(F::MANIFEST_FILE, Some(descriptor))?;
        let content = manifest
            .getManifestFile()
            .file_name()
            .unwrap_or_default()
            .to_string_lossy();
        meta("content", Some(&content))?;
        meta(F::AUTOCALL_VERSION, gtc.getAutoCallVersion())?;
        meta("reference", Some(&absolute(self.reference)?))?;
        meta("picardVersion", Some(self.picard_version))?;
        meta(F::P_95_RED, Some(&gtc.getP95Red()?.to_string()))?;
        meta(F::P_95_GREEN, Some(&gtc.getP95Green()?.to_string()))?;
        meta(F::SCANNER_NAME, gtc.getScannerName())?;

        lines.push(
            VCFStandardHeaderLines::getFormatLine(VCFConstants::GENOTYPE_KEY)
                .map_err(failure)?
                .clone()
                .into(),
        );
        for id in [
            VCFConstants::ALLELE_COUNT_KEY,
            VCFConstants::ALLELE_FREQUENCY_KEY,
            VCFConstants::ALLELE_NUMBER_KEY,
        ] {
            lines.push(
                VCFStandardHeaderLines::getInfoLine(id)
                    .map_err(failure)?
                    .clone()
                    .into(),
            );
        }
        for (id, kind, description) in [
            (F::IGC, Type::Float, "Illumina GenCall Confidence Score"),
            (F::X, Type::Integer, "Raw X intensity"),
            (F::Y, Type::Integer, "Raw Y intensity"),
            (F::NORMX, Type::Float, "Normalized X intensity"),
            (F::NORMY, Type::Float, "Normalized Y intensity"),
            (F::R, Type::Float, "Normalized R value"),
            (F::THETA, Type::Float, "Normalized Theta value"),
            (F::BAF, Type::Float, "B Allele Frequency"),
            (F::LRR, Type::Float, "Log R Ratio"),
        ] {
            lines.push(
                VCFFormatHeaderLine::new(id, 1, kind, description)
                    .map_err(failure)?
                    .into(),
            );
        }

        let mut info = |id: &str, kind: Type, description: &str| -> NativeResult<()> {
            lines.push(
                VCFInfoHeaderLine::new(id, 1, kind, description)
                    .map_err(failure)?
                    .into(),
            );
            Ok(())
        };
        for (id, kind, description) in [
            (F::ALLELE_A, Type::String, "A allele"),
            (F::ALLELE_B, Type::String, "B allele"),
            (F::ILLUMINA_STRAND, Type::String, "Probe strand"),
            (F::PROBE_A, Type::String, "Probe base pair sequence"),
            (
                F::PROBE_B,
                Type::String,
                "Probe base pair sequence; not missing for strand-ambiguous SNPs",
            ),
            (
                F::BEADSET_ID,
                Type::Integer,
                "Bead set ID for normalization",
            ),
            (
                F::ILLUMINA_CHR,
                Type::String,
                "Chromosome in Illumina manifest",
            ),
            (
                F::ILLUMINA_POS,
                Type::Integer,
                "Position in Illumina manifest",
            ),
            (
                F::ILLUMINA_BUILD,
                Type::String,
                "Genome Build in Illumina manifest",
            ),
            (F::SOURCE, Type::String, "Probe source"),
            (F::GC_SCORE, Type::Float, "Gentrain Score"),
        ] {
            info(id, kind, description)?;
        }
        for genotype in GENOTYPE_VALUES::VALUES {
            let i = genotype.ordinal() as usize;
            let name = genotype.name();
            info(
                F::N[i],
                Type::Integer,
                &format!("Number of {name} calls in training set"),
            )?;
            for (stat, fields) in [
                (
                    "Standard deviation",
                    [
                        (F::DEV_R[i], "R"),
                        (F::DEV_THETA[i], "THETA"),
                        (F::DEV_X[i], "X"),
                        (F::DEV_Y[i], "Y"),
                    ],
                ),
                (
                    "Mean",
                    [
                        (F::MEAN_R[i], "R"),
                        (F::MEAN_THETA[i], "THETA"),
                        (F::MEAN_X[i], "X"),
                        (F::MEAN_Y[i], "Y"),
                    ],
                ),
            ] {
                for (id, coordinate) in fields {
                    info(
                        id,
                        Type::Float,
                        &format!("{stat} of normalized {coordinate} for {name} cluster"),
                    )?;
                }
            }
        }
        info(F::RS_ID, Type::String, "dbSNP rsID")?;
        for (id, description) in [
            (F::DUPE, "Duplicate assays position."),
            (F::TRIALLELIC, "Tri-allelic assay."),
            (F::FAIL_REF, "Assay failed to map to reference."),
            (
                F::ZEROED_OUT_ASSAY,
                "Assay Zeroed out (marked as uncallable) in the Illumina Cluster File",
            ),
        ] {
            lines.push(
                VCFFilterHeaderLine::new(id, description)
                    .map_err(failure)?
                    .into(),
            );
        }

        let mut header =
            VCFHeader::fromMetaDataAndSamples(lines, vec![sample.to_owned()]).map_err(failure)?;
        header.setSequenceDictionary(dict).map_err(failure)?;
        Ok(header)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EuclideanValues {
    pub meanX: f32,
    pub meanY: f32,
    pub devX: f32,
    pub devY: f32,
}

impl EuclideanValues {
    pub fn new(meanX: f32, meanY: f32, devX: f32, devY: f32) -> Self {
        Self {
            meanX,
            meanY,
            devX,
            devY,
        }
    }
}

impl GtcToVcf<'_> {
    pub fn makeVariantContext(
        &self,
        sample: &str,
        r: &Build37ExtendedIlluminaManifestRecord,
        g: &InfiniumGTCRecord,
        egt: &InfiniumEGTFile,
        cluster: usize,
    ) -> NativeResult<VariantContext> {
        use super::illumina::infinium_vcf_fields::{GENOTYPE_VALUES, InfiniumVcfFields as F};
        use ruhtsjdk::htsjdk::variant::variantcontext::{
            VariantAttribute, VariantContextBuilder, VariantContextError, VariantContextUtils,
        };

        fn failure(error: VariantContextError) -> String {
            match error.getMessage() {
                Some(msg) => format!("{}: {msg}", error.className()),
                None => error.className().to_owned(),
            }
        }
        fn row<T>(values: &[T], index: usize) -> NativeResult<&T> {
            values.get(index).ok_or_else(|| {
                format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
                    values.len()
                ).into()
            })
        }

        let a = r.getAlleleA()?;
        let b = r.getAlleleB()?;
        let reference = r.getRefAllele()?;
        let chr = r.getB37Chr();
        let position = r.getB37Pos().ok_or(
            r#"java.lang.NullPointerException: Cannot invoke "java.lang.Integer.intValue()" because "position" is null"#,
        )?;
        let end = position.wrapping_add(reference.length()).wrapping_sub(1);

        let mut alleles = vec![reference.clone()];
        if a == b {
            return Err(format!(
                "picard.PicardException: Found same allele ({}) for A and B ",
                a.getDisplayString()
            )
            .into());
        }
        for alt in [a, b] {
            if !reference.equalsWithReferenceState(alt, true) {
                alleles.push(alt.clone());
            }
        }

        let genotype = self.getGenotype(sample, g, r, a, b)?;
        let mut builder = VariantContextBuilder::new();
        builder
            .source(r.getName())
            .chr(chr)
            .start(position.into())
            .stop(end.into())
            .alleles(alleles)
            .log10PError(VariantContext::NO_LOG10_PERROR)
            .id(r.getName())
            .genotypeList([genotype.clone()]);
        VariantContextUtils::calculateChromosomeCountsForBuilder(&mut builder, false)
            .map_err(failure)?;

        builder
            .attribute(F::ALLELE_A, a.clone())
            .attribute(F::ALLELE_B, b.clone())
            .attribute(F::ILLUMINA_STRAND, r.getIlmnStrand().name())
            .attribute(
                F::PROBE_A,
                r.getAlleleAProbeSeq()
                    .map_or(VariantAttribute::Null, VariantAttribute::from),
            )
            .attribute(
                F::PROBE_B,
                r.getAlleleBProbeSeq()
                    .map_or(VariantAttribute::Null, VariantAttribute::from),
            )
            .attribute(F::BEADSET_ID, r.getBeadSetId())
            .attribute(F::ILLUMINA_CHR, r.getChr()?)
            .attribute(F::ILLUMINA_POS, r.getPosition())
            .attribute(F::ILLUMINA_BUILD, r.getGenomeBuild());
        let source = r.getSource().ok_or(concat!(
            "java.lang.NullPointerException: Cannot invoke \"String.replace(char, char)\" ",
            "because the return value of \"picard.arrays.illumina.",
            "Build37ExtendedIlluminaManifestRecord.getSource()\" is null"
        ))?;
        builder.attribute(F::SOURCE, source.replace(';', ",").replace(' ', "_"));
        let score = *row(&egt.totalScore, cluster)?;
        builder.attribute(F::GC_SCORE, Self::formatFloatForVcf(score));
        for gt in GENOTYPE_VALUES::VALUES {
            let i = gt.ordinal() as usize;
            let n = row(&egt.n, cluster)?[i];
            let dev_r = row(&egt.devR, cluster)?[i];
            let mean_r = row(&egt.meanR, cluster)?[i];
            let dev_theta = row(&egt.devTheta, cluster)?[i];
            let mean_theta = row(&egt.meanTheta, cluster)?[i];
            let xy = self.polarToEuclidean(mean_r, dev_r, mean_theta, dev_theta);
            builder.attribute(F::N[i], n);
            for (key, value) in [
                (F::DEV_R[i], dev_r),
                (F::MEAN_R[i], mean_r),
                (F::DEV_THETA[i], dev_theta),
                (F::MEAN_THETA[i], mean_theta),
                (F::DEV_X[i], xy.devX),
                (F::MEAN_X[i], xy.meanX),
                (F::DEV_Y[i], xy.devY),
                (F::MEAN_Y[i], xy.meanY),
            ] {
                builder.attribute(key, Self::formatFloatForVcf(value));
            }
        }
        if let Some(id) = r.getRsId().filter(|s| !s.is_empty()) {
            builder.attribute(F::RS_ID, id);
        }
        if score == 0.0 {
            builder.filter(F::ZEROED_OUT_ASSAY).map_err(failure)?;
            if genotype.isCalled() {
                let message = format!(
                    "Found a call (genotype: {}) on a zeroed out Assay",
                    genotype.toString()
                );
                if self.strict {
                    return Err(format!("picard.PicardException: {message}!!").into());
                }
                eprintln!(
                    "WARNING\tGtcToVcf\t{message}. This could occur if you called genotypes on a different cluster file than used here."
                );
            }
        }
        if r.isDupe() {
            builder.filter(F::DUPE).map_err(failure)?;
        }
        Ok(builder.make().map_err(failure)?)
    }

    pub fn polarToEuclidean(
        &self,
        r: f32,
        rDeviation: f32,
        theta: f32,
        thetaDeviation: f32,
    ) -> EuclideanValues {
        use std::f64::consts::FRAC_PI_2;
        // Picard promotes each operand to double before using Math.pow. In
        // particular, meanY uses the full double meanX before either is cast.
        let r = f64::from(r);
        let theta_variance = f64::from(thetaDeviation).powi(2);
        let r_variance = f64::from(rDeviation).powi(2);
        let angle = FRAC_PI_2 * f64::from(theta);
        let ratio = 1.0 + angle.tan();
        let angular = -(FRAC_PI_2 * r) * (ratio * angle.cos()).powf(-2.0);
        let radial = 1.0 / ratio;
        let shared = angular.powi(2) * theta_variance;
        let variance_x = shared + radial.powi(2) * r_variance;
        let variance_y = shared + (1.0 - radial).powi(2) * r_variance;
        let mean_x = r / ratio;
        EuclideanValues::new(
            mean_x as f32,
            (r - mean_x) as f32,
            variance_x.sqrt() as f32,
            variance_y.sqrt() as f32,
        )
    }

    pub fn getGenotype(
        &self,
        sample: &str,
        g: &InfiniumGTCRecord,
        record: &IlluminaManifestRecord,
        a: &Allele,
        b: &Allele,
    ) -> NativeResult<Genotype> {
        use super::illumina::{
            infinium_gtc_file::InfiniumGTCFile as G, infinium_vcf_fields::InfiniumVcfFields as F,
        };
        use ruhtsjdk::htsjdk::variant::variantcontext::{GenotypeBuilder, VariantAttributes};

        let alleles = match g.genotype {
            G::NO_CALL => [Allele::NO_CALL, Allele::NO_CALL],
            G::AA_CALL => [a.clone(), a.clone()],
            G::AB_CALL => [a.clone(), b.clone()],
            G::BB_CALL => [b.clone(), b.clone()],
            code => {
                return Err(format!(
                    "picard.PicardException: Unexpected genotype call [{code}] for SNP: {}",
                    record.getName().unwrap_or("null")
                )
                .into());
            }
        };
        let mut attrs = VariantAttributes::with_capacity(9);
        attrs.insert(
            F::IGC.into(),
            Self::formatFloatForVcf(g.genotypeScore).into(),
        );
        attrs.insert(F::X.into(), g.rawXIntensity.into());
        attrs.insert(F::Y.into(), g.rawYIntensity.into());
        for (key, value) in [
            (F::NORMX, g.normalizedXIntensity),
            (F::NORMY, g.normalizedYIntensity),
            (F::R, g.RIlmn),
            (F::THETA, g.thetaIlmn),
            (F::BAF, g.bAlleleFreq),
            (F::LRR, g.logRRatio),
        ] {
            attrs.insert(key.into(), Self::formatFloatForVcf(value).into());
        }
        Ok(GenotypeBuilder::createWithAttributes(
            sample, alleles, &attrs,
        ))
    }

    pub fn formatFloatForVcf(value: f32) -> String {
        if !value.is_finite() {
            return ".".into();
        }
        let wide = f64::from(value);
        if wide.abs() >= 9_007_199_254_740_992.0 {
            // DecimalFormat expands the significant digits of the promoted
            // double. Above 2^53 this can differ from printing the exact integer.
            let s = rupicard_jdk::java::lang::double::toString(wide.abs());
            let (mantissa, exponent) = s.split_once('E').expect("large finite double");
            let width = exponent.parse::<usize>().expect("positive exponent") + 1;
            let digits = mantissa.replace('.', "");
            let sign = if value.is_sign_negative() { "-" } else { "" };
            return format!("{sign}{digits:0<width$}");
        }
        // Both fixed-precision formatting and DecimalFormat use ties to even.
        let mut text = format!("{wide:.3}");
        text.truncate(text.trim_end_matches('0').trim_end_matches('.').len());
        text
    }
}

#[cfg(test)]
mod tests {
    use super::super::illumina::illumina_manifest::IlluminaManifest;
    use super::*;
    use ruhtsjdk::htsjdk::variant::variantcontext::VariantAttribute;

    #[test]
    fn decimal_format_rounds_half_even_after_float_promotion() {
        for (input, expected) in [
            (-0.0, "-0"),
            (-f32::MIN_POSITIVE, "-0"),
            (0.0625, "0.062"),
            (0.0625_f32.next_up(), "0.063"),
            (0.1875, "0.188"),
            (-0.1875, "-0.188"),
            (0.9995_f32.next_up(), "1"),
            (f32::MAX, "340282346638528860000000000000000000000"),
            (f32::NEG_INFINITY, "."),
            (f32::INFINITY, "."),
            (f32::NAN, "."),
        ] {
            assert_eq!(GtcToVcf::formatFloatForVcf(input), expected);
        }
    }

    #[test]
    fn polar_coordinates_keep_double_precision_until_the_final_cast() {
        let cli = GtcToVcf::default();
        // The last case is normalized theta=1. The cosine of Java's
        // finite PI/2 is small but nonzero.
        for (input, expected) in [
            (
                [0.9228464, 0.1, 0.13941205, 0.04408725],
                [1061240271, 1043072872, 1035932378, 1028021439],
            ),
            (
                [0.7268211, 0.1, 0.5568851, 0.02236068],
                [1051288921, 1053473933, 1027719608, 1030048183],
            ),
            (
                [0.3930402, 0.1, 0.9743582, 0.010385988],
                [1014592992, 1052864738, 1005075098, 1036336572],
            ),
            (
                [0.75, 0.1, 1.0, 0.125],
                [609470922, 1061158912, 1041681380, 1043744566],
            ),
        ] {
            let [r, dr, theta, dt] = input;
            let v = cli.polarToEuclidean(r, dr, theta, dt);
            assert_eq!(
                [v.meanX, v.meanY, v.devX, v.devY].map(f32::to_bits),
                expected
            );
        }
    }

    #[test]
    fn genotype_calls_preserve_allele_order_and_attribute_types() {
        let cli = GtcToVcf::default();
        let cols = IlluminaManifest::MANIFEST_FILE_HEADER_NAMES
            .iter()
            .enumerate()
            .map(|(i, name)| (name.to_string(), i as i32))
            .collect();
        let row = "id,probe,TOP,[A/G],1,AC,2,AG,37,1,50,diploid,human,test,1,TOP,AC,AG,12,3,+,0"
            .split(',')
            .map(|s| Some(s.to_owned()))
            .collect();
        let r = IlluminaManifestRecord::new(&cols, row, 0).unwrap();
        let a = Allele::create("G", false).unwrap();
        let b = Allele::create("A", true).unwrap();
        let mut g = InfiniumGTCRecord::new(31, 67, 0, 0.1875, 0.0, 1.0, 1.0, 1.0, f32::NAN, -0.0);
        for (code, bases) in [(0, "./."), (1, "G/G"), (2, "G/A"), (3, "A/A")] {
            g.genotype = code;
            let gt = cli.getGenotype("test", &g, &r, &a, &b).unwrap();
            assert_eq!(gt.getGenotypeString(), bases);
            assert_eq!(gt.isCalled(), code != 0);
            let attrs = gt.getExtendedAttributes();
            assert_eq!(attrs.len(), 9);
            assert_eq!(attrs["X"], VariantAttribute::Integer(31));
            assert_eq!(attrs["IGC"], VariantAttribute::String("0.188".into()));
            assert_eq!(attrs["LRR"], VariantAttribute::String("-0".into()));
            assert_eq!(attrs["BAF"], VariantAttribute::String(".".into()));
        }
        g.genotype = -1;
        assert_eq!(
            cli.getGenotype("test", &g, &r, &a, &b)
                .unwrap_err()
                .to_string(),
            "picard.PicardException: Unexpected genotype call [-1] for SNP: probe"
        );
    }
}
