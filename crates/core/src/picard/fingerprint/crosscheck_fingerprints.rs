//! Port of picard/fingerprint/CrosscheckFingerprints.java.
#![allow(non_snake_case)]
use super::{
    capped_haplotype_probabilities::CappedHaplotypeProbabilities,
    crosscheck_metric::{CrosscheckMetric as Metric, DataType, FingerprintResult as ResultType},
    fingerprint::{CrosscheckMode, GroupBy, NativeFingerprint as FP},
    fingerprint_checker::{FingerprintChecker, IdKey, ReadGroupMap, TimeUnit},
    fingerprint_id_details::{FingerprintIdDetails as Id, Text},
    match_results::MatchResults,
};
use crate::helpers::lifecycle;
use crate::helpers::paths::absolute_path;
use crate::helpers::{
    exceptions::{self, illegal_argument, null},
    hts_fingerprint::path_uri,
};
use crate::picard::{
    cmdline::command_line_program::{NativeResult, any_path, any_paths},
    metrics::multilevel_metrics::MetricBean,
    util::{
        graph_utils::{groups_order, objects_order},
        tabbed_input_parser::TabbedInputParser,
    },
};
pub use ruhtsjdk::htsjdk::samtools::ValidationStringency;
use ruhtsjdk::htsjdk::samtools::{
    metrics::MetricsFile,
    util::{FileExtensions, IOUtil, Log, LogLevel},
};
use rupicard_jdk::java::lang::j_str::JStr;
use rupicard_jdk::java::text::decimal_format::{self, DecimalFormat};
use rupicard_jdk::java::util::hash_map::JavaHashMap;
use std::sync::LazyLock;
use std::{
    cell::RefCell,
    collections::{HashMap, HashSet},
    ffi::OsString,
    fs::File,
    io::{BufWriter, Write},
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};
type Key = Option<Text>;
type Pairs = Vec<(Key, Key)>;
/// By the text of the path. Rust takes `a/./b` and `a/b` for equal, Java does not.
type Indices = HashMap<OsString, PathBuf>;
fn log() -> Log {
    lifecycle::log("CrosscheckFingerprints")
}

fn missing_keys(map: &Pairs, present: &[Key]) -> String {
    let present: HashSet<_> = present.iter().collect();
    let missing = unique(
        map.iter()
            .filter(|(key, _)| !present.contains(key))
            .map(|(key, _)| key.clone()),
    );
    missing.iter().map(txt).collect::<Vec<_>>().join(", ")
}

fn txt(v: &Key) -> String {
    v.as_ref()
        .map(|s| s.to_string_lossy())
        .unwrap_or_else(|| "null".to_owned())
}
/// `IOUtil.getPath` of a column. An empty one is null.
fn column_path(v: &Key, trouble: impl FnOnce(&str) -> String) -> NativeResult<PathBuf> {
    if v.is_none() {
        let message = r#"Cannot invoke "String.length()" because "this.input" is null"#;
        return Err(null(message).into());
    }
    let name = txt(v);
    any_path(&name).map_err(|_| exceptions::error("picard.PicardException", trouble(&name)).into())
}
fn cell(v: &Key) -> Option<Rc<JStr>> {
    v.as_deref().map(|s| Rc::new(s.clone()))
}
fn hash(key: &Key) -> i32 {
    key.as_ref().map_or(0, |k| k.hashCode())
}
fn string_order(keys: &[Key], group: bool) -> Vec<usize> {
    let hashes = keys.iter().map(hash).collect::<Vec<_>>();
    let natural = |i: usize, j: usize| keys[i].cmp(&keys[j]);
    if group {
        groups_order(&hashes, (0..keys.len()).map(Some), natural)
    } else {
        objects_order(&hashes, natural)
    }
}
fn unique(keys: impl IntoIterator<Item = Key>) -> Vec<Key> {
    let mut used = HashSet::new();
    let values: Vec<_> = keys
        .into_iter()
        .filter(|k| used.insert(k.clone()))
        .collect();
    string_order(&values, false)
        .into_iter()
        .map(|i| values[i].clone())
        .collect()
}
fn lookup<'a>(map: &'a Pairs, key: &Key) -> Option<&'a Key> {
    map.iter().find(|(k, _)| k == key).map(|(_, s)| s)
}
// Renaming removes and reinserts IDs in the map built by capFingerprints.
// Rebuilding it from iteration order would change crowded buckets.
type Capped = JavaHashMap<IdKey<Rc<RefCell<Id>>>, Rc<FP>>;

fn entries(map: Capped) -> ReadGroupMap {
    map.into_iter()
        .map(|(key, value)| (key.id, value))
        .collect()
}
fn validate_unique(names: &[Key], field: &str) -> NativeResult<()> {
    let mut seen = HashSet::new();
    // The Java diagnostic adds every first occurrence to its duplicates set.
    let first: Vec<_> = names.iter().filter(|k| seen.insert(*k)).map(txt).collect();
    if first.len() != names.len() {
        return Err(illegal_argument(format!("After applying the mapping found in the {field} the resulting sample names must be unique when taken together with the remaining unmapped samples. Duplicates are: [{}]",first.join(", "))).into());
    }
    Ok(())
}
fn apply_names(fp: &mut Capped, map: &Pairs, file: bool) {
    let original = fp.iter().map(|(key, _)| key.id.clone()).collect::<Vec<_>>();
    for id in original {
        let new = if file {
            lookup(map, &id.borrow().file)
        } else {
            lookup(map, &id.borrow().sample)
        };
        if let Some(new) = new {
            let hash = id.borrow().hashCode();
            let Some(value) = fp.remove(&IdKey::search(id.clone(), hash)) else {
                continue;
            };
            id.borrow_mut().sample = new.clone();
            let hash = id.borrow().hashCode();
            if let Some(v) = fp.get_mut(&IdKey::search(id.clone(), hash)) {
                *v = value;
            } else {
                fp.put(IdKey::distinct(id, hash), value);
            }
        }
    }
}
/// `NumberFormat.getInstance()` with at most four fraction digits.
static LOD_FORMAT: LazyLock<DecimalFormat> = LazyLock::new(|| {
    let mut format = DecimalFormat::default_instance();
    format.set_maximum_fraction_digits(4);
    format
});

pub struct CrosscheckFingerprints {
    pub INPUT: Option<Vec<String>>,
    pub INPUT_INDEX_MAP: Option<String>,
    pub REQUIRE_INDEX_FILES: bool,
    pub INPUT_SAMPLE_MAP: Option<String>,
    pub INPUT_SAMPLE_FILE_MAP: Option<String>,
    pub SECOND_INPUT: Option<Vec<String>>,
    pub SECOND_INPUT_INDEX_MAP: Option<String>,
    pub SECOND_INPUT_SAMPLE_MAP: Option<String>,
    pub SAMPLE_INDIVIDUAL_MAP: Option<String>,
    pub CROSSCHECK_MODE: Option<CrosscheckMode>,
    pub OUTPUT: Option<String>,
    pub MATRIX_OUTPUT: Option<String>,
    pub HAPLOTYPE_MAP: String,
    pub LOD_THRESHOLD: f64,
    pub CROSSCHECK_BY: Option<DataType>,
    pub NUM_THREADS: i32,
    pub CALCULATE_TUMOR_AWARE_RESULTS: bool,
    pub ALLOW_DUPLICATE_READS: bool,
    pub GENOTYPING_ERROR_RATE: f64,
    pub OUTPUT_ERRORS_ONLY: bool,
    pub LOSS_OF_HET_RATE: f64,
    pub EXPECT_ALL_GROUPS_TO_MATCH: bool,
    pub EXIT_CODE_WHEN_MISMATCH: i32,
    pub EXIT_CODE_WHEN_NO_VALID_CHECKS: i32,
    pub MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK: f64,
    pub TEST_INPUT_READABILITY: bool,
    pub REFERENCE_SEQUENCE: Option<PathBuf>,
    pub VALIDATION_STRINGENCY: ValidationStringency,
    pub headers: MetricsFile<i32>,
    crosscheckMatrix: Option<Vec<Vec<f64>>>,
    lhsMatrixKeys: Vec<Key>,
    rhsMatrixKeys: Vec<Key>,
    sampleIndividualMap: Option<Pairs>,
    foundNonZeroLod: bool,
}
impl Default for CrosscheckFingerprints {
    fn default() -> Self {
        Self {
            INPUT: None,
            INPUT_INDEX_MAP: None,
            REQUIRE_INDEX_FILES: false,
            INPUT_SAMPLE_MAP: None,
            INPUT_SAMPLE_FILE_MAP: None,
            SECOND_INPUT: None,
            SECOND_INPUT_INDEX_MAP: None,
            SECOND_INPUT_SAMPLE_MAP: None,
            SAMPLE_INDIVIDUAL_MAP: None,
            CROSSCHECK_MODE: Some(CrosscheckMode::CheckSameSample),
            OUTPUT: None,
            MATRIX_OUTPUT: None,
            HAPLOTYPE_MAP: String::new(),
            LOD_THRESHOLD: 0.,
            CROSSCHECK_BY: Some(DataType::READGROUP),
            NUM_THREADS: 1,
            CALCULATE_TUMOR_AWARE_RESULTS: true,
            ALLOW_DUPLICATE_READS: false,
            GENOTYPING_ERROR_RATE: 0.01,
            OUTPUT_ERRORS_ONLY: false,
            LOSS_OF_HET_RATE: 0.5,
            EXPECT_ALL_GROUPS_TO_MATCH: false,
            EXIT_CODE_WHEN_MISMATCH: 1,
            EXIT_CODE_WHEN_NO_VALID_CHECKS: 1,
            MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK: 3.,
            TEST_INPUT_READABILITY: true,
            REFERENCE_SEQUENCE: None,
            VALIDATION_STRINGENCY: ValidationStringency::STRICT,
            headers: MetricsFile::new(),
            crosscheckMatrix: None,
            lhsMatrixKeys: Vec::new(),
            rhsMatrixKeys: Vec::new(),
            sampleIndividualMap: None,
            foundNonZeroLod: false,
        }
    }
}
impl CrosscheckFingerprints {
    pub fn customCommandLineValidation(&self) -> NativeResult<Option<Vec<String>>> {
        if self.SECOND_INPUT.is_none() {
            for (v, name) in [
                (&self.INPUT_SAMPLE_MAP, "INPUT_SAMPLE_MAP"),
                (&self.SECOND_INPUT_SAMPLE_MAP, "SECOND_INPUT_SAMPLE_MAP"),
            ] {
                if v.is_some() {
                    return Ok(Some(vec![format!(
                        "{name} can only be used when also using SECOND_INPUT"
                    )]));
                }
            }
        }
        if self.REFERENCE_SEQUENCE.is_none() {
            let a = self.INPUT.as_ref().ok_or_else(|| {
                null(r#"Cannot invoke "java.util.Collection.toArray()" because "<parameter1>" is null"#)
            })?;
            let b = self.SECOND_INPUT.as_ref().ok_or_else(|| {
                null(r#"Cannot invoke "java.util.Collection.toArray()" because "<parameter1>" is null"#)
            })?;
            if a.iter().chain(b).any(|x| x.ends_with("cram")) {
                return Ok(Some(vec![
                    "REFERENCE must be provided when using CRAM as input.".to_owned(),
                ]));
            }
        }
        Ok(None)
    }
    pub fn doWork(&mut self) -> NativeResult<i32> {
        IOUtil::assertFileIsReadable(&self.HAPLOTYPE_MAP)?;
        if let Some(p) = &self.OUTPUT {
            IOUtil::assertFileIsWritable(p)?
        }
        let second = self.SECOND_INPUT.as_deref().ok_or_else(|| {
            null(r#"Cannot invoke "java.util.List.isEmpty()" because "this.SECOND_INPUT" is null"#)
        })?;
        if !second.is_empty()
            && matches!(self.CROSSCHECK_MODE, Some(CrosscheckMode::CheckSameSample))
        {
            log().info(["SECOND_INPUT is not empty, and CROSSCHECK_MODE==CHECK_SAME_SAMPLE. NOT doing cross-check. Will only compare each SAMPLE in INPUT against that sample in SECOND_INPUT."]);
            if !matches!(self.CROSSCHECK_BY, Some(DataType::SAMPLE)) {
                log().warn(["CROSSCHECK_BY is not SAMPLE, This doesn't make sense in non-crosscheck mode. Setting CROSSCHECK_BY to SAMPLE."]);
            }
            self.CROSSCHECK_BY = Some(DataType::SAMPLE)
        } else if !second.is_empty()
            && matches!(self.CROSSCHECK_MODE, Some(CrosscheckMode::CheckAllOthers))
        {
            log().info(["SECOND_INPUT is not empty, and CROSSCHECK_MODE==CHECK_ALL_OTHERS. Will compare fingerprints from INPUT against all the fingerprints in SECOND_INPUT."]);
        }
        let group = self.CROSSCHECK_BY.map_or("null", DataType::name);
        if let Some(p) = &self.MATRIX_OUTPUT {
            IOUtil::assertFileIsWritable(p)?
        }
        for p in [
            &self.INPUT_INDEX_MAP,
            &self.INPUT_SAMPLE_MAP,
            &self.INPUT_SAMPLE_FILE_MAP,
            &self.SECOND_INPUT_INDEX_MAP,
            &self.SECOND_INPUT_SAMPLE_MAP,
            &self.SAMPLE_INDIVIDUAL_MAP,
        ]
        .into_iter()
        .flatten()
        {
            IOUtil::assertFileIsReadable(p)?
        }
        let mut checker = FingerprintChecker::from_file(Some(Path::new(&self.HAPLOTYPE_MAP)))?;
        checker.setAllowDuplicateReads(self.ALLOW_DUPLICATE_READS);
        checker.setValidationStringency(self.VALIDATION_STRINGENCY);
        checker.setReferenceFasta(self.REFERENCE_SEQUENCE.as_deref());
        let mut extensions = vec!["bam", "sam", "cram"];
        extensions.extend_from_slice(FileExtensions::VCF_LIST);
        let input = self.INPUT.as_deref().ok_or_else(|| null("INPUT is null"))?;
        let values = any_paths(input)?;
        let files = IOUtil::unrollPaths(values, &extensions)?;
        if self.TEST_INPUT_READABILITY {
            IOUtil::assertPathsAreReadable(&files)?
        }
        let indices = self
            .INPUT_INDEX_MAP
            .as_deref()
            .map(|p| self.getSamplePathToIndexMap(p, "INPUT_INDEX_MAP"))
            .transpose()?;
        let paths2 = any_paths(second)?;
        let indices2 = self
            .SECOND_INPUT_INDEX_MAP
            .as_deref()
            .map(|p| self.getSamplePathToIndexMap(p, "SECOND_INPUT_INDEX_MAP"))
            .transpose()?;
        let files2 = IOUtil::unrollPaths(paths2, &extensions)?;
        if self.TEST_INPUT_READABILITY {
            IOUtil::assertPathsAreReadable(&files2)?
        }
        log().infoLazy(|| format!("Fingerprinting {} INPUT files.", files.len()));
        if self.REQUIRE_INDEX_FILES {
            log().info(["Forcing index files to be present for fingerprinting input files."]);
        }
        let uncapped = checker.fingerprintFiles(
            &files,
            indices.as_ref(),
            Some(self.REQUIRE_INDEX_FILES),
            self.NUM_THREADS,
            1,
            Some(TimeUnit::Days),
        )?;
        let mut fp = self.capFingerprints(&uncapped)?;
        if let Some(p) = &self.INPUT_SAMPLE_MAP {
            self.remapFingerprints(&mut fp, p, "INPUT_SAMPLE_MAP")?
        }
        if let Some(p) = &self.INPUT_SAMPLE_FILE_MAP {
            self.remapFingerprintsFromFiles(&mut fp, p)?
        }
        let fp = entries(fp);
        let mut metrics = Vec::new();
        let unexpected = if second.is_empty() {
            log().infoLazy(|| format!("Cross-checking all {group} against each other"));
            let by = FP::getFingerprintIdDetailsStringFunction(self.CROSSCHECK_BY)?;
            self.crossCheckGrouped(&fp, &fp, &mut metrics, by.as_ref(), self.CROSSCHECK_BY)?
        } else {
            log().infoLazy(|| format!("Fingerprinting {} SECOND_INPUT files.", files2.len()));
            if self.REQUIRE_INDEX_FILES {
                log().info([
                    "Forcing index files to be present for fingerprinting second input files.",
                ]);
            }
            let uncapped2 = checker.fingerprintFiles(
                &files2,
                indices2.as_ref(),
                Some(self.REQUIRE_INDEX_FILES),
                self.NUM_THREADS,
                1,
                Some(TimeUnit::Days),
            )?;
            let mut fp2 = self.capFingerprints(&uncapped2)?;
            if let Some(p) = &self.SECOND_INPUT_SAMPLE_MAP {
                self.remapFingerprints(&mut fp2, p, "SECOND_INPUT_SAMPLE_MAP")?
            }
            let fp2 = entries(fp2);
            let mode = self.CROSSCHECK_MODE.as_ref().ok_or_else(|| {
                null(r#"Cannot invoke "picard.fingerprint.Fingerprint$CrosscheckMode.ordinal()" because "this.CROSSCHECK_MODE" is null"#)
            })?;
            match mode {
                CrosscheckMode::CheckSameSample => {
                    log().info([
                        "Checking each sample in INPUT with the same sample in SECOND_INPUT.",
                    ]);
                    self.checkFingerprintsBySample(&fp, &fp2, &mut metrics)?
                }
                CrosscheckMode::CheckAllOthers => {
                    log().infoLazy(|| {
                        format!("Checking each {group} in INPUT with each {group} in SECOND_INPUT.")
                    });
                    let by = FP::getFingerprintIdDetailsStringFunction(self.CROSSCHECK_BY)?;
                    self.crossCheckGrouped(
                        &fp,
                        &fp2,
                        &mut metrics,
                        by.as_ref(),
                        self.CROSSCHECK_BY,
                    )?
                }
            }
        };
        if !self.foundNonZeroLod {
            log().error(["No non-zero results found. This is likely an error. Probable cause: there are no reads or variants at fingerprinting sites "]);
            return Ok(self.EXIT_CODE_WHEN_NO_VALID_CHECKS);
        }
        let mut file = MetricsFile::<i32>::new();
        for h in self.headers.getHeaders() {
            file.addHeader(h.clone())
        }
        for metric in metrics {
            file.addMetric(metric.to_metric_base())
        }
        if let Some(p) = &self.OUTPUT {
            file.writeFile(p)
                .map_err(|e| exceptions::metrics_file(p, e))?
        } else {
            file.write(crate::helpers::lifecycle::system_out())?
        }
        if self.MATRIX_OUTPUT.is_some() {
            self.writeMatrix()
                .map_err(|e| exceptions::unchecked("java.lang.RuntimeException", e))?
        }
        Ok(if unexpected > 0 {
            log().warnLazy(|| format!("{unexpected} {group}s did not relate as expected."));
            self.EXIT_CODE_WHEN_MISMATCH
        } else {
            log().infoLazy(|| format!("All {group}s are related as expected."));
            0
        })
    }
    fn capFingerprints(&self, raw: &ReadGroupMap) -> NativeResult<Capped> {
        let mut out = Capped::new();
        for (id, input) in raw {
            let capped = Rc::new(FP::new(
                input.getSample(),
                input.getSource(),
                input.getInfo(),
            ));
            for (_, hp) in input.entries() {
                capped.add(Some(Rc::new(CappedHaplotypeProbabilities::new(
                    Some(hp.as_ref()),
                    -self.MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK,
                )?)))?
            }
            out.put(IdKey::distinct(id.clone(), id.borrow().hashCode()), capped);
        }
        Ok(out)
    }

    fn remapFingerprints(&self, fp: &mut Capped, path: &str, field: &str) -> NativeResult<()> {
        let names = self.getStringStringMap(path, field)?;
        let mut samples = unique(fp.iter().map(|(k, _)| k.id.borrow().sample.clone()));
        if Log::isEnabled(LogLevel::WARNING) {
            let missing = missing_keys(&names, &samples);
            if !missing.is_empty() {
                log().warn([format!("Some samples in first column in the {field} were not present as samples in fingerprinted file: [{missing}].")]);
            }
        }
        for (k, v) in &names {
            if let Some(i) = samples.iter().position(|s| s == k) {
                samples.remove(i);
                samples.push(v.clone());
            }
        }
        validate_unique(&samples, field)?;
        apply_names(fp, &names, false);
        Ok(())
    }
    fn remapFingerprintsFromFiles(&self, fp: &mut Capped, path: &str) -> NativeResult<()> {
        let mut names = Pairs::new();
        for (k, v) in self.getStringStringMap(path, "INPUT_SAMPLE_FILE_MAP")? {
            let file = column_path(&v, |name| format!("Trouble reading file: {name}"))?;
            let uri = Some(Arc::new(path_uri(&file)?.into()));
            if let Some(prev) = lookup(&names, &uri) {
                return Err(exceptions::error(
                    "java.lang.IllegalStateException",
                    format!(
                        "Duplicate key {} (attempted merging values {} and {})",
                        txt(&uri),
                        txt(prev),
                        txt(&k)
                    ),
                )
                .into());
            }
            if k.is_none() {
                return Err(null("").into());
            }
            names.push((uri, k));
        }
        let mut files = unique(fp.iter().map(|(id, _)| id.id.borrow().file.clone()));
        if Log::isEnabled(LogLevel::WARNING) {
            let missing = missing_keys(&names, &files);
            if !missing.is_empty() {
                log().warn([format!("Some samples from the first column in INPUT_SAMPLE_FILE_MAP were not found: [{missing}]")]);
            }
        }
        let mut order = Vec::new();
        let mut groups = HashMap::<Key, Vec<Key>>::new();
        let mut events = Vec::new();
        for (id, _) in fp.iter() {
            let id = id.id.borrow();
            if id.file.is_none() {
                return Err(null("element cannot be mapped to a null key").into());
            }
            let values = groups.entry(id.file.clone()).or_default();
            if values.is_empty() {
                events.push(Some(order.len()));
                order.push(id.file.clone());
            } else {
                events.push(None)
            }
            values.push(id.sample.clone());
        }
        let hashes = order.iter().map(hash).collect::<Vec<_>>();
        let by_file = groups_order(&hashes, events, |a, b| order[a].cmp(&order[b]));
        for id in by_file {
            let key = &order[id];
            let samples = unique(groups[key].iter().cloned());
            if samples.len() > 1 {
                return Err(illegal_argument(format!(
                    "fingerprinting file ({}in INPUT_SAMPLE_FILE_MAP contains multiple samples: {}",
                    txt(key),
                    samples.iter().map(txt).collect::<String>()
                ))
                .into());
            }
            // The Java code removes a sample ID from the list of file names.
            if let Some(pos) = files.iter().position(|f| f == &groups[key][0]) {
                files.remove(pos);
                files.push(lookup(&names, key).cloned().flatten());
            }
        }
        validate_unique(&files, "INPUT_SAMPLE_FILE_MAP")?;
        apply_names(fp, &names, true);
        Ok(())
    }
    fn getStringStringMap(&self, path: &str, field: &str) -> NativeResult<Pairs> {
        let mut rows = Pairs::new();
        let mut parser = TabbedInputParser::files(false, &[path.to_owned()])?;
        while parser.has_next()? {
            let values = parser.next_fields()?;
            let current = parser.getCurrentLine().unwrap_or("null");
            if values.len() != 2 {
                let actual = values
                    .iter()
                    .map(|v| v.as_deref().unwrap_or("null"))
                    .collect::<Vec<_>>()
                    .join(", ");
                return Err(illegal_argument(format!("Each line of the {field} must have exactly two strings separated by a tab. Found: [[{actual}]] right before [{current}], in {}",absolute_path(path.as_ref()).display())).into());
            }
            let key = values[0].as_ref().map(|v| Arc::new(JStr::from(v.as_str())));
            let value = values[1].as_ref().map(|v| Arc::new(JStr::from(v.as_str())));
            if lookup(&rows, &key).is_some() {
                return Err(illegal_argument(format!("Strings in first column of the {field} must be unique. found [{}] twice. Right before [{current}] in {}",txt(&key),absolute_path(path.as_ref()).display())).into());
            }
            rows.push((key, value));
        }
        Ok(rows)
    }
    fn getSamplePathToIndexMap(&self, path: &str, field: &str) -> NativeResult<Indices> {
        let mut out = Indices::new();
        for (k, v) in self.getStringStringMap(path, field)? {
            let file = column_path(&k, |name| {
                format!("Trouble reading file: {name} for argument {field}")
            })?;
            let index = column_path(&v, |name| {
                format!("Trouble reading index file: {name} for argument {field}")
            })?;
            out.insert(file.into(), index);
        }
        Ok(out)
    }
    fn writeMatrix(&self) -> NativeResult<()> {
        let file = File::create(
            self.MATRIX_OUTPUT
                .as_ref()
                .ok_or("java.lang.NullPointerException")?,
        )?;
        let mut out = BufWriter::new(file);
        write!(
            out,
            "{}",
            self.CROSSCHECK_BY
                .ok_or("java.lang.NullPointerException")?
                .name()
        )?;
        for k in &self.rhsMatrixKeys {
            write!(out, "\t{}", txt(k))?;
        }
        writeln!(out)?;
        for (i, k) in self.lhsMatrixKeys.iter().enumerate() {
            write!(out, "{}", txt(k))?;
            let matrix = self
                .crosscheckMatrix
                .as_ref()
                .ok_or("java.lang.NullPointerException")?;
            let row = matrix.get(i).ok_or_else(|| {
                exceptions::error(
                    "java.lang.ArrayIndexOutOfBoundsException",
                    format!("Index {i} out of bounds for length {}", matrix.len()),
                )
            })?;
            for value in row {
                write!(out, "\t{}", decimal_format::format(&LOD_FORMAT, *value))?;
            }
            writeln!(out)?;
        }
        out.flush()?;
        Ok(())
    }
    fn crossCheckGrouped(
        &mut self,
        left: &ReadGroupMap,
        right: &ReadGroupMap,
        metrics: &mut Vec<Metric>,
        by: &GroupBy<'_>,
        kind: Option<DataType>,
    ) -> NativeResult<i32> {
        let lhs = FP::mergeFingerprintsBy(Some(left), Some(by))?;
        let rhs = FP::mergeFingerprintsBy(Some(right), Some(by))?;
        if Log::isEnabled(LogLevel::WARNING) {
            for (side, groups) in [("LEFT", &lhs), ("RIGHT", &rhs)] {
                for (id, fp) in groups {
                    if fp.is_empty() {
                        log().warnLazy(|| {
                            let id = id.borrow();
                            let group = txt(&id.group);
                            format!("{group} was not fingerprinted in {side} group.  It probably has no calls/reads overlapping fingerprinting sites.")
                        });
                    }
                }
            }
        }
        if self.MATRIX_OUTPUT.is_some() {
            self.crosscheckMatrix = Some(vec![vec![0.; rhs.len()]; lhs.len()]);
            self.lhsMatrixKeys
                .extend(lhs.iter().map(|(k, _)| k.borrow().group.clone()));
            self.rhsMatrixKeys
                .extend(rhs.iter().map(|(k, _)| k.borrow().group.clone()));
        }
        self.crossCheckFingerprints(&lhs, &rhs, kind, metrics)
    }
    // Equivalence: EQP-FINGERPRINT-PAIRS
    fn crossCheckFingerprints(
        &mut self,
        left: &ReadGroupMap,
        right: &ReadGroupMap,
        kind: Option<DataType>,
        metrics: &mut Vec<Metric>,
    ) -> NativeResult<i32> {
        let mut unexpected = 0_i32;
        if let Some(p) = &self.SAMPLE_INDIVIDUAL_MAP {
            let names = unique(
                left.iter()
                    .chain(right.iter())
                    .map(|(id, _)| id.borrow().sample.clone()),
            );
            self.sampleIndividualMap = self.buildSampleIndividualsMap(p, &names)?;
        }
        let mut prepared = scores(
            left,
            right,
            self.LOSS_OF_HET_RATE,
            self.CALCULATE_TUMOR_AWARE_RESULTS,
        );
        let mut checks = 0u64;
        for (r, (id, fp)) in left.iter().enumerate() {
            let lhs = id.borrow();
            for (c, (other, value)) in right.iter().enumerate() {
                let rhs = other.borrow();
                let a = self.resolveIndividualIfPossible(&lhs.sample);
                let b = self.resolveIndividualIfPossible(&rhs.sample);
                if !self.EXPECT_ALL_GROUPS_TO_MATCH && a.is_none() {
                    return Err(null(
                        r#"Cannot invoke "String.equals(Object)" because "lhsMatchId" is null"#,
                    )
                    .into());
                }
                let expected = self.EXPECT_ALL_GROUPS_TO_MATCH || a == b;
                let result = if let Some([same, swap, tn, nt]) =
                    prepared.as_mut().and_then(Iterator::next)
                {
                    MatchResults::new(
                        value.getSource(),
                        cell(&value.getSample()),
                        same,
                        swap,
                        tn,
                        nt,
                        None,
                    )?
                } else {
                    FingerprintChecker::calculateMatchResultsWithOptions(
                        fp,
                        value,
                        self.LOSS_OF_HET_RATE,
                        false,
                        self.CALCULATE_TUMOR_AWARE_RESULTS,
                    )?
                };
                let classification = self.getMatchResults(expected, &result);
                if !self.OUTPUT_ERRORS_ONLY || classification.isExpected() != Some(true) {
                    metrics.push(self.getMatchDetails(classification, &result, &lhs, &rhs, kind));
                }
                if classification.isExpected() == Some(false) {
                    unexpected = unexpected.wrapping_add(1);
                }
                self.foundNonZeroLod |= result.getLOD() != 0.;
                if let Some(matrix) = &mut self.crosscheckMatrix {
                    let n = matrix.len();
                    let row = matrix.get_mut(r).ok_or_else(|| {
                        exceptions::error(
                            "java.lang.ArrayIndexOutOfBoundsException",
                            format!("Index {r} out of bounds for length {n}"),
                        )
                    })?;
                    let width = row.len();
                    *row.get_mut(c).ok_or_else(|| {
                        exceptions::error(
                            "java.lang.ArrayIndexOutOfBoundsException",
                            format!("Index {c} out of bounds for length {width}"),
                        )
                    })? = result.getLOD();
                }
                checks = checks.wrapping_add(1);
                if checks.is_multiple_of(100_000) {
                    log().infoLazy(|| {
                        format!(
                            "Compared {checks} of {}",
                            left.len() as u64 * right.len() as u64
                        )
                    });
                }
            }
        }
        Ok(unexpected)
    }
    fn checkFingerprintsBySample(
        &mut self,
        left: &ReadGroupMap,
        right: &ReadGroupMap,
        metrics: &mut Vec<Metric>,
    ) -> NativeResult<i32> {
        let mut unexpected = 0_i32;
        let by = FP::getFingerprintIdDetailsStringFunction(Some(DataType::SAMPLE))?;
        let lhs = FP::mergeFingerprintsBy(Some(left), Some(by.as_ref()))?;
        let rhs = FP::mergeFingerprintsBy(Some(right), Some(by.as_ref()))?;
        let mut names = Vec::new();
        let mut seen = HashSet::new();
        let mut groups = |map: &ReadGroupMap| -> NativeResult<HashMap<Key, usize>> {
            let mut index = HashMap::new();
            let mut keys = Vec::new();
            for (i, (id, _)) in map.iter().enumerate() {
                let k = id.borrow().group.clone();
                if index.insert(k.clone(), i).is_some() {
                    return Err(exceptions::error(
                        "java.lang.IllegalStateException",
                        format!("Duplicate key {}", txt(&k)),
                    )
                    .into());
                }
                keys.push(k);
            }
            for i in string_order(&keys, false) {
                if seen.insert(keys[i].clone()) {
                    names.push(keys[i].clone());
                }
            }
            Ok(index)
        };
        let first = groups(&lhs)?;
        let second = groups(&rhs)?;
        for name in names {
            let (Some(&i), Some(&j)) = (first.get(&name), second.get(&name)) else {
                log().errorLazy(|| {
                    format!(
                        "sample {} is missing from {} group",
                        txt(&name),
                        if first.contains_key(&name) {
                            "RIGHT"
                        } else {
                            "LEFT"
                        }
                    )
                });
                unexpected = unexpected.wrapping_add(1);
                continue;
            };
            let (id, fp) = &lhs[i];
            let (other, value) = &rhs[j];
            if fp.is_empty() || value.is_empty() {
                log().errorLazy(|| {
                    let side = if fp.is_empty() { "LEFT" } else { "RIGHT" };
                    format!("sample {} from {side} group was not fingerprinted.  Probably there are no reads/variants at fingerprinting sites.", txt(&name))
                });
                unexpected = unexpected.wrapping_add(1);
            }
            let result = FingerprintChecker::calculateMatchResultsWithOptions(
                fp,
                value,
                self.LOSS_OF_HET_RATE,
                false,
                self.CALCULATE_TUMOR_AWARE_RESULTS,
            )?;
            let class = self.getMatchResults(true, &result);
            if !self.OUTPUT_ERRORS_ONLY || class.isExpected() == Some(false) {
                metrics.push(self.getMatchDetails(
                    class,
                    &result,
                    &id.borrow(),
                    &other.borrow(),
                    Some(DataType::SAMPLE),
                ));
            }
            if class.isExpected() == Some(false) {
                unexpected = unexpected.wrapping_add(1);
            }
            if result.getLOD() == 0. {
                log().error(["LOD score of zero found when checking sample fingerprints.  Probably there are no reads/variants at fingerprinting sites for one of the samples"]);
                unexpected = unexpected.wrapping_add(1);
            } else {
                self.foundNonZeroLod = true;
            }
        }
        Ok(unexpected)
    }
    fn getMatchDetails(
        &self,
        class: ResultType,
        results: &MatchResults,
        lhs: &Id,
        rhs: &Id,
        kind: Option<DataType>,
    ) -> Metric {
        Metric {
            LEFT_GROUP_VALUE: cell(&lhs.group),
            RIGHT_GROUP_VALUE: cell(&rhs.group),
            RESULT: Some(class),
            DATA_TYPE: kind,
            LOD_SCORE: Some(Rc::new(results.getLOD())),
            LOD_SCORE_TUMOR_NORMAL: Some(Rc::new(results.getLodTN())),
            LOD_SCORE_NORMAL_TUMOR: Some(Rc::new(results.getLodNT())),
            LEFT_RUN_BARCODE: cell(&lhs.runBarcode),
            LEFT_LANE: lhs.runLane.as_deref().copied().map(Rc::new),
            LEFT_MOLECULAR_BARCODE_SEQUENCE: cell(&lhs.molecularBarcode),
            LEFT_LIBRARY: cell(&lhs.library),
            LEFT_SAMPLE: cell(&lhs.sample),
            LEFT_FILE: cell(&lhs.file),
            RIGHT_RUN_BARCODE: cell(&rhs.runBarcode),
            RIGHT_LANE: rhs.runLane.as_deref().copied().map(Rc::new),
            RIGHT_MOLECULAR_BARCODE_SEQUENCE: cell(&rhs.molecularBarcode),
            RIGHT_LIBRARY: cell(&rhs.library),
            RIGHT_SAMPLE: cell(&rhs.sample),
            RIGHT_FILE: cell(&rhs.file),
        }
    }
    fn getMatchResults(&self, expected: bool, result: &MatchResults) -> ResultType {
        let lod = result.getLOD();
        if expected {
            if lod < self.LOD_THRESHOLD {
                ResultType::UNEXPECTED_MISMATCH
            } else if lod > -self.LOD_THRESHOLD {
                ResultType::EXPECTED_MATCH
            } else {
                ResultType::INCONCLUSIVE
            }
        } else if lod > -self.LOD_THRESHOLD {
            ResultType::UNEXPECTED_MATCH
        } else if lod < self.LOD_THRESHOLD {
            ResultType::EXPECTED_MISMATCH
        } else {
            ResultType::INCONCLUSIVE
        }
    }
    fn resolveIndividualIfPossible(&self, id: &Key) -> Key {
        self.sampleIndividualMap
            .as_ref()
            .and_then(|m| lookup(m, id))
            .unwrap_or(id)
            .clone()
    }
    fn buildSampleIndividualsMap(
        &self,
        path: &str,
        samples: &[Key],
    ) -> NativeResult<Option<Pairs>> {
        if self.SAMPLE_INDIVIDUAL_MAP.is_none() {
            return Ok(None);
        }
        let map = self.getStringStringMap(path, "SAMPLE_INDIVIDUAL_MAP")?;
        if Log::isEnabled(LogLevel::WARNING) {
            let known: HashSet<_> = map.iter().map(|(sample, _)| sample).collect();
            let present: HashSet<_> = samples.iter().collect();
            for (_, individual) in &map {
                if present.contains(individual) {
                    log().warn([format!(
                        "Sample {} is used as an individual ID in {path}",
                        txt(individual)
                    )]);
                }
            }
            for sample in samples {
                if !known.contains(sample) {
                    log().warn([format!(
                        "Sample {} in input data not found in {path}",
                        txt(sample)
                    )]);
                }
            }
            for (sample, _) in &map {
                if !present.contains(sample) {
                    log().warn([format!(
                        "Sample {} in {path} not found in input data",
                        txt(sample)
                    )]);
                }
            }
        }
        Ok(Some(map))
    }
}

// Equivalence: EQP-FINGERPRINT-PAIRS
/// Only the capped, immutable inputs of crossCheckFingerprints. The block
/// number is its rank in the largest fingerprint, never an address order.
struct Call {
    rank: usize,
    likelihood: [f64; 3],
    posterior: [f64; 3],
    evidence: f64,
    normal: [f64; 3],
    normal_evidence: f64,
}

type Score = [f64; 4];

// Equivalence: EQP-FINGERPRINT-PAIRS
fn score(left: &[Call], right: &[Call], tumor: bool) -> Score {
    use crate::picard::util::math_util::Log10;
    let given = |likelihood: [f64; 3], other: &Call| {
        let mut sum = 0.;
        for (a, b) in likelihood.into_iter().zip(other.posterior) {
            sum += a * b;
        }
        Log10::get_log_value(sum)
    };
    let [mut same, mut swap, mut tn, mut nt] = [0.; 4];
    let mut remaining = left;
    for b in right {
        while remaining.first().is_some_and(|a| a.rank < b.rank) {
            remaining = &remaining[1..];
        }
        let Some(a) = remaining.first() else { break };
        if a.rank == b.rank {
            same += given(a.likelihood, b);
            swap += a.evidence + b.evidence;
            if tumor {
                tn += given(a.normal, b) - a.normal_evidence - b.evidence;
                nt += given(b.normal, a) - b.normal_evidence - a.evidence;
            }
        }
    }
    [same, swap, tn, nt]
}

// Equivalence: EQP-FINGERPRINT-PAIRS
fn scores(
    left: &ReadGroupMap,
    right: &ReadGroupMap,
    loh: f64,
    tumor: bool,
) -> Option<impl Iterator<Item = Score> + use<>> {
    use super::haplotype_probabilities::HaplotypeProbabilities;
    use super::haplotype_probability_of_normal_given_tumor::HaplotypeProbabilityOfNormalGivenTumor as Tumor;
    use ruhtsjdk::htsjdk::samtools::util::parallelism;
    let count = left.len().checked_mul(right.len())?;
    if count < 4 {
        return None;
    }
    let largest = left
        .iter()
        .chain(right)
        .max_by_key(|(_, fp)| fp.len())?
        .1
        .entries();
    let mut ranks = HashMap::with_capacity(largest.len());
    for (i, (block, _)) in largest.iter().enumerate() {
        if block.borrow().is_below_zero() {
            return None;
        }
        ranks.insert(Rc::as_ptr(block), i);
    }
    let mut seen = HashMap::new();
    let mut budget = 1_000_000usize;
    let mut prepare = |fp: &Rc<FP>| -> Option<Arc<Vec<Call>>> {
        let key = Rc::as_ptr(fp);
        if let Some(calls) = seen.get(&key) {
            return Some(Arc::clone(calls));
        }
        budget = budget.checked_sub(fp.len())?;
        let mut calls = Vec::with_capacity(fp.len());
        for (block, hp) in fp.entries() {
            let rank = *ranks.get(&Rc::as_ptr(&block))?;
            if !Rc::ptr_eq(&block, &hp.getHaplotype()?)
                || !(hp.as_ref() as &dyn std::any::Any).is::<CappedHaplotypeProbabilities>()
            {
                return None;
            }
            if !hp.hasEvidence().ok()? {
                continue;
            }
            let (normal, normal_evidence) = if tumor {
                let model = Tumor::new(Some(hp.clone()), loh).ok()?;
                let values = *model.getLikelihoods().ok()?.borrow();
                (values, model.shiftedLogEvidenceProbability().ok()?)
            } else {
                ([0.; 3], 0.)
            };
            calls.push(Call {
                rank,
                likelihood: *hp.getLikelihoods().ok()?.borrow(),
                posterior: hp.getPosteriorLikelihoods().ok()?.try_into().ok()?,
                evidence: hp.shiftedLogEvidenceProbability().ok()?,
                normal,
                normal_evidence,
            });
        }
        let calls = Arc::new(calls);
        seen.insert(key, calls.clone());
        Some(calls)
    };
    let mut table = |groups: &ReadGroupMap| {
        groups
            .iter()
            .map(|(_, fp)| prepare(fp))
            .collect::<Option<Vec<_>>>()
            .map(Arc::new)
    };
    let (lhs, rhs) = (table(left)?, table(right)?);
    let batch = (8192 / largest.len().max(1)).clamp(1, 256);
    let mut next = 0;
    let mut jobs = parallelism::Ordered::new();
    let mut ready = Vec::new().into_iter();
    Some(std::iter::from_fn(move || {
        if ready.len() == 0 {
            while next < count && !jobs.is_full() {
                let (l, r) = (lhs.clone(), rhs.clone());
                let range = next..count.min(next.saturating_add(batch));
                next = range.end;
                jobs.submit(move || {
                    range
                        .map(|i| score(&l[i / r.len()], &r[i % r.len()], tumor))
                        .collect::<Vec<_>>()
                });
            }
            ready = jobs.take()?.into_iter();
        }
        ready.next()
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::picard::fingerprint::{
        calculate_fingerprint_metrics::CalculateFingerprintMetrics,
        fingerprint_id_details::FingerprintIdDetails as Id,
        haplotype_block::HaplotypeBlock,
        haplotype_probabilities::{HaplotypeProbabilities, SharedBlock},
        haplotype_probabilities_from_genotype::HaplotypeProbabilitiesFromGenotype as GT,
        haplotype_probabilities_from_sequence::HaplotypeProbabilitiesFromSequence as Seq,
        snp::NativeSnp,
    };
    use commons_math::random::MersenneTwister;
    use ruhtsjdk::htsjdk::tribble::util::RunningStat;
    use std::cell::RefCell;

    #[test]
    fn renaming_samples_preserves_the_capped_map() {
        // HashMap with -XX:hashCode=2. The names tie until Aa becomes
        // Cc, adding 64 to the hash without leaving the crowded bucket.
        let sample = |name: &str| Some(Arc::new(JStr::from(name)));
        let raw = (0..16)
            .map(|i| {
                let library = (0..4)
                    .map(|bit| if i & (1 << bit) == 0 { "Aa" } else { "BB" })
                    .collect::<String>();
                let mut id = Id::new();
                id.sample = sample(if i % 3 == 0 { "Aa" } else { "BB" });
                id.library = sample(&library);
                (
                    Rc::new(RefCell::new(id)),
                    Rc::new(FP::new(None, None, None)),
                )
            })
            .collect();
        let mut capped = CrosscheckFingerprints::default()
            .capFingerprints(&raw)
            .unwrap();
        apply_names(&mut capped, &vec![(sample("Aa"), sample("Cc"))], false);
        let order = entries(capped)
            .iter()
            .map(|(id, _)| raw.iter().position(|(key, _)| Rc::ptr_eq(id, key)).unwrap())
            .collect::<Vec<_>>();
        assert_eq!(
            order,
            [7, 3, 1, 12, 15, 6, 9, 0, 2, 4, 5, 8, 10, 11, 13, 14]
        );
    }

    struct Random(u64);
    impl Random {
        fn below(&mut self, n: usize) -> usize {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 20) as usize % n
        }
        fn pick<T: Copy>(&mut self, of: &[T]) -> T {
            of[self.below(of.len())]
        }
    }

    /// Up to 150 blocks of one or two SNPs; with `below`, some lie at a negative position.
    fn blocks(random: &mut Random, below: bool) -> Vec<(SharedBlock, Rc<NativeSnp>)> {
        let count = 1 + random.pick(&[3, 40, 150]);
        let place = |i: usize| (i as i32 - if below { 20 } else { -1 }) * 1000;
        let mut make = |i: usize| {
            let maf = random.pick(&[1e-9, 0.01, 0.2, 0.37, 0.5]);
            let mut block = HaplotypeBlock::new(maf);
            let chrom = Some(Rc::new(["c1", "c2"][i % 2].into()));
            let mut first = None;
            for part in 0..1 + i32::from(i.is_multiple_of(5)) {
                let name = Some(Rc::new(format!("rs{i}.{part}").as_str().into()));
                let at = place(i) + part;
                let snp = NativeSnp::new(name, chrom.clone(), at, b'A', b'C', maf, None).unwrap();
                let snp = Rc::new(snp);
                block.addSnp(Some(snp.clone())).unwrap();
                first.get_or_insert(snp);
            }
            (Rc::new(RefCell::new(block)), first.unwrap())
        };
        (0..count).map(&mut make).collect()
    }

    /// Reads from none to so many that a likelihood is zero, or a genotype, for most of the blocks.
    fn fingerprint(random: &mut Random, blocks: &[(SharedBlock, Rc<NativeSnp>)]) -> FP {
        let fp = FP::new(None, None, None);
        let deep = random.pick(&[1, 5, 40, 400]);
        let called = random.below(4) == 0;
        for (block, snp) in blocks {
            if random.below(12) == 0 {
                continue;
            }
            let model: Rc<dyn HaplotypeProbabilities> = if called {
                let mut p = [0.; 3].map(|_: f64| random.pick(&[0., 1e-12, 0.1, 1. / 3.]));
                p[random.below(3)] = 1.;
                Rc::new(GT::new(
                    Some(snp.clone()),
                    Some(block.clone()),
                    p[0],
                    p[1],
                    p[2],
                ))
            } else {
                let model = Seq::new(Some(block.clone()));
                let bases = random.pick(&[&b"A"[..], b"C", b"AC", b"AACG"]);
                for _ in 0..random.below(deep + 1) {
                    let quality = random.pick(&[2, 11, 20, 30, 41, 60]);
                    model
                        .addToProbs(Some(snp), random.pick(bases), quality)
                        .unwrap();
                }
                Rc::new(model)
            };
            fp.add(Some(model)).unwrap();
        }
        fp
    }

    fn capped(fp: &FP, cap: f64) -> Rc<FP> {
        let out = FP::new(None, None, None);
        for (_, model) in fp.entries() {
            let model = CappedHaplotypeProbabilities::new(Some(model.as_ref()), cap).unwrap();
            out.add(Some(Rc::new(model))).unwrap();
        }
        Rc::new(out)
    }

    #[test]
    fn prepared_pairs_have_the_bits_of_single_pairs() {
        let mut random = Random(77);
        let (mut pairs, mut refused) = (0, 0);
        for round in 0..50 {
            let below = round % 10 == 9;
            let blocks = blocks(&mut random, below);
            let cap = random.pick(&[-3., -1., -10., -300.]);
            let mut group = |n: usize| -> ReadGroupMap {
                let entry = |_| {
                    let fp = capped(&fingerprint(&mut random, &blocks), cap);
                    (Rc::new(RefCell::new(Id::new())), fp)
                };
                (0..n).map(entry).collect()
            };
            let (mut left, right) = (group(1 + round % 7), group(2 + round % 5));
            // A group of files can be compared with itself.
            left.extend(right.iter().take(round % 3).cloned());
            let loh = random.pick(&[0., 0.01, 0.5, 1.]);
            let tumor = random.below(4) > 0;
            let Some(found) = scores(&left, &right, loh, tumor) else {
                refused += 1;
                continue;
            };
            assert!(!below || blocks.len() < 2, "round {round}");
            let found: Vec<_> = found.collect();
            assert_eq!(found.len(), left.len() * right.len());
            let all = left.iter().flat_map(|l| right.iter().map(move |r| (l, r)));
            for (((_, l), (_, r)), [same, swap, tn, nt]) in all.zip(found) {
                let one =
                    FingerprintChecker::calculateMatchResultsWithOptions(l, r, loh, false, tumor)
                        .unwrap();
                let new = MatchResults::new(r.getSource(), None, same, swap, tn, nt, None).unwrap();
                let bits = |m: &MatchResults| {
                    [
                        m.getLOD(),
                        m.getLodTN(),
                        m.getLodNT(),
                        m.getSampleLikelihood(),
                    ]
                    .map(f64::to_bits)
                };
                assert_eq!(bits(&one), bits(&new), "round {round}");
                pairs += 1;
            }
        }
        assert!(pairs > 300 && refused > 3, "{pairs} {refused}");
    }

    #[test]
    fn kept_addends_give_the_bits_of_complete_trials() {
        let mut random = Random(4711);
        let (mut good, mut deep) = (0, 0);
        for round in 0..24 {
            let blocks = blocks(&mut random, round % 6 == 5);
            let fp = fingerprint(&mut random, &blocks);
            let Ok(metrics) = CalculateFingerprintMetrics::getFingerprintMetrics(&fp) else {
                continue;
            };
            let mut permutations = MersenneTwister::from_i32(42);
            let mut trials = RunningStat::new();
            for _ in 0..100 {
                let other =
                    CalculateFingerprintMetrics::randomizeFingerprint(&fp, &mut permutations)
                        .unwrap();
                let one = FingerprintChecker::calculateMatchResultsDefault(&fp, &other).unwrap();
                trials.push(one.getLOD());
            }
            let own = FingerprintChecker::calculateMatchResultsDefault(&fp, &fp).unwrap();
            let expected = own.getLOD() - trials.mean();
            assert_eq!(
                metrics.DISCRIMINATORY_POWER.to_bits(),
                expected.to_bits(),
                "round {round}: {expected}"
            );
            good += 1;
            deep += usize::from(expected > 1000.);
        }
        assert!(good > 12 && deep > 0, "{good} {deep}");
    }
}
