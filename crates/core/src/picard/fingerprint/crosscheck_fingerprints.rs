//! Port of picard/fingerprint/CrosscheckFingerprints.java.
#![allow(non_snake_case)]
use super::{
    capped_haplotype_probabilities::CappedHaplotypeProbabilities,
    crosscheck_metric::{CrosscheckMetric as Metric, DataType, FingerprintResult as ResultType},
    fingerprint::{
        CrosscheckMode, GroupBy, MergeError, NativeFingerprint as FP, ordered_slots, spread,
    },
    fingerprint_checker::{FingerprintChecker, ReadGroupMap, TimeUnit},
    fingerprint_id_details::{FingerprintIdDetails as Id, Text},
    match_results::MatchResults,
};
use crate::picard::{
    cmdline::command_line_program::NativeResult, metrics::multilevel_metrics::MetricBean,
    util::tabbed_input_parser::TabbedInputParser,
};
pub use ruhtsjdk::htsjdk::samtools::ValidationStringency;
use ruhtsjdk::htsjdk::samtools::{
    metrics::MetricsFile,
    util::{FileExtensions, IOUtil},
};
use rupicard_jdk::java::{
    io::file::path_uri,
    lang::{j_str::JStr, throwable::JavaException},
};
use std::{
    collections::{HashMap, HashSet},
    fs::File,
    io::{self, BufWriter, Write},
    path::{Path, PathBuf},
    rc::Rc,
    sync::Arc,
};
type Key = Option<Text>;
type Pairs = Vec<(Key, Key)>;
type Indices = HashMap<PathBuf, PathBuf>;
fn err(s: impl Into<String>) -> JavaException {
    JavaException {
        class: "java.lang.IllegalArgumentException",
        message: Some(s.into().into()),
    }
}
fn npe(s: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(s.into()),
    }
}
fn txt(v: &Key) -> String {
    v.as_ref()
        .map(|s| s.to_string_lossy())
        .unwrap_or_else(|| "null".to_owned())
}
fn cell(v: &Key) -> Option<Rc<JStr>> {
    v.as_deref().map(|s| Rc::new(s.clone()))
}
fn hash(key: &Key) -> i32 {
    key.as_ref().map(|k| spread(k.hashCode())).unwrap_or(0)
}
fn merge_error(e: MergeError) -> Box<dyn std::error::Error> {
    match e {
        MergeError::Java(e) => e.into(),
        MergeError::Unsupported(e) => format!("Unsupported JDK operation: {e:?}").into(),
    }
}
fn string_order(keys: &[Key], group: bool) -> Vec<usize> {
    let hashes = keys.iter().map(hash).collect::<Vec<_>>();
    ordered_slots(&hashes, (0..keys.len()).map(Some), group, |i, j| {
        keys[i].cmp(&keys[j])
    })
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
fn reorder(map: &mut ReadGroupMap) {
    let hashes = map
        .iter()
        .map(|(id, _)| spread(id.borrow().hashCode()))
        .collect::<Vec<_>>();
    let order = ordered_slots(&hashes, (0..map.len()).map(Some), false, |i, j| i.cmp(&j));
    *map = order.into_iter().map(|i| map[i].clone()).collect()
}
fn validate_unique(names: &[Key], field: &str) -> NativeResult<()> {
    let mut seen = HashSet::new();
    // The Java diagnostic adds every first occurrence to its duplicates set.
    let first: Vec<_> = names.iter().filter(|k| seen.insert(*k)).map(txt).collect();
    if first.len() != names.len() {
        return Err(err(format!("After applying the mapping found in the {field} the resulting sample names must be unique when taken together with the remaining unmapped samples. Duplicates are: [{}]",first.join(", "))).into());
    }
    Ok(())
}
fn apply_names(fp: &mut ReadGroupMap, map: &Pairs, file: bool) {
    let original = fp.iter().map(|(id, _)| id.clone()).collect::<Vec<_>>();
    for id in original {
        let new = if file {
            lookup(map, &id.borrow().file)
        } else {
            lookup(map, &id.borrow().sample)
        };
        if let Some(new) = new
            && let Some(i) = fp.iter().position(|(q, _)| *q.borrow() == *id.borrow())
        {
            let (_, value) = fp.remove(i);
            id.borrow_mut().sample = new.clone();
            if let Some((_, v)) = fp.iter_mut().find(|(k, _)| *k.borrow() == *id.borrow()) {
                *v = value
            } else {
                fp.push((id, value))
            }
        }
    }
    reorder(fp);
}
fn format_lod(n: f64) -> String {
    if n.is_nan() {
        return "NaN".to_owned();
    }
    if n.is_infinite() {
        return if n.is_sign_negative() { "-∞" } else { "∞" }.to_owned();
    }
    let text = format!("{:.4}", n.abs());
    let (integral, decimal) = text.split_once('.').unwrap();
    let mut out = String::new();
    if n.is_sign_negative() {
        out.push('-')
    }
    for (i, c) in integral.chars().enumerate() {
        if i != 0 && (integral.len() - i).is_multiple_of(3) {
            out.push(',')
        }
        out.push(c)
    }
    let digits = decimal.trim_end_matches('0');
    if !digits.is_empty() {
        out.push('.');
        out.push_str(digits)
    }
    out
}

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
                npe(r#"Cannot invoke "java.util.Collection.toArray()" because "<parameter1>" is null"#)
            })?;
            let b = self.SECOND_INPUT.as_ref().ok_or_else(|| {
                npe(r#"Cannot invoke "java.util.Collection.toArray()" because "<parameter1>" is null"#)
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
        IOUtil::assertFileIsReadable(&self.HAPLOTYPE_MAP)
            .map_err(|e| format!("{}: {e}", e.className()))?;
        if let Some(p) = &self.OUTPUT {
            IOUtil::assertFileIsWritable(p).map_err(|e| format!("{}: {e}", e.className()))?
        }
        let second = self.SECOND_INPUT.as_deref().ok_or_else(|| {
            npe(r#"Cannot invoke "java.util.List.isEmpty()" because "this.SECOND_INPUT" is null"#)
        })?;
        if !second.is_empty()
            && matches!(self.CROSSCHECK_MODE, Some(CrosscheckMode::CheckSameSample))
        {
            self.CROSSCHECK_BY = Some(DataType::SAMPLE)
        }
        if let Some(p) = &self.MATRIX_OUTPUT {
            IOUtil::assertFileIsWritable(p).map_err(|e| format!("{}: {e}", e.className()))?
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
            IOUtil::assertFileIsReadable(p).map_err(|e| format!("{}: {e}", e.className()))?
        }
        let mut checker = FingerprintChecker::from_file(Some(Path::new(&self.HAPLOTYPE_MAP)))?;
        checker.setAllowDuplicateReads(self.ALLOW_DUPLICATE_READS);
        checker.setValidationStringency(self.VALIDATION_STRINGENCY);
        checker.setReferenceFasta(self.REFERENCE_SEQUENCE.as_deref());
        let mut extensions = vec!["bam", "sam", "cram"];
        extensions.extend_from_slice(FileExtensions::VCF_LIST);
        let input = self.INPUT.as_deref().ok_or_else(|| npe("INPUT is null"))?;
        let values = IOUtil::getPaths(input).map_err(|e| format!("{}: {e}", e.className()))?;
        let files = IOUtil::unrollPaths(values, &extensions)
            .map_err(|e| format!("{}: {e}", e.className()))?;
        if self.TEST_INPUT_READABILITY {
            IOUtil::assertPathsAreReadable(&files).map_err(|e| format!("{}: {e}", e.className()))?
        }
        let indices = self
            .INPUT_INDEX_MAP
            .as_deref()
            .map(|p| self.getSamplePathToIndexMap(p, "INPUT_INDEX_MAP"))
            .transpose()?;
        let paths2 = IOUtil::getPaths(second).map_err(|e| format!("{}: {e}", e.className()))?;
        let indices2 = self
            .SECOND_INPUT_INDEX_MAP
            .as_deref()
            .map(|p| self.getSamplePathToIndexMap(p, "SECOND_INPUT_INDEX_MAP"))
            .transpose()?;
        let files2 = IOUtil::unrollPaths(paths2, &extensions)
            .map_err(|e| format!("{}: {e}", e.className()))?;
        if self.TEST_INPUT_READABILITY {
            IOUtil::assertPathsAreReadable(&files2)
                .map_err(|e| format!("{}: {e}", e.className()))?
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
        let mut metrics = Vec::new();
        let unexpected = if second.is_empty() {
            let by = FP::getFingerprintIdDetailsStringFunction(self.CROSSCHECK_BY)?;
            self.crossCheckGrouped(&fp, &fp, &mut metrics, by.as_ref(), self.CROSSCHECK_BY)?
        } else {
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
            match self.CROSSCHECK_MODE.as_ref().ok_or_else(||npe(r#"Cannot invoke "picard.fingerprint.Fingerprint$CrosscheckMode.ordinal()" because "this.CROSSCHECK_MODE" is null"#))?{
    CrosscheckMode::CheckSameSample=>self.checkFingerprintsBySample(&fp,&fp2,&mut metrics)?,
    CrosscheckMode::CheckAllOthers=>{
      let by=FP::getFingerprintIdDetailsStringFunction(self.CROSSCHECK_BY)?;
      self.crossCheckGrouped(&fp,&fp2,&mut metrics,by.as_ref(),self.CROSSCHECK_BY)?
    },
   }
        };
        if !self.foundNonZeroLod {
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
                .map_err(|e| format!("htsjdk.samtools.SAMException: {e}"))?
        } else {
            file.write(io::stdout().lock())?
        }
        if self.MATRIX_OUTPUT.is_some() {
            self.writeMatrix()?
        }
        Ok(if unexpected > 0 {
            self.EXIT_CODE_WHEN_MISMATCH
        } else {
            0
        })
    }
    fn capFingerprints(&self, raw: &ReadGroupMap) -> NativeResult<ReadGroupMap> {
        let mut out = Vec::with_capacity(raw.len());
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
            out.push((id.clone(), capped));
        }
        reorder(&mut out);
        Ok(out)
    }

    fn remapFingerprints(
        &self,
        fp: &mut ReadGroupMap,
        path: &str,
        field: &str,
    ) -> NativeResult<()> {
        let names = self.getStringStringMap(path, field)?;
        let mut samples = unique(fp.iter().map(|(k, _)| k.borrow().sample.clone()));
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
    fn remapFingerprintsFromFiles(&self, fp: &mut ReadGroupMap, path: &str) -> NativeResult<()> {
        let mut names = Pairs::new();
        for (k, v) in self.getStringStringMap(path, "INPUT_SAMPLE_FILE_MAP")? {
            let file = IOUtil::getPath(&txt(&v)).map_err(|_| {
                format!("picard.PicardException: Trouble reading file: {}", txt(&v))
            })?;
            let uri = Some(Arc::new(path_uri(&file)?.into()));
            if let Some(prev) = lookup(&names, &uri) {
                return Err(format!("java.lang.IllegalStateException: Duplicate key {} (attempted merging values {} and {})",txt(&uri),txt(prev),txt(&k)).into());
            }
            if k.is_none() {
                return Err(npe("").into());
            }
            names.push((uri, k));
        }
        let mut files = unique(fp.iter().map(|(id, _)| id.borrow().file.clone()));
        let mut order = Vec::new();
        let mut groups = HashMap::<Key, Vec<Key>>::new();
        let mut events = Vec::new();
        for (id, _) in fp.iter() {
            let id = id.borrow();
            if id.file.is_none() {
                return Err(npe("element cannot be mapped to a null key").into());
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
        let by_file = ordered_slots(&hashes, events, true, |a, b| order[a].cmp(&order[b]));
        for id in by_file {
            let key = &order[id];
            let samples = unique(groups[key].iter().cloned());
            if samples.len() > 1 {
                return Err(err(format!(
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
            let values = parser
                .next_fields()
                .map_err(|e| format!("picard.PicardException: {e}"))?;
            let current = parser.getCurrentLine().unwrap_or("null");
            if values.len() != 2 {
                let actual = values
                    .iter()
                    .map(|v| v.as_deref().unwrap_or("null"))
                    .collect::<Vec<_>>()
                    .join(", ");
                return Err(err(format!("Each line of the {field} must have exactly two strings separated by a tab. Found: [[{actual}]] right before [{current}], in {}",std::env::current_dir()?.join(path).display())).into());
            }
            let key = values[0].as_ref().map(|v| Arc::new(JStr::from(v.as_str())));
            let value = values[1].as_ref().map(|v| Arc::new(JStr::from(v.as_str())));
            if lookup(&rows, &key).is_some() {
                return Err(err(format!("Strings in first column of the {field} must be unique. found [{}] twice. Right before [{current}] in {}",txt(&key),std::env::current_dir()?.join(path).display())).into());
            }
            rows.push((key, value));
        }
        Ok(rows)
    }
    fn getSamplePathToIndexMap(&self, path: &str, field: &str) -> NativeResult<Indices> {
        let mut out = Indices::new();
        for (k, v) in self.getStringStringMap(path, field)? {
            let file = IOUtil::getPath(&txt(&k)).map_err(|_| {
                format!(
                    "picard.PicardException: Trouble reading file: {} for argument {field}",
                    txt(&k)
                )
            })?;
            let index = IOUtil::getPath(&txt(&v)).map_err(|_| {
                format!(
                    "picard.PicardException: Trouble reading index file: {} for argument {field}",
                    txt(&v)
                )
            })?;
            out.insert(file, index);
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
            let row=matrix.get(i).ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",matrix.len()))?;
            for value in row {
                write!(out, "\t{}", format_lod(*value))?;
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
        let lhs = FP::mergeFingerprintsBy(Some(left), Some(by)).map_err(merge_error)?;
        let rhs = FP::mergeFingerprintsBy(Some(right), Some(by)).map_err(merge_error)?;
        if self.MATRIX_OUTPUT.is_some() {
            self.crosscheckMatrix = Some(vec![vec![0.; rhs.len()]; lhs.len()]);
            self.lhsMatrixKeys
                .extend(lhs.iter().map(|(k, _)| k.borrow().group.clone()));
            self.rhsMatrixKeys
                .extend(rhs.iter().map(|(k, _)| k.borrow().group.clone()));
        }
        self.crossCheckFingerprints(&lhs, &rhs, kind, metrics)
    }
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
        for (r, (id, fp)) in left.iter().enumerate() {
            let lhs = id.borrow();
            for (c, (other, value)) in right.iter().enumerate() {
                let rhs = other.borrow();
                let a = self.resolveIndividualIfPossible(&lhs.sample);
                let b = self.resolveIndividualIfPossible(&rhs.sample);
                if !self.EXPECT_ALL_GROUPS_TO_MATCH && a.is_none() {
                    return Err(npe(
                        r#"Cannot invoke "String.equals(Object)" because "lhsMatchId" is null"#,
                    )
                    .into());
                }
                let expected = self.EXPECT_ALL_GROUPS_TO_MATCH || a == b;
                let result = FingerprintChecker::calculateMatchResultsWithOptions(
                    fp,
                    value,
                    self.LOSS_OF_HET_RATE,
                    false,
                    self.CALCULATE_TUMOR_AWARE_RESULTS,
                )?;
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
                    let row=matrix.get_mut(r).ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {r} out of bounds for length {n}"))?;
                    let width = row.len();
                    *row.get_mut(c).ok_or_else(||format!("java.lang.ArrayIndexOutOfBoundsException: Index {c} out of bounds for length {width}"))?=result.getLOD();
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
        let lhs = FP::mergeFingerprintsBy(Some(left), Some(by.as_ref())).map_err(merge_error)?;
        let rhs = FP::mergeFingerprintsBy(Some(right), Some(by.as_ref())).map_err(merge_error)?;
        let mut names = Vec::new();
        let mut seen = HashSet::new();
        let mut groups = |map: &ReadGroupMap| -> NativeResult<HashMap<Key, usize>> {
            let mut index = HashMap::new();
            let mut keys = Vec::new();
            for (i, (id, _)) in map.iter().enumerate() {
                let k = id.borrow().group.clone();
                if index.insert(k.clone(), i).is_some() {
                    return Err(format!(
                        "java.lang.IllegalStateException: Duplicate key {}",
                        txt(&k)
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
                unexpected = unexpected.wrapping_add(1);
                continue;
            };
            let (id, fp) = &lhs[i];
            let (other, value) = &rhs[j];
            if fp.entries().is_empty() || value.entries().is_empty() {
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
        _samples: &[Key],
    ) -> NativeResult<Option<Pairs>> {
        if self.SAMPLE_INDIVIDUAL_MAP.is_none() {
            return Ok(None);
        }
        Ok(Some(
            self.getStringStringMap(path, "SAMPLE_INDIVIDUAL_MAP")?,
        ))
    }
}
