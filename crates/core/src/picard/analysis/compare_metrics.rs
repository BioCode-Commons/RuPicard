//! Native port of picard/analysis/CompareMetrics.java (owner: T07).
#![allow(non_snake_case)]

use crate::helpers::hts_batch::register;
use crate::helpers::{
    exceptions::{self, caused, error, raised, reason},
    lifecycle,
};
use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricField, MetricsFile, ObjectKey},
    util::{FormatValue as Cell, Histogram, IOUtil},
};
use rupicard_jdk::java::lang::throwable::JavaException;
use rupicard_jdk::java::{
    io::file::{absolute, file_name},
    lang::{double, j_str::JStr, throwable::ThrowableRef},
    util::hash_set::JavaHashSet,
};
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
};
const PICARD: &str = "picard.PicardException";
const SAM: &str = "htsjdk.samtools.SAMException";
const DIFFERENCE: &str = "picard.analysis.CompareMetrics$MetricComparisonDifferences";
const NPE: &str = "java.lang.NullPointerException";
type R<T> = Result<T, ThrowableRef>;

fn full(path: &Path) -> R<String> {
    absolute(path).map_err(|e| raised("java.io.IOException", reason(&e)))
}
pub struct Input {
    path: String,
    absolute: String,
    labels: Vec<String>,
    rows: Vec<MetricBase>,
    hist: Vec<Option<Histogram<ObjectKey>>>,
}

impl Input {
    pub fn load(path: &Path) -> R<Self> {
        let data = fs::read(path).map_err(|e| {
            raised(
                "java.io.FileNotFoundException",
                format!("{} ({})", path.display(), reason(&e)),
            )
        })?;
        let text = String::from_utf8_lossy(&data);
        // Reconstruct the header insertion order without relying on native HashSet iteration.
        let lines_text = text.replace("\r\n", "\n");
        let mut lines = lines_text.split(['\n', '\r']);
        let labels = lines
            .find(|line| line.trim().starts_with("## METRICS CLASS\t"))
            .and_then(|_| lines.next())
            .map(|line| {
                let fields = line.trim_end_matches('\t');
                // Java has no field at all in a line of tabs, and one in an empty line.
                if fields.is_empty() && !line.is_empty() {
                    return Vec::new();
                }
                fields.split('\t').map(str::to_owned).collect()
            })
            .unwrap_or_default();
        let mut file = MetricsFile::new();
        register(&mut file);
        file.read(&*data).map_err(|e| exceptions::of(&e))?;
        Ok(Self {
            path: path.to_string_lossy().into(),
            absolute: full(path)?,
            labels,
            rows: file.getMetrics().to_vec(),
            hist: file.getAllHistograms().to_vec(),
        })
    }
}
fn number(cell: &Cell) -> Option<f64> {
    match cell {
        Cell::Long(v) => Some(*v as f64),
        Cell::Int(v) => Some(f64::from(*v)),
        Cell::Short(v) => Some(f64::from(*v)),
        Cell::Double(v) => Some(*v),
        Cell::Float(v) => Some(f64::from(*v)),
        _ => None,
    }
}
fn render(v: &Cell) -> String {
    match v {
        Cell::Null => "null".into(),
        Cell::Long(x) => x.to_string(),
        Cell::Int(x) => x.to_string(),
        Cell::Short(x) => x.to_string(),
        Cell::Double(x) => double::toString(*x),
        Cell::Float(x) => double::floatToString(*x),
        Cell::Boolean(x) => x.to_string(),
        Cell::Char(x) => x.to_string(),
        Cell::String(x) | Cell::Enum(x) | Cell::Object(x) => x.clone(),
        Cell::File(x) => x.display().to_string(),
        Cell::Iso8601Date(x) => x.toString(),
        Cell::Date(v) => v.to_string(),
    }
}
fn number_cast(v: &Cell) -> ThrowableRef {
    let name = match v {
        Cell::Boolean(_) => "java.lang.Boolean",
        Cell::Char(_) => "java.lang.Character",
        Cell::String(_) => "java.lang.String",
        Cell::File(_) => "java.io.File",
        Cell::Date(_) => "java.util.Date",
        _ => "java.lang.Object",
    };
    raised(
        "java.lang.ClassCastException",
        format!(
            "class {name} cannot be cast to class java.lang.Number ({name} and java.lang.Number are in module java.base of loader 'bootstrap')"
        ),
    )
}
/// The strings in a `HashSet`, or as the keys of a `HashMap`, to which they were added one by one.
fn hash_set(values: &[String]) -> JavaHashSet<String> {
    let mut set = JavaHashSet::new();
    set.add_all(values.iter().cloned());
    set
}
/// `removeAll` with another set.
fn remove_all(set: &mut JavaHashSet<String>, other: &JavaHashSet<String>) {
    set.remove_all(other.len(), other.iter(), |x| other.contains(x));
}
fn columns(input: &Input, optional: &[String]) -> JavaHashSet<String> {
    let mut columns = JavaHashSet::from_elements(hash_set(&input.labels).into_iter());
    columns.remove_all(optional.len(), optional, |x| optional.contains(x));
    columns
}
fn differing(left: &JavaHashSet<String>, right: &JavaHashSet<String>) -> Vec<String> {
    let mut missing = JavaHashSet::from_elements(left.iter().cloned());
    remove_all(&mut missing, right);
    let mut extra = JavaHashSet::from_elements(right.iter().cloned());
    remove_all(&mut extra, left);
    missing.add_all(extra.into_iter());
    missing.into_iter().collect()
}

#[derive(Clone, Debug, PartialEq)]
pub struct SimpleResult {
    pub equal: bool,
    pub description: Option<String>,
}
impl SimpleResult {
    pub fn new(equal: bool, description: Option<String>) -> Self {
        Self { equal, description }
    }
}
#[derive(Debug, Clone, Default)]
pub struct MetricComparisonDifferences {
    pub KEY: Option<String>,
    pub METRIC: Option<String>,
    pub VALUE1: Option<Cell>,
    pub VALUE2: Option<Cell>,
}
impl MetricComparisonDifferences {
    fn bean(&self) -> MetricBase {
        MetricBase::withFields(
            DIFFERENCE,
            [
                MetricField::new("KEY", self.KEY.clone().map_or(Cell::Null, Cell::String)),
                MetricField::new(
                    "METRIC",
                    self.METRIC.clone().map_or(Cell::Null, Cell::String),
                ),
                MetricField::new("VALUE1", self.VALUE1.clone().unwrap_or(Cell::Null)),
                MetricField::new("VALUE2", self.VALUE2.clone().unwrap_or(Cell::Null)),
            ],
        )
    }
}
pub type RowKey = Vec<Option<String>>;
pub type KeyedRows<'a> = Vec<(RowKey, &'a MetricBase)>;

pub struct CompareMetrics {
    pub INPUT: Option<Vec<PathBuf>>,
    /// List.of uses different bounds diagnostics from the CLI ArrayList.
    pub immutable_input: bool,
    pub OUTPUT: Option<PathBuf>,
    pub OUTPUT_TABLE: Option<PathBuf>,
    pub METRICS_TO_IGNORE: Option<Vec<String>>,
    pub METRICS_NOT_REQUIRED: Option<Vec<String>>,
    pub METRIC_ALLOWABLE_RELATIVE_CHANGE: Option<Vec<String>>,
    pub IGNORE_HISTOGRAM_DIFFERENCES: bool,
    pub KEY: Option<Vec<String>>,
    pub differences: Vec<String>,
    pub valueDifferences: Vec<MetricComparisonDifferences>,
    pub metricClassName: String,
    pub MetricToAllowableRelativeChange: BTreeMap<String, f64>,
    pub tolerance_order: Vec<String>,
    pub headers: MetricsFile<i32>,
}
impl Default for CompareMetrics {
    fn default() -> Self {
        Self {
            INPUT: None,
            immutable_input: false,
            OUTPUT: None,
            OUTPUT_TABLE: None,
            METRICS_TO_IGNORE: None,
            METRICS_NOT_REQUIRED: None,
            METRIC_ALLOWABLE_RELATIVE_CHANGE: None,
            IGNORE_HISTOGRAM_DIFFERENCES: false,
            KEY: None,
            differences: vec![],
            valueDifferences: vec![],
            metricClassName: "Unknown".into(),
            MetricToAllowableRelativeChange: BTreeMap::new(),
            tolerance_order: vec![],
            headers: MetricsFile::new(),
        }
    }
}
impl CompareMetrics {
    pub fn customCommandLineValidation(&mut self) -> R<Option<Vec<String>>> {
        if let Some(p) = &self.OUTPUT {
            IOUtil::assertFileIsWritable(p).map_err(|e| raised(e.className(), e.getMessage()))?;
        }
        let mut errors = vec![];
        for diff in self.METRIC_ALLOWABLE_RELATIVE_CHANGE.iter().flatten() {
            let pair: Vec<_> = diff.trim_end_matches(':').split(':').collect();
            let message = if let [name, number] = pair.as_slice() {
                match double::parseDouble(&JStr::from(*number)) {
                    Ok(value) if value > 0.0 => {
                        if self
                            .MetricToAllowableRelativeChange
                            .insert((*name).to_owned(), value)
                            .is_none()
                        {
                            self.tolerance_order.push((*name).to_owned());
                        }
                        continue;
                    }
                    Ok(_) => {
                        "Value for numeric component of Argument 'METRIC_ALLOWABLE_RELATIVE_CHANGE' must be > 0.0"
                    }
                    Err(_) => {
                        "Invalid value for numeric component of Argument 'METRIC_ALLOWABLE_RELATIVE_CHANGE'"
                    }
                }
            } else {
                "Invalid value for Argument 'METRIC_ALLOWABLE_RELATIVE_CHANGE'"
            };
            errors.push(message.into());
        }
        Ok((!errors.is_empty()).then_some(errors))
    }

    pub fn compareMetricValues(
        &self,
        value1: &Cell,
        value2: &Cell,
        metricName: Option<&str>,
    ) -> R<SimpleResult> {
        let mut equal = true;
        let mut description = String::new();
        if matches!(value1, Cell::Null) || matches!(value2, Cell::Null) {
            if value1 != value2 {
                equal = false;
                description = "One of the values is null".into();
            }
        } else if let Some(x) = number(value1) {
            let y = number(value2).ok_or_else(|| number_cast(value2))?;
            let delta = if x.is_nan() && y.is_nan() { 0.0 } else { y - x };
            if delta != 0.0 {
                let relative = if x == 0.0 { f64::MAX } else { delta / x };
                description = format!(
                    "Changed by {} (relative change of {})",
                    double::toString(delta),
                    double::toString(relative)
                );
                if let Some(tol) =
                    metricName.and_then(|m| self.MetricToAllowableRelativeChange.get(m))
                {
                    let relation = if relative.abs() >= *tol {
                        equal = false;
                        "outside of"
                    } else {
                        "within"
                    };
                    description.push_str(&format!(
                        " which is {relation} the allowable relative change tolerance of {}",
                        double::toString(*tol)
                    ));
                } else {
                    equal = false;
                }
            }
        } else if value1 != value2 {
            equal = false;
        }
        Ok(SimpleResult::new(equal, Some(description)))
    }

    pub fn compareMetricsForEntry(
        &mut self,
        metric1: &MetricBase,
        metric2: &MetricBase,
        fields: &[MetricField],
        ignore: &[String],
        key: Option<&str>,
    ) -> R<i32> {
        let mut status = 0;
        for (index, field) in fields.iter().enumerate() {
            let name = &field.name;
            if ignore.contains(name) {
                continue;
            }
            let cell = |row: &MetricBase| -> R<Cell> {
                row.fields()
                    .get(index)
                    .filter(|f| f.name == *name)
                    .or_else(|| row.fields().iter().find(|f| f.name == *name))
                    .map(|f| f.value.clone())
                    .ok_or_else(|| raised("java.lang.NoSuchFieldException", name))
            };
            let x = cell(metric1)?;
            let y = cell(metric2)?;
            let result = self.compareMetricValues(&x, &y, Some(name))?;
            if !result.equal {
                status = 1;
                self.differences.push(format!(
                    "Key: {} Metric: {name} values differ. Value1: {} Value2: {} {}",
                    key.unwrap_or("null"),
                    render(&x),
                    render(&y),
                    result.description.as_deref().unwrap_or("null")
                ));
                self.valueDifferences.push(MetricComparisonDifferences {
                    KEY: key.map(str::to_owned),
                    METRIC: Some(name.clone()),
                    VALUE1: (!matches!(x, Cell::Null)).then_some(x),
                    VALUE2: (!matches!(y, Cell::Null)).then_some(y),
                });
            }
        }
        Ok(status)
    }
    pub fn buildMetricsMap<'a>(&self, metrics: &'a [MetricBase]) -> R<KeyedRows<'a>> {
        let first = metrics.first().ok_or_else(|| {
            raised(
                "java.lang.IndexOutOfBoundsException",
                "Index 0 out of bounds for length 0",
            )
        })?;
        let keys = self.KEY.as_ref().ok_or_else(|| {
            raised(
                NPE,
                r#"Cannot invoke "java.util.List.iterator()" because "this.KEY" is null"#,
            )
        })?;
        let indices: Vec<_> = keys
            .iter()
            .map(|name| {
                first
                    .fields()
                    .iter()
                    .position(|f| f.name == *name)
                    .ok_or_else(|| raised("java.lang.NoSuchFieldException", name))
            })
            .collect::<R<_>>()?;
        let mut positions = BTreeMap::new();
        let mut entries: KeyedRows<'a> = Vec::new();
        for row in metrics {
            let key: RowKey = indices
                .iter()
                .map(|&i| {
                    let label = &first.fields()[i].name;
                    let v = &row
                        .fields()
                        .get(i)
                        .filter(|f| f.name == *label)
                        .or_else(|| row.fields().iter().find(|f| f.name == *label))
                        .ok_or_else(|| raised("java.lang.NoSuchFieldException", label))?
                        .value;
                    Ok((!matches!(v, Cell::Null)).then(|| render(v)))
                })
                .collect::<R<_>>()?;
            let position = *positions.entry(key.clone()).or_insert(entries.len());
            if position == entries.len() {
                entries.push((key, row));
            } else {
                entries[position].1 = row;
            }
        }
        Ok(entries)
    }
    fn key_text(key: &RowKey) -> R<String> {
        Ok(key
            .iter()
            .map(Option::as_deref)
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| {
                raised(
                    NPE,
                    r#"Cannot invoke "Object.toString()" because "obj" is null"#,
                )
            })?
            .join(","))
    }

    pub fn validateMetricNames(metrics: &Input, metricsFile: &Path, names: &[String]) -> R<()> {
        let mut ignore = JavaHashSet::from_elements(names.iter().cloned());
        remove_all(&mut ignore, &hash_set(&metrics.labels));
        if !ignore.is_empty() {
            return Err(raised(
                PICARD,
                format!(
                    "Metric(s) of the name: {} were not found in {}",
                    ignore.into_iter().collect::<Vec<_>>().join(", "),
                    full(metricsFile)?
                ),
            ));
        }
        Ok(())
    }
    pub fn compareMetricsFiles(&mut self, first: &Path, second: &Path) -> R<i32> {
        let a = Input::load(first)?;
        let b = Input::load(second)?;
        self.metricClassName = a
            .rows
            .first()
            .or_else(|| b.rows.first())
            .map_or("Unknown", MetricBase::getClassName)
            .to_owned();
        let same_hist = a.hist == b.hist;
        if a.rows.len() != b.rows.len() {
            self.differences.push(format!(
                "Number of metric rows differ between {} and {}",
                a.absolute, b.absolute
            ));
            return Ok(1);
        }
        if a.rows.iter().zip(&b.rows).all(|(x, y)| x.equals(y)) {
            if same_hist {
                return Ok(0);
            }
            if self.IGNORE_HISTOGRAM_DIFFERENCES {
                self.differences.push("Metrics Histograms differ, but the 'IGNORE_HISTOGRAM_DIFFERENCES' flag is set.".into());
                return Ok(0);
            }
            self.differences.push("Metrics Histograms differ".into());
            return Ok(1);
        }
        if a.rows[0].getClassName() != b.rows[0].getClassName() {
            return Err(raised(
                PICARD,
                format!(
                    "Metrics are of differing class between {} and {}",
                    a.absolute, b.absolute
                ),
            ));
        }
        let optional = self
            .METRICS_NOT_REQUIRED
            .as_deref()
            .ok_or_else(|| ThrowableRef::from(exceptions::without_message(NPE)))?;
        let missing = differing(&columns(&a, optional), &columns(&b, optional));
        if !missing.is_empty() {
            self.differences.push(format!(
                "Metric columns differ between {} and {} ({})",
                a.absolute,
                b.absolute,
                missing.join(",")
            ));
            return Ok(1);
        }
        let mut ignore = self.METRICS_TO_IGNORE.clone().ok_or_else(|| {
            raised(
                NPE,
                r#"Cannot invoke "java.util.Collection.size()" because "<parameter1>" is null"#,
            )
        })?;
        Self::validateMetricNames(&a, first, &ignore)?;
        let tolerated: Vec<_> = hash_set(&self.tolerance_order).into_iter().collect();
        Self::validateMetricNames(&a, first, &tolerated)?;
        ignore.extend_from_slice(optional);
        let fields = a.rows[0].fields();
        let mut ret = 0;
        if self
            .KEY
            .as_ref()
            .ok_or_else(|| {
                raised(
                    NPE,
                    r#"Cannot invoke "java.util.List.size()" because "this.KEY" is null"#,
                )
            })?
            .is_empty()
        {
            for (i, (one, two)) in a.rows.iter().zip(&b.rows).enumerate() {
                ret |=
                    self.compareMetricsForEntry(one, two, fields, &ignore, Some(&i.to_string()))?;
            }
        } else {
            let left = self.buildMetricsMap(&a.rows)?;
            let right = self.buildMetricsMap(&b.rows)?;
            let mut remaining: BTreeMap<_, _> = right.iter().map(|(key, v)| (key, *v)).collect();
            for (key, row) in left {
                let text = Self::key_text(&key)?;
                if let Some(other) = remaining.remove(&key) {
                    ret |= self.compareMetricsForEntry(row, other, fields, &ignore, Some(&text))?;
                } else {
                    self.differences.push(format!(
                        "KEY {text} found in {} but not in {}",
                        a.path, b.path
                    ));
                    ret = 1;
                }
            }
            for (key, _) in &right {
                if remaining.contains_key(key) {
                    self.differences.push(format!(
                        "KEY {} found in {} but not in {}",
                        Self::key_text(key)?,
                        b.path,
                        a.path
                    ));
                    ret = 1;
                }
            }
        }
        if !self.IGNORE_HISTOGRAM_DIFFERENCES && !same_hist {
            self.differences.push("Metric Histograms differ".into());
            ret = 1;
        }
        Ok(ret)
    }

    pub fn writeTextToFile(output: &Path, header: &str, lines: &[String]) -> R<()> {
        let text = format!("{header}\n\n{}", lines.join("\n"));
        fs::write(output, text)
            .map_err(|e| exceptions::nio_file(&output.to_string_lossy(), &e).into())
    }
    fn run(&mut self, first: &Path, second: &Path) -> R<i32> {
        let code = self.compareMetricsFiles(first, second)?;
        let status = if code == 0 { "equal" } else { "NOT equal" };
        let log = lifecycle::log("CompareMetrics");
        log.info([format!(
            "{} Metric files {} and {} are {status}",
            self.metricClassName,
            first.display(),
            second.display()
        )]);
        for difference in &self.differences {
            log.error([difference]);
        }
        if let Some(path) = &self.OUTPUT {
            let header = format!(
                "Comparison of {} metrics between files {} and {}\n\nMetrics are {status}",
                self.metricClassName,
                full(first)?,
                full(second)?
            );
            Self::writeTextToFile(path, &header, &self.differences)?;
        }
        if let Some(path) = &self.OUTPUT_TABLE {
            let mut table = MetricsFile::<i32>::new();
            for header in self.headers.getHeaders() {
                table.addHeader(header.clone());
            }
            table.addAllMetrics(
                self.valueDifferences
                    .iter()
                    .map(MetricComparisonDifferences::bean),
            );
            let file = fs::File::create(path).map_err(|e| {
                let abs = absolute(path).unwrap_or_else(|_| path.display().to_string());
                caused(
                    error(SAM, format!("Could not write metrics to file: {abs}")),
                    raised(
                        "java.io.FileNotFoundException",
                        format!("{} ({})", path.display(), reason(&e)),
                    ),
                )
            })?;
            table.write(file).map_err(|e| raised(SAM, e.to_string()))?;
        }
        Ok(code)
    }
    pub fn doWork(&mut self) -> R<i32> {
        let files = self.INPUT.as_deref().ok_or_else(|| {
            raised(
                NPE,
                r#"Cannot invoke "java.util.List.iterator()" because "files" is null"#,
            )
        })?;
        IOUtil::assertFilesAreReadable(files).map_err(|e| raised(e.className(), e.getMessage()))?;
        let ret = match files {
            [first, second, ..] => self.run(&first.clone(), &second.clone()),
            _ if !self.immutable_input => Err(raised(
                "java.lang.IndexOutOfBoundsException",
                format!(
                    "Index {} out of bounds for length {}",
                    files.len(),
                    files.len()
                ),
            )),
            _ => Err(raised(
                "java.lang.IndexOutOfBoundsException",
                format!("Index: {} Size: {}", files.len(), files.len()),
            )),
        };
        ret.map_err(|e| {
            let message = e.getMessage().map(|m| (*m).clone());
            exceptions::caused(
                JavaException {
                    class: PICARD,
                    message,
                },
                e,
            )
        })
    }
    pub fn file(raw: &str) -> PathBuf {
        file_name(raw).into()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn validation_retains_valid_entries_and_replaces_duplicate_limits() {
        let mut c = CompareMetrics {
            METRIC_ALLOWABLE_RELATIVE_CHANGE: Some(
                ["A:0", "A:1:", "B:NaN", "A:2", "C:Infinity", "D:bad", "E"]
                    .map(String::from)
                    .to_vec(),
            ),
            ..Default::default()
        };
        assert_eq!(c.customCommandLineValidation().unwrap().unwrap().len(), 4);
        assert_eq!(c.MetricToAllowableRelativeChange["A"], 2.0);
        assert_eq!(c.MetricToAllowableRelativeChange["C"], f64::INFINITY);
        assert_eq!(c.tolerance_order, ["A", "C"]);
    }
    #[test]
    fn inclusive_threshold_and_description() {
        let mut c = CompareMetrics::default();
        c.MetricToAllowableRelativeChange.insert("X".into(), 1.);
        let compare = |a, b| {
            c.compareMetricValues(&Cell::Double(a), &Cell::Double(b), Some("X"))
                .unwrap()
        };
        let r = compare(2., 4.);
        assert!(!r.equal);
        assert_eq!(
            r.description.unwrap(),
            "Changed by 2.0 (relative change of 1.0) which is outside of the allowable relative change tolerance of 1.0"
        );
        assert!(compare(2., 3.).description.unwrap().contains("within"));
        assert!(compare(f64::NAN, 1.).equal);
        assert!(compare(0., -0.).equal);
        assert!(
            compare(0., 1.)
                .description
                .unwrap()
                .contains("1.7976931348623157E308")
        );
    }
    #[test]
    fn duplicate_keys_preserve_first_position_and_last_row_reference() {
        let c = CompareMetrics {
            KEY: Some(vec!["SAMPLE".into()]),
            ..Default::default()
        };
        let rows = ["Z", "A", "Z"].map(|name| {
            MetricBase::withFields(
                "Report",
                [MetricField::new("SAMPLE", Cell::String(name.into()))],
            )
        });
        let map = c.buildMetricsMap(&rows).unwrap();
        assert_eq!(map.len(), 2);
        assert!(std::ptr::eq(map[0].1, &rows[2]));
        assert!(std::ptr::eq(map[1].1, &rows[1]));
    }
    #[test]
    fn comparison_retains_null_cell_and_null_label() {
        let mut c = CompareMetrics::default();
        let a = MetricBase::withFields("Report", [MetricField::new("DESCRIPTION", Cell::Null)]);
        let b = MetricBase::withFields(
            "Report",
            [MetricField::new("DESCRIPTION", Cell::String("x".into()))],
        );
        assert_eq!(
            c.compareMetricsForEntry(&a, &b, a.fields(), &[], None)
                .unwrap(),
            1
        );
        assert_eq!(
            c.differences[0],
            "Key: null Metric: DESCRIPTION values differ. Value1: null Value2: x One of the values is null"
        );
        assert!(c.valueDifferences[0].KEY.is_none() && c.valueDifferences[0].VALUE1.is_none());
    }
    /// Picard loads the class of a histogram, but makes a key of it only for a row.
    #[test]
    fn a_histogram_without_rows_can_have_any_class() {
        let base = std::env::temp_dir().join(format!("histograms-{}", std::process::id()));
        let paths = ["a", "b"].map(|name| base.with_extension(name));
        let compare = |histograms: [&str; 2]| {
            for (path, histogram) in paths.iter().zip(histograms) {
                let class = "picard.sam.DuplicationMetrics\nLIBRARY\nl";
                let text = format!("## METRICS CLASS\t{class}\n\n## HISTOGRAM\t{histogram}\n");
                fs::write(path, text).unwrap();
            }
            let result = CompareMetrics::default().compareMetricsFiles(&paths[0], &paths[1]);
            result.map_err(|e| e.toString().to_string())
        };
        let same = |histogram: &str| compare([histogram, histogram]);
        for class in [
            "java.lang.Object",
            "java.util.ArrayList",
            "htsjdk.samtools.util.ComparableTuple",
            "picard.sam.DuplicationMetrics",
        ] {
            assert_eq!(same(&format!("{class}\n")), Ok(0), "{class}");
            assert_eq!(same(&format!("{class}\nk\tv\n")), Ok(0), "{class}");
            let error = same(&format!("{class}\nk\tv\n1\t2\n")).unwrap_err();
            let text = format!("Don't know how to convert a String to a {class}");
            assert!(error.ends_with(&text), "{error}");
        }
        assert_eq!(same("java.io.File\nk\tv\nx\t2\n"), Ok(0));
        assert!(same("no.such.Class\nk\tv\n").is_err());
        // Without keys the class makes no difference.
        let empty = ["java.lang.Integer\nk\tv\n", "java.lang.Double\nk\tv\n"];
        assert_eq!(compare(empty), Ok(0));
        let rows = [
            "java.lang.Integer\nk\tv\n1\t2\n",
            "java.lang.Long\nk\tv\n1\t2\n",
        ];
        assert_eq!(compare(rows), Ok(1));
        for path in paths {
            fs::remove_file(path).unwrap();
        }
    }
    #[test]
    fn both_sides_infinite_are_compared_by_subtraction() {
        let c = CompareMetrics::default();
        let inf = Cell::Double(f64::INFINITY);
        let r = c.compareMetricValues(&inf, &inf, None).unwrap();
        assert!(!r.equal);
        assert_eq!(
            r.description.unwrap(),
            "Changed by NaN (relative change of NaN)"
        );
    }
}
