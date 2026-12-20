//! Port of `picard/analysis/CompareMetrics.java` (owner: T07).

use crate::helpers::hts_batch::{read_error, register};
use crate::helpers::hts_metrics2::{Report, write_metrics};
use crate::helpers::hts_records::{exception, field, order_caps};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::{picard_exception, throwable};
use ruhtsjdk::htsjdk::samtools::metrics::{MetricBase, MetricHistogramKey, MetricsFile};
use ruhtsjdk::htsjdk::samtools::util::{FormatValue as Cell, Histogram};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::functions::{self, History, Key, Source};
use rupicard_spi::{bytes, runtime};
use std::collections::BTreeMap;
use std::fs::File;

const CLASS: &str = "picard.analysis.CompareMetrics";
const MARC: &str = "METRIC_ALLOWABLE_RELATIVE_CHANGE";

#[derive(Default)]
pub struct CompareMetrics {
    tolerances: Vec<(String, f64)>,
}

fn path<T: Transport>(clp: &mut Clp<'_, T>, name: &str) -> Result<Option<JavaString>, Fault> {
    match field(clp, CLASS, name)? {
        Value::File(f) => Ok(Some(f)),
        Value::Null => Ok(None),
        _ => Err(Fault::Internal(format!("invalid {name}"))),
    }
}

fn list<T: Transport>(clp: &mut Clp<'_, T>, name: &str) -> Result<Vec<JavaString>, Fault> {
    let Value::List(items) = field(clp, CLASS, name)? else {
        return Err(Fault::Internal(format!("missing {name}")));
    };
    items
        .into_iter()
        .map(|v| match v {
            Value::Str(s) | Value::File(s) => Ok(s),
            _ => Err(Fault::Internal(format!("invalid {name} element"))),
        })
        .collect()
}

impl<T: Transport> Program<T> for CompareMetrics {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        if let Some(out) = path(clp, "OUTPUT")? {
            bytes::assert_file_is_writable(clp.ch, &out)?;
        }
        let mut errors = Vec::new();
        let args = list(clp, MARC)?;
        for pair in runtime::split(clp.ch, ":", 0, &args)? {
            let message = if let [name, number] = &pair[..] {
                match runtime::parse_number(clp.ch, runtime::Number::Double, number) {
                    Ok(Value::Double(bits)) => {
                        let d = f64::from_bits(bits);
                        if d > 0. {
                            self.tolerances.push((name.to_string(), d));
                            continue;
                        }
                        "Value for numeric component of Argument 'METRIC_ALLOWABLE_RELATIVE_CHANGE' must be > 0.0"
                    }
                    Err(Fault::Thrown(t)) if t.is_class("java.lang.NumberFormatException") => {
                        runtime::token_release(clp.ch, t.id)?;
                        "Invalid value for numeric component of Argument 'METRIC_ALLOWABLE_RELATIVE_CHANGE'"
                    }
                    Err(e) => return Err(e),
                    _ => return Err(Fault::Internal("non-double tolerance".into())),
                }
            } else {
                "Invalid value for Argument 'METRIC_ALLOWABLE_RELATIVE_CHANGE'"
            };
            errors.push(Some(JavaString::of(message)));
        }
        Ok((!errors.is_empty()).then_some(errors))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        // The two FileReader inputs were checked by input-regular.
        let files = list(clp, "INPUT")?;
        let [first, second] = &files[..] else {
            return Err(Fault::Internal("expected two metrics files".into()));
        };
        match self.run(clp, first, second) {
            Err(Fault::Thrown(t)) => {
                let cause = throwable(clp.ch, "picard.PicardException", t.message(), Some(&t));
                runtime::token_release(clp.ch, t.id)?;
                Err(cause)
            }
            result => result,
        }
    }
}

struct Input {
    path: JavaString,
    absolute: JavaString,
    labels: Vec<String>,
    rows: Vec<MetricBase>,
    hist: Hist,
}

// Both inputs may use different histogram key types. Keep the library's
// typed equality (including histogram labels and bins) for each.
#[derive(PartialEq)]
enum Hist {
    Empty,
    Int(Vec<Option<Histogram<i32>>>),
    Long(Vec<Option<Histogram<i64>>>),
    Double(Vec<Option<Histogram<f64>>>),
    Float(Vec<Option<Histogram<f32>>>),
    Short(Vec<Option<Histogram<i16>>>),
    Text(Vec<Option<Histogram<String>>>),
    Char(Vec<Option<Histogram<char>>>),
    Bool(Vec<Option<Histogram<bool>>>),
}

fn read<K: MetricHistogramKey>(
    data: &[u8],
    wrap: fn(Vec<Option<Histogram<K>>>) -> Hist,
) -> std::io::Result<(Vec<MetricBase>, Hist)> {
    let mut file = MetricsFile::new();
    register(&mut file);
    file.read(data)?;
    let rows = file.getMetrics().to_vec();
    let hist = if file.getNumHistograms() == 0 {
        Hist::Empty
    } else {
        wrap(file.getAllHistograms().to_vec())
    };
    Ok((rows, hist))
}

impl Input {
    fn load<T: Transport>(ch: &mut Channel<T>, path: &JavaString) -> Result<Self, Fault> {
        let data = std::fs::read(path.to_string_lossy())
            .map_err(|e| Fault::Internal(format!("read after metrics preflight: {e}")))?;
        // Keep the original label insertion history. MetricsFile exposes
        // only a set. It still parses and validates the actual data.
        let text = String::from_utf8_lossy(&data);
        let mut lines = text
            .split_terminator(['\n', '\r'])
            .filter(|s| !s.is_empty());
        let labels = lines
            .find(|s| s.trim().starts_with("## METRICS CLASS\t"))
            .and_then(|_| lines.next())
            .map(|line| {
                line.trim_end_matches('\t')
                    .split('\t')
                    .map(str::to_owned)
                    .collect()
            })
            .unwrap_or_default();
        let key = text
            .split(['\n', '\r'])
            .find_map(|line| line.trim().strip_prefix("## HISTOGRAM\t"))
            .map(str::trim);
        let (rows, hist) = match key {
            Some("java.lang.Double") => read(&data, Hist::Double),
            Some("java.lang.Float") => read(&data, Hist::Float),
            Some("java.lang.Long") => read(&data, Hist::Long),
            Some("java.lang.Short") => read(&data, Hist::Short),
            Some("java.lang.String") => read(&data, Hist::Text),
            Some("java.lang.Character") => read(&data, Hist::Char),
            Some("java.lang.Boolean") => read(&data, Hist::Bool),
            _ => read(&data, Hist::Int),
        }
        .map_err(|e| read_error(ch, e.to_string()))?;
        Ok(Self {
            path: path.clone(),
            absolute: runtime::file_absolute_path(ch, path)?,
            labels,
            rows,
            hist,
        })
    }
}

// Reconstruct MetricsFile.columnLabels from the raw names, then follow
// CompareMetrics' copy, removeAll and addAll calls. The tolerance map's
// keySet is consumed as a collection in a second request in JVM order.
fn check_names<T: Transport>(
    ch: &mut Channel<T>,
    a: &Input,
    b: &Input,
    optional: &[String],
    ignore: &[String],
    tolerances: &[(String, f64)],
) -> Result<Option<String>, Fault> {
    let caps = order_caps(ch)?;
    let mut h = History::new();
    let map = h.map(None);
    for (name, _) in tolerances {
        let k = h.key(Key::Value(Value::str(name)));
        h.put(map, k);
    }
    h.ask(map);
    let order = functions::orders(ch, &caps, &[h])?;
    let keys = order[0][0].iter().map(|&i| &tolerances[i as usize].0);
    let mut h = History::new();
    let mut names = Vec::new();
    let mut key = |h: &mut History, s: &String| {
        names.push(s.clone());
        h.key(Key::Value(Value::str(s)))
    };
    let mut labels = |input: &Input, h: &mut History| {
        let set = h.set(None);
        for s in &input.labels {
            let k = key(h, s);
            h.put(set, k);
        }
        set
    };
    let first = labels(a, &mut h);
    let second = labels(b, &mut h);
    let left = h.copy(Source::Container(first));
    let right = h.copy(Source::Container(second));
    let optional: Vec<_> = optional.iter().map(|s| key(&mut h, s)).collect();
    h.remove_all(left, Source::List(&optional));
    h.remove_all(right, Source::List(&optional));
    let missing = h.copy(Source::Container(left));
    h.remove_all(missing, Source::Container(right));
    let extra = h.copy(Source::Container(right));
    h.remove_all(extra, Source::Container(left));
    h.put_all(missing, Source::Container(extra));
    h.ask(missing);
    let ignored: Vec<_> = ignore.iter().map(|s| key(&mut h, s)).collect();
    let allowed: Vec<_> = keys.map(|s| key(&mut h, s)).collect();
    for list in [&ignored, &allowed] {
        let set = h.copy(Source::List(list));
        h.remove_all(set, Source::Container(first));
        h.ask(set);
    }
    let order = functions::orders(ch, &caps, &[h])?;
    for (i, places) in order[0].iter().enumerate() {
        if places.is_empty() {
            continue;
        }
        let missing: Vec<_> = places.iter().map(|&p| names[p as usize].as_str()).collect();
        if i == 0 {
            return Ok(Some(format!(
                "Metric columns differ between {} and {} ({})",
                a.absolute,
                b.absolute,
                missing.join(",")
            )));
        }
        return Err(picard_exception(
            ch,
            &JavaString::of(&format!(
                "Metric(s) of the name: {} were not found in {}",
                missing.join(", "),
                a.absolute
            )),
        ));
    }
    Ok(None)
}

fn value(cell: &Cell) -> Value {
    match cell {
        Cell::Null => Value::Null,
        Cell::Long(v) => Value::Long(*v),
        Cell::Int(v) => Value::Int(*v),
        Cell::Short(v) => Value::Short(*v),
        Cell::Double(v) => Value::double(*v),
        Cell::Float(v) => Value::Float(v.to_bits()),
        Cell::String(s) | Cell::Enum(s) | Cell::Object(s) => Value::str(s),
        Cell::Boolean(v) => Value::Bool(*v),
        Cell::Char(c) => Value::Char(*c as u16),
        Cell::File(f) => Value::str(&f.to_string_lossy()),
        Cell::Iso8601Date(d) => Value::str(&d.toString()),
        Cell::Date(n) => Value::Long(*n),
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

fn difference<T: Transport>(
    ch: &mut Channel<T>,
    a: &Cell,
    b: &Cell,
    tol: Option<f64>,
) -> Result<Option<String>, Fault> {
    if matches!(a, Cell::Null) || matches!(b, Cell::Null) {
        return Ok((a != b).then(|| "One of the values is null".into()));
    }
    let (Some(x), Some(y)) = (number(a), number(b)) else {
        return Ok((a != b).then(String::new));
    };
    let change = y - x;
    if (x.is_nan() && y.is_nan()) || change == 0. {
        return Ok(None);
    }
    let relative = if x == 0. { f64::MAX } else { change / x };
    let mut args = vec![Value::double(change), Value::double(relative)];
    let mut fmt = "Changed by %s (relative change of %s)".to_owned();
    if let Some(limit) = tol {
        if relative.is_nan() || relative.abs() < limit {
            return Ok(None);
        }
        fmt.push_str(" which is outside of the allowable relative change tolerance of %s");
        args.push(Value::double(limit));
    }
    Ok(Some(runtime::format(ch, &fmt, &args)?.to_string()))
}

#[derive(Default)]
struct Comparison {
    lines: Vec<String>,
    table: Report,
    ignore: Vec<String>,
    limits: BTreeMap<String, f64>,
}

type RowKey = Vec<Option<String>>;

// LinkedHashMap preserves the first position and replaces the row on
// duplicate keys. Each component has the same declared type on both sides.
fn keyed<T: Transport>(
    ch: &mut Channel<T>,
    rows: &[MetricBase],
    columns: &[String],
) -> Result<Vec<(RowKey, usize)>, Fault> {
    let mut indices = Vec::new();
    for name in columns {
        indices.push(
            rows[0]
                .fields()
                .iter()
                .position(|f| f.name == *name)
                .ok_or_else(|| {
                    exception(ch, "java.lang.NoSuchFieldException", Some(name.clone()))
                })?,
        );
    }
    let mut positions = BTreeMap::new();
    let mut entries: Vec<(RowKey, usize)> = Vec::new();
    for (i, row) in rows.iter().enumerate() {
        let mut key = Vec::new();
        for &idx in &indices {
            let v = value(&row.fields()[idx].value);
            key.push(if v == Value::Null {
                None
            } else {
                Some(runtime::to_string(ch, &v)?.to_string())
            });
        }
        let pos = *positions.entry(key.clone()).or_insert(entries.len());
        if pos == entries.len() {
            entries.push((key, i))
        } else {
            entries[pos].1 = i
        }
    }
    Ok(entries)
}

fn key_text<T: Transport>(ch: &mut Channel<T>, key: &RowKey) -> Result<String, Fault> {
    let values = key
        .iter()
        .map(Option::as_deref)
        .collect::<Option<Vec<_>>>()
        .ok_or_else(|| {
            exception(
                ch,
                "java.lang.NullPointerException",
                Some("Cannot invoke \"Object.toString()\" because \"obj\" is null".into()),
            )
        })?;
    Ok(values.join(","))
}

impl Comparison {
    fn row<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        a: &MetricBase,
        b: &MetricBase,
        key: &str,
    ) -> Result<(), Fault> {
        for (x, y) in a.fields().iter().zip(b.fields()) {
            if self.ignore.contains(&x.name) {
                continue;
            }
            if let Some(reason) =
                difference(ch, &x.value, &y.value, self.limits.get(&x.name).copied())?
            {
                let values = [value(&x.value), value(&y.value)];
                let pair = runtime::format(ch, "Value1: %s Value2: %s", &values)?;
                self.lines.push(format!(
                    "Key: {key} Metric: {} values differ. {pair} {reason}",
                    x.name
                ));
                let mut row = vec![Value::str(key), Value::str(&x.name)];
                for v in values {
                    row.push(match v {
                        Value::Null => Value::str(""),
                        Value::Bool(b) => Value::str(if b { "Y" } else { "N" }),
                        Value::Char(_) => Value::Str(runtime::to_string(ch, &v)?),
                        Value::Float(bits) => Value::double(f64::from(f32::from_bits(bits))),
                        other => other,
                    });
                }
                self.table.rows.push(row);
            }
        }
        Ok(())
    }

    fn by_key<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        a: &Input,
        b: &Input,
        cols: &[String],
    ) -> Result<(), Fault> {
        let left = keyed(ch, &a.rows, cols)?;
        let right = keyed(ch, &b.rows, cols)?;
        let mut remaining: BTreeMap<_, _> = right.iter().map(|(k, i)| (k, *i)).collect();
        for (k, i) in left {
            let text = key_text(ch, &k)?;
            if let Some(j) = remaining.remove(&k) {
                self.row(ch, &a.rows[i], &b.rows[j], &text)?;
            } else {
                self.lines.push(format!(
                    "KEY {text} found in {} but not in {}",
                    a.path, b.path
                ));
            }
        }
        for (k, _) in &right {
            if remaining.contains_key(k) {
                self.lines.push(format!(
                    "KEY {} found in {} but not in {}",
                    key_text(ch, k)?,
                    b.path,
                    a.path
                ));
            }
        }
        Ok(())
    }

    fn compare<T: Transport>(
        &mut self,
        clp: &mut Clp<'_, T>,
        a: &Input,
        b: &Input,
        tolerances: &[(String, f64)],
    ) -> Result<i32, Fault> {
        let ignore_hist =
            super::single_pass_sam_program::boolean(clp, CLASS, "IGNORE_HISTOGRAM_DIFFERENCES")?;
        let hist_equal = a.hist == b.hist;
        if a.rows.len() != b.rows.len() {
            self.lines.push(format!(
                "Number of metric rows differ between {} and {}",
                a.absolute, b.absolute
            ));
            return Ok(1);
        }
        if a.rows.iter().zip(&b.rows).all(|(x, y)| x.equals(y)) {
            if hist_equal {
                return Ok(0);
            }
            if ignore_hist {
                self.lines.push("Metrics Histograms differ, but the 'IGNORE_HISTOGRAM_DIFFERENCES' flag is set.".into());
                return Ok(0);
            }
            self.lines.push("Metrics Histograms differ".into());
            return Ok(1);
        }
        if a.rows[0].getClassName() != b.rows[0].getClassName() {
            return Err(picard_exception(
                clp.ch,
                &JavaString::of(&format!(
                    "Metrics are of differing class between {} and {}",
                    a.absolute, b.absolute
                )),
            ));
        }
        let strings = |v: Vec<JavaString>| v.into_iter().map(|s| s.to_string()).collect::<Vec<_>>();
        let optional = strings(list(clp, "METRICS_NOT_REQUIRED")?);
        self.ignore = strings(list(clp, "METRICS_TO_IGNORE")?);
        if let Some(diff) = check_names(clp.ch, a, b, &optional, &self.ignore, tolerances)? {
            self.lines.push(diff);
            return Ok(1);
        }
        self.ignore.extend(optional);
        self.limits.extend(tolerances.iter().cloned());
        let keys = strings(list(clp, "KEY")?);
        if keys.is_empty() {
            for (i, (x, y)) in a.rows.iter().zip(&b.rows).enumerate() {
                let key = runtime::to_string(clp.ch, &Value::Int(i as i32))?;
                self.row(clp.ch, x, y, &key.to_string())?;
            }
        } else {
            self.by_key(clp.ch, a, b, &keys)?;
        }
        if !ignore_hist && !hist_equal {
            self.lines.push("Metric Histograms differ".into());
        }
        Ok(i32::from(!self.lines.is_empty()))
    }
}

impl CompareMetrics {
    fn run<T: Transport>(
        &self,
        clp: &mut Clp<'_, T>,
        first: &JavaString,
        second: &JavaString,
    ) -> Result<i32, Fault> {
        let a = Input::load(clp.ch, first)?;
        let b = Input::load(clp.ch, second)?;
        let name = a
            .rows
            .first()
            .or_else(|| b.rows.first())
            .map_or("Unknown", MetricBase::getClassName);
        let mut result = Comparison::default();
        let code = result.compare(clp, &a, &b, &self.tolerances)?;
        let status = if code == 0 { "equal" } else { "NOT equal" };
        runtime::log(
            clp.ch,
            CLASS,
            runtime::Level::Info,
            None,
            &[Value::str(&format!(
                "{name} Metric files {first} and {second} are {status}"
            ))],
        )?;
        for line in &result.lines {
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Error,
                None,
                &[Value::str(line)],
            )?;
        }
        if let Some(output) = path(clp, "OUTPUT")? {
            let text = format!(
                "Comparison of {name} metrics between files {} and {}\n\nMetrics are {status}\n\n{}",
                a.absolute,
                b.absolute,
                result.lines.join("\n")
            );
            let file = match File::create(output.to_string_lossy()) {
                Ok(f) => f,
                Err(_) => {
                    bytes::write_text(clp.ch, bytes::Write::BufferedWriter, &output, &[])?;
                    return Err(Fault::Internal(
                        "failed metrics output create succeeded on retry".into(),
                    ));
                }
            };
            write_metrics(file, &text)?;
        }
        if let Some(table) = path(clp, "OUTPUT_TABLE")? {
            result.table.write(
                clp,
                &table,
                "picard.analysis.CompareMetrics$MetricComparisonDifferences",
                "KEY\tMETRIC\tVALUE1\tVALUE2",
                "",
            )?;
        }
        Ok(code)
    }
}
