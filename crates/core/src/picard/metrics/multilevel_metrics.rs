//! Port of `picard/metrics/MultilevelMetrics.java` (owner: U-COLLECT).

use ruhtsjdk::htsjdk::samtools::{
    metrics::{MetricBase, MetricColumn, MetricSchema},
    util::{FormatType, FormatValue},
};
use std::io;

/// The public field contract that Java obtains by reflection. A schema
/// supplies the constructor defaults for columns missing from an input file.
pub trait MetricBean: Default {
    const CLASS: &'static str;
    const FIELD_NAMES: &'static [&'static str];

    fn schema() -> MetricSchema;
    fn to_metric_base(&self) -> MetricBase;
    fn set_field(&mut self, name: &str, value: &FormatValue) -> io::Result<()>;

    fn from_metric_base(row: &MetricBase) -> io::Result<Self> {
        if row.getClassName() != Self::CLASS {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "Expected metric class {}, found {}",
                    Self::CLASS,
                    row.getClassName()
                ),
            ));
        }
        let mut result = Self::default();
        for field in row.fields() {
            result.set_field(&field.name, &field.value)?;
        }
        Ok(result)
    }
}

/// Encode one public field without converting numbers to strings. The
/// MetricsFile formatter, not the bean, owns precision and special values.
pub(crate) trait MetricCell: Sized {
    const KIND: FormatType<'static>;
    const NULLABLE: bool = false;
    fn encode_cell(&self) -> FormatValue;
    fn decode_cell(value: &FormatValue) -> Option<Self>;

    fn column(&self, name: &'static str) -> MetricColumn {
        let col = MetricColumn::new(name, Self::KIND);
        if Self::NULLABLE { col.boxed() } else { col }
    }

    fn assign_cell(&mut self, value: &FormatValue, class: &str, name: &str) -> io::Result<()> {
        *self = Self::decode_cell(value).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("Error setting field {name} on class of type {class}"),
            )
        })?;
        Ok(())
    }
}

impl MetricCell for i32 {
    const KIND: FormatType<'static> = FormatType::Int;
    fn encode_cell(&self) -> FormatValue {
        FormatValue::Int(*self)
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        if let FormatValue::Int(n) = value {
            Some(*n)
        } else {
            None
        }
    }
}

impl MetricCell for i64 {
    const KIND: FormatType<'static> = FormatType::Long;
    fn encode_cell(&self) -> FormatValue {
        FormatValue::Long(*self)
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        if let FormatValue::Long(n) = value {
            Some(*n)
        } else {
            None
        }
    }
}

impl MetricCell for f64 {
    const KIND: FormatType<'static> = FormatType::Double;
    fn encode_cell(&self) -> FormatValue {
        FormatValue::Double(*self)
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        if let FormatValue::Double(n) = value {
            Some(*n)
        } else {
            None
        }
    }
}

impl MetricCell for String {
    const KIND: FormatType<'static> = FormatType::String;
    fn encode_cell(&self) -> FormatValue {
        FormatValue::String(self.clone())
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        if let FormatValue::String(s) = value {
            Some(s.clone())
        } else {
            None
        }
    }
}

impl<T: MetricCell> MetricCell for Option<T> {
    const KIND: FormatType<'static> = T::KIND;
    const NULLABLE: bool = true;
    fn encode_cell(&self) -> FormatValue {
        self.as_ref().map_or(FormatValue::Null, T::encode_cell)
    }
    fn decode_cell(value: &FormatValue) -> Option<Self> {
        match value {
            FormatValue::Null => Some(None),
            _ => T::decode_cell(value).map(Some),
        }
    }
}

/// Use a single ordered field list for writing, parsing, and typed assignment.
/// Subclasses list inherited public fields after their own declared fields.
macro_rules! metric_fields {
    ($($field:ident),+ $(,)?) => {
        const FIELD_NAMES: &'static [&'static str]=&[$(stringify!($field)),+];

        fn schema()->ruhtsjdk::htsjdk::samtools::metrics::MetricSchema {
            use $crate::picard::metrics::multilevel_metrics::MetricCell as _;
            let row=Self::default();
            ruhtsjdk::htsjdk::samtools::metrics::MetricSchema::new(
                Self::CLASS,[$(row.$field.column(stringify!($field))),+]
            )
        }

        fn to_metric_base(&self)->ruhtsjdk::htsjdk::samtools::metrics::MetricBase {
            use $crate::picard::metrics::multilevel_metrics::MetricCell as _;
            use ruhtsjdk::htsjdk::samtools::metrics::{MetricBase,MetricField};
            MetricBase::withFields(Self::CLASS,[
                $(MetricField::new(stringify!($field),self.$field.encode_cell())),+
            ])
        }

        fn set_field(&mut self,name:&str,value:&ruhtsjdk::htsjdk::samtools::util::FormatValue)->std::io::Result<()> {
            use $crate::picard::metrics::multilevel_metrics::MetricCell as _;
            match name {
                $(stringify!($field)=>self.$field.assign_cell(value,Self::CLASS,name),)+
                _=>Err(std::io::Error::new(std::io::ErrorKind::InvalidData,
                    format!("Could not get field with name {name} from class {}",Self::CLASS))),
            }
        }
    };
}

pub(crate) use metric_fields;

#[allow(non_snake_case)]
#[derive(Clone, Debug, Default)]
pub struct MultilevelMetrics {
    pub SAMPLE: Option<String>,
    pub LIBRARY: Option<String>,
    pub READ_GROUP: Option<String>,
}

impl MultilevelMetrics {
    pub fn new() -> Self {
        Self::default()
    }
}

impl MetricBean for MultilevelMetrics {
    const CLASS: &'static str = "picard.metrics.MultilevelMetrics";
    metric_fields!(SAMPLE, LIBRARY, READ_GROUP,);
}

/// Java uses the formatted fields for hashCode, equals and toString.
/// Keep original bits for reflection, calculations and typed reads.
pub fn metric_view(row: &MetricBase) -> std::borrow::Cow<'_, MetricBase> {
    let mut view = std::borrow::Cow::Borrowed(row);
    for (index, field) in row.fields().iter().enumerate() {
        let value = match field.value {
            FormatValue::Double(v) => v,
            FormatValue::Float(v) => f64::from(v),
            _ => continue,
        };
        if let Some(text) = rupicard_htsjdk::format_util::override_double(value) {
            view.to_mut().fieldsMut()[index].value = FormatValue::String(text);
        }
    }
    view
}

/// Serialize a table into a UTF-8 memory sink using Picard's six-place
/// number format and the Java Writer's partial-output behavior.
pub fn write_metrics(
    file: &ruhtsjdk::htsjdk::samtools::metrics::MetricsFile<i32>,
    bytes: &mut Vec<u8>,
) -> io::Result<()> {
    use ruhtsjdk::htsjdk::samtools::metrics::MetricsFile;
    let mut adjusted = None;
    for (i, row) in file.getMetrics().iter().enumerate() {
        let view = metric_view(row);
        if matches!(view, std::borrow::Cow::Owned(_)) && adjusted.is_none() {
            let mut copy = MetricsFile::<i32>::new();
            for h in file.getHeaders() {
                copy.addHeader(h.clone());
            }
            for h in file.getAllHistograms() {
                copy.addHistogram(h.clone());
            }
            copy.addAllMetrics(file.getMetrics()[..i].iter().cloned());
            adjusted = Some(copy);
        }
        if let Some(copy) = &mut adjusted {
            copy.addMetric(view.into_owned());
        }
    }
    let writer = adjusted.as_ref().unwrap_or(file);
    rupicard_htsjdk::metrics_file::write_table(bytes, |output| writer.write(output))
}
