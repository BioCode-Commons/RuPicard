//! The arguments of a command after parsing, ready to be stored in the command's Rust type.
//!
//! Barclay's parser sets the annotated fields of the Java object itself. Here the parser works on
//! [`Field`]s, and each command takes its values from [`Arguments`] under the names of the Java
//! fields. Defaults are not repeated: an argument that was not given has the value from
//! `layout/args-definitions.tsv`, and a given `null` is `None`.

use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::{NativeResult, is_file_uri};
use ruhtsjdk::htsjdk::io::{HtsPath, HtsPathError, IOPath};
use rupicard_barclay::command_line_parsers::{
    CommandLineParser, Field, FieldClass, FieldValue, Value,
};
use rupicard_jdk::java::{io::file::file_name, lang::throwable::JavaException};
use std::{
    cell::{Cell, RefCell},
    collections::{BTreeSet, HashMap},
    error::Error,
};

/// A Rust type that holds one non-null value of an argument.
pub trait FromValue<'a>: Sized {
    /// `text` is the value as the command uses it. `None` if the argument has another class.
    fn from_value(value: &'a Value, text: &'a str) -> Option<Self>;
}
macro_rules! from_value {
    ($($variant:ident $type:ty),*) => {$(
        impl FromValue<'_> for $type {
            fn from_value(value: &Value, _: &str) -> Option<Self> {
                match value {
                    Value::$variant(value) => Some(*value),
                    _ => None,
                }
            }
        }
    )*};
}
from_value!(Boolean bool, Integer i32, Long i64, Float f32, Double f64);
impl<'a> FromValue<'a> for &'a str {
    fn from_value(value: &'a Value, text: &'a str) -> Option<Self> {
        let is_text = matches!(
            value,
            Value::String(_) | Value::File(_) | Value::Enum(..) | Value::Other { .. }
        );
        is_text.then_some(text)
    }
}
impl<'a> FromValue<'a> for String {
    fn from_value(value: &'a Value, text: &'a str) -> Option<Self> {
        <&str>::from_value(value, text).map(str::to_owned)
    }
}
impl<'a> FromValue<'a> for std::path::PathBuf {
    fn from_value(value: &'a Value, text: &'a str) -> Option<Self> {
        <&str>::from_value(value, text).map(Into::into)
    }
}

/// The value of an argument, or the exception of the place where Picard first uses it.
pub type Late<T> = Result<T, JavaException>;

struct Argument {
    class: FieldClass,
    values: Vec<Value>,
    /// The same values as text: `Enum.name()`, the local path of an `HtsPath`, and what the user
    /// gave for an object of another class.
    texts: Vec<String>,
    /// Why an `HtsPath` has no local path. Java finds out where a command uses the path.
    unusable: Option<JavaException>,
    /// What the command throws where it uses a null.
    null_error: Option<JavaException>,
}

/// The values of the annotated fields of one command.
///
/// Java fails on a null, or on an `HtsPath` without a local path, where the command uses it, which
/// is usually in `doWork`. Until [`Arguments::start_work`] such an argument therefore reads as an
/// empty value, so that the validation of the command can go on, and the first failure is kept.
pub struct Arguments {
    values: HashMap<String, Argument>,
    /// The files from which the parser has read arguments or values.
    files_read: BTreeSet<String>,
    binding: Cell<bool>,
    failure: RefCell<Option<Box<dyn Error>>>,
}

impl Arguments {
    pub fn new(parser: &dyn CommandLineParser) -> Self {
        let fields = parser.getFields().into_iter();
        let fields = fields.chain(parser.getPositionalField());
        let files_read = parser.files_read().into_iter().map(str::to_owned);
        Self {
            values: fields
                .map(|field| (field.name.to_string(), Argument::new(field)))
                .collect(),
            files_read: files_read.collect(),
            binding: Cell::new(true),
            failure: RefCell::default(),
        }
    }
    /// The fields and values that name files. Picard declares some inputs and outputs as text. The
    /// lines of an arguments file whose name ends with .args or .list are values of
    /// `ARGUMENTS_FILE`, too, so that this field does not count.
    pub fn file_names(&self) -> impl Iterator<Item = (&str, &str)> {
        const READ: &str = "ARGUMENTS_FILE";
        let fields = self.values.iter().filter(|(field, _)| *field != READ);
        let names = fields.flat_map(|(field, argument)| {
            let is_file = match &argument.class {
                FieldClass::File => true,
                FieldClass::String => field.ends_with("INPUT") || field.ends_with("OUTPUT"),
                class => is_path(class),
            };
            let texts = argument.texts.iter().filter(move |_| is_file);
            texts.map(|text| (field.as_str(), text.as_str()))
        });
        let read = self.files_read.iter().map(|name| (READ, name.as_str()));
        names.chain(read).filter(|(_, name)| !name.is_empty())
    }
    /// The exceptions of the command where it uses a null, by the name of the field.
    /// # Panics
    /// If the command has no such argument. A test binds the arguments of every command.
    pub fn with_null_errors(
        mut self,
        errors: impl Iterator<Item = (&'static str, JavaException)>,
    ) -> Self {
        for (field, error) in errors {
            let argument = self.values.get_mut(field);
            argument.expect("a field of the command").null_error = Some(error);
        }
        self
    }
    /// The arguments are used from now on. Fails if the binding has met an unusable one.
    pub fn start_work(&self) -> NativeResult<()> {
        self.binding.set(false);
        self.failure.take().map_or(Ok(()), Err)
    }
    fn fail<T: Default>(&self, error: impl Into<Box<dyn Error>>) -> NativeResult<T> {
        let error = error.into();
        if !self.binding.get() {
            return Err(error);
        }
        self.failure.borrow_mut().get_or_insert(error);
        Ok(T::default())
    }
    /// # Panics
    /// If the command has no such argument. A test binds the arguments of every command.
    fn argument(&self, field: &str) -> &Argument {
        self.values
            .get(field)
            .unwrap_or_else(|| panic!("the command has no argument {field}"))
    }
    /// The value of an argument that is no collection, or `None` for null.
    pub fn nullable<'a, T: FromValue<'a>>(&'a self, field: &str) -> NativeResult<Option<T>> {
        Ok(self.list(field)?.into_iter().next())
    }
    /// The value of an argument that the command uses without a check for null.
    pub fn get<'a, T: FromValue<'a> + Default>(&'a self, field: &str) -> NativeResult<T> {
        match self.nullable(field)? {
            Some(value) => Ok(value),
            None => self.fail(self.argument(field).null(field)),
        }
    }
    /// The value of an argument, or the exception that its use throws. For a command that does part
    /// of its work first, or that does not use the argument at all with some data.
    pub fn late<'a, T: FromValue<'a>>(&'a self, field: &str) -> Late<T> {
        let argument = self.argument(field);
        if let Some(error) = &argument.unusable {
            return Err(error.clone());
        }
        let (Some(value), Some(text)) = (argument.values.first(), argument.texts.first()) else {
            return Err(argument.null(field));
        };
        Ok(T::from_value(value, text)
            .unwrap_or_else(|| panic!("argument {field} has another type")))
    }
    /// The same for an argument that the command tests for null.
    pub fn late_nullable<'a, T: FromValue<'a>>(&'a self, field: &str) -> Option<Late<T>> {
        let is_null = self.argument(field).values.is_empty();
        (!is_null).then(|| self.late(field))
    }
    /// The text of an argument as Java's string concatenation shows it: a null is "null".
    pub fn concatenated(&self, field: &str) -> NativeResult<&str> {
        Ok(self.nullable(field)?.unwrap_or("null"))
    }
    /// The constant of an argument that the command uses without a check for null.
    pub fn get_constant<T, E: Into<Box<dyn Error>>>(
        &self,
        field: &str,
        value_of: impl Fn(&str) -> Result<T, E>,
        placeholder: T,
    ) -> NativeResult<T> {
        if let Some(value) = self.constant(field, value_of)? {
            return Ok(value);
        }
        self.fail::<()>(self.argument(field).null(field))?;
        Ok(placeholder)
    }
    /// A validation that dereferences the field: Java's NullPointerException has this message.
    pub fn dereference(&self, field: &str, message: &str) -> NativeResult<()> {
        if self.argument(field).values.is_empty() {
            return Err(Box::new(exceptions::error(
                "java.lang.NullPointerException",
                message,
            )));
        }
        self.require(field)
    }
    /// Fails now if the argument is null, for a validation that uses it.
    pub fn require(&self, field: &str) -> NativeResult<()> {
        let argument = self.argument(field);
        match &argument.unusable {
            Some(error) => Err(error.clone().into()),
            None if argument.values.is_empty() => Err(argument.null(field).into()),
            None => Ok(()),
        }
    }
    /// The elements of a collection in Java's iteration order.
    pub fn list<'a, T: FromValue<'a>>(&'a self, field: &str) -> NativeResult<Vec<T>> {
        let texts = self.texts(field)?;
        let values = self.argument(field).values.iter().zip(texts);
        Ok(values
            .map(|(value, text)| {
                T::from_value(value, text)
                    .unwrap_or_else(|| panic!("argument {field} has another type"))
            })
            .collect())
    }
    /// `IOUtil.getPath` of an argument that Picard declares as text: it may be a `file:` URI.
    pub fn path(&self, field: &str) -> NativeResult<String> {
        match local_path(self.get(field)?) {
            Ok(path) => Ok(path),
            Err(error) => self.fail(error),
        }
    }
    /// The path of a `java.io.File` that RuHTSJDK opens. The class knows no URIs, so that `file:` is
    /// the name of a directory. RuHTSJDK takes a relative path that starts like this for a URI.
    pub fn file(&self, field: &str) -> NativeResult<String> {
        let name: &str = self.get(field)?;
        if !is_file_uri(name) {
            return Ok(name.into());
        }
        Ok(
            ruhtsjdk::htsjdk::samtools::util::IOUtil::absolutePath(name)?
                .to_string_lossy()
                .into(),
        )
    }
    /// `toString()` of the value of an argument that is no collection.
    pub fn text(&self, field: &str) -> NativeResult<Option<String>> {
        Ok(self.texts(field)?.first().cloned())
    }
    pub fn texts(&self, field: &str) -> NativeResult<&[String]> {
        let argument = self.argument(field);
        if let Some(error) = &argument.unusable {
            self.fail::<()>(error.clone())?;
        }
        Ok(&argument.texts)
    }
    /// The constants of an enum argument, through the `valueOf` of its Rust type.
    pub fn constants<T, E: Into<Box<dyn Error>>>(
        &self,
        field: &str,
        value_of: impl Fn(&str) -> Result<T, E>,
    ) -> NativeResult<Vec<T>> {
        let names = self.texts(field)?.iter();
        names
            .map(|name| value_of(name).map_err(Into::into))
            .collect()
    }
    /// The same for an argument that is no collection.
    pub fn constant<T, E: Into<Box<dyn Error>>>(
        &self,
        field: &str,
        value_of: impl Fn(&str) -> Result<T, E>,
    ) -> NativeResult<Option<T>> {
        Ok(self.constants(field, value_of)?.into_iter().next())
    }
}

/// The path of a `file:` URI, or the text itself, as `HtsPath.toPath()` spells it: without
/// repeated slashes and one at the end. An empty path is the working directory.
pub(crate) fn local_path(raw: &str) -> Result<String, JavaException> {
    let java = |e: HtsPathError| exceptions::error(e.className(), e.getMessage());
    if raw.is_empty() {
        let directory = std::env::current_dir().unwrap_or_else(|_| ".".into());
        return Ok(directory.to_string_lossy().into_owned());
    }
    let path = HtsPath::new(raw).map_err(java)?;
    let scheme = path.getScheme();
    if !scheme.eq_ignore_ascii_case("file") {
        // Java looks for a file system provider. RuPicard reads local files only.
        let message = format!("Provider \"{scheme}\" not found");
        return Err(exceptions::error(
            "java.nio.file.ProviderNotFoundException",
            message.as_str(),
        ));
    }
    if is_file_uri(raw) {
        let path = path.toPath().map_err(java)?;
        return Ok(file_name(&path.to_string_lossy()));
    }
    Ok(file_name(raw))
}

/// Whether an `HtsPath` is a URI that names no local file.
fn is_other_uri(raw: &str) -> bool {
    HtsPath::new(raw).is_ok_and(|path| !path.getScheme().eq_ignore_ascii_case("file"))
}

fn is_path(class: &FieldClass) -> bool {
    matches!(class, FieldClass::Other(name, _) if name.ends_with("HtsPath"))
}

impl Argument {
    fn new(field: &Field) -> Self {
        let values: Vec<Value> = match &field.value {
            FieldValue::Scalar(value) => value.iter().cloned().collect(),
            FieldValue::Collection(_) => field
                .elements()
                .map(|c| c.iter().into_iter().cloned().collect())
                .unwrap_or_default(),
        };
        let is_path = is_path(&field.class);
        let text = |value: &Value| {
            let name = match value {
                Value::Other { source, .. } => source.clone(),
                _ => value.name(),
            };
            match local_path(&name) {
                _ if !is_path => Ok(name),
                // `getFileSafe` makes a `File` of any other URI. It fails where it is opened.
                Err(_) if &*field.name == "REFERENCE_SEQUENCE" && is_other_uri(&name) => {
                    Ok(file_name(&name))
                }
                path => path,
            }
        };
        let texts = values.iter().map(text).collect::<Result<_, _>>();
        let (texts, unusable) = match texts {
            Ok(texts) => (texts, None),
            // The text shows a validation that the argument is given.
            Err(error) => (values.iter().map(Value::name).collect(), Some(error)),
        };
        Self {
            class: field.class.clone(),
            values,
            texts,
            unusable,
            null_error: None,
        }
    }
    /// The exception of Java code that unboxes or dereferences the field.
    fn null(&self, field: &str) -> JavaException {
        if let Some(error) = &self.null_error {
            return error.clone();
        }
        if field == "VALIDATION_STRINGENCY" {
            return exceptions::illegal_argument("null validationStringency not allowed");
        }
        let method = match &self.class {
            FieldClass::Boolean => "java.lang.Boolean.booleanValue()",
            FieldClass::Integer => "java.lang.Integer.intValue()",
            FieldClass::Long => "java.lang.Long.longValue()",
            FieldClass::Float => "java.lang.Float.floatValue()",
            FieldClass::Double => "java.lang.Double.doubleValue()",
            // Most commands first test whether they can read or write the file.
            FieldClass::File => {
                return exceptions::illegal_argument("Cannot check readability of null file.");
            }
            FieldClass::Other(name, _) if name.ends_with("HtsPath") => {
                return exceptions::illegal_argument("Cannot check readability of null file.");
            }
            // Which call fails is not known.
            _ => return exceptions::null(format!(r#""this.{field}" is null"#)),
        };
        exceptions::null(format!(
            r#"Cannot invoke "{method}" because "this.{field}" is null"#
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::helpers::args_schema::{caller_arguments, legacy_caller_arguments};
    use rupicard_barclay::command_line_parsers::{
        CommandLineArgumentParser, CommandLineParserOptions, LegacyCommandLineArgumentParser,
    };

    fn modern(tool: &str, args: &[&str]) -> Arguments {
        let append = [CommandLineParserOptions::APPEND_TO_COLLECTIONS];
        let caller = caller_arguments(tool).unwrap();
        let mut parser = CommandLineArgumentParser::new(caller, &append, |_, _| {}).unwrap();
        let args: Vec<_> = args.iter().map(|s| s.to_string()).collect();
        assert!(parser.parseArguments(&mut std::io::sink(), &args).unwrap());
        Arguments::new(&parser)
    }

    #[test]
    fn defaults_nulls_and_given_values() {
        let given = ["-I", "a//b/", "-O", "out", "-SO", "queryname"];
        let a = modern("SortSam", &given);
        assert_eq!(a.get::<&str>("INPUT").unwrap(), "a/b");
        assert_eq!(a.get::<i32>("COMPRESSION_LEVEL").unwrap(), 5);
        assert_eq!(
            a.nullable::<i32>("MAX_RECORDS_IN_RAM").unwrap(),
            Some(500_000)
        );
        assert_eq!(a.nullable::<&str>("REFERENCE_SEQUENCE").unwrap(), None);
        assert!(!a.get::<bool>("CREATE_INDEX").unwrap());
        let null = [&given[..], &["--MAX_RECORDS_IN_RAM", "null"]].concat();
        let a = modern("SortSam", &null);
        // Validation reads an empty value. The error comes when the work starts.
        assert_eq!(a.get::<i32>("MAX_RECORDS_IN_RAM").unwrap(), 0);
        assert!(a.require("MAX_RECORDS_IN_RAM").is_err());
        assert!(a.start_work().is_err());
        assert_eq!(a.nullable::<i32>("MAX_RECORDS_IN_RAM").unwrap(), None);
        assert_eq!(
            a.get::<i32>("MAX_RECORDS_IN_RAM").unwrap_err().to_string(),
            r#"java.lang.NullPointerException: Cannot invoke "java.lang.Integer.intValue()" because "this.MAX_RECORDS_IN_RAM" is null"#
        );
    }
    #[test]
    fn only_hts_paths_understand_file_uris() {
        let a = modern(
            "SortSam",
            &[
                "-I",
                "file:///x",
                "-O",
                "o",
                "-SO",
                "queryname",
                "-R",
                "file:///r.fa",
            ],
        );
        assert_eq!(a.get::<&str>("INPUT").unwrap(), "file:/x");
        let input = a.file("INPUT").unwrap();
        assert!(input.starts_with("/") && input.ends_with("/file:/x"));
        assert_eq!(a.get::<&str>("REFERENCE_SEQUENCE").unwrap(), "/r.fa");
    }
    #[test]
    fn a_reference_that_is_no_local_file_is_an_unusual_name() {
        let given = ["-I", "x", "-O", "o", "-SO", "queryname", "-R"];
        let a = modern("SortSam", &[&given[..], &["http://h/x.fa"]].concat());
        let name = a.get::<&str>("REFERENCE_SEQUENCE").unwrap();
        assert_eq!(name, "http:/h/x.fa");
    }
    #[test]
    fn both_parsers_name_the_java_fields() {
        let caller = legacy_caller_arguments("CompareSAMs").unwrap();
        let mut parser = LegacyCommandLineArgumentParser::new(caller, |_, _| {}).unwrap();
        let args = ["x", "O=z", "y"].map(str::to_owned);
        assert!(parser.parseArguments(&mut std::io::sink(), &args).unwrap());
        let a = Arguments::new(&parser);
        assert_eq!(a.texts("SAM_FILES").unwrap(), ["x", "y"]);
        assert_eq!(a.get::<i32>("LOW_MQ_THRESHOLD").unwrap(), 3);
    }
    /// The names that `SharedFiles` compares. A line of an arguments file is no file by itself.
    #[test]
    fn a_file_of_arguments_counts_and_not_its_lines() {
        let dir = std::env::temp_dir().join(format!("arguments-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let file = |name: &str, text: &str| {
            let path = dir.join(name).to_str().unwrap().to_owned();
            std::fs::write(&path, text).unwrap();
            path
        };
        let names = |a: &Arguments| {
            let names = a.file_names().filter(|(field, _)| *field != "TMP_DIR");
            let mut names: Vec<_> = names.map(|(f, name)| format!("{f}={name}")).collect();
            names.sort_unstable();
            names
        };
        let list = file("in.list", "a.bam\nb.bam\n");
        let lines = format!("-I\n{list}\n-O\nout.bam\n-RGDT\n2020-01-01\n");
        for name in ["x.args", "x.list", "x.txt", "x"] {
            let x = file(name, &lines.replace("-RGDT\n2020-01-01\n", ""));
            let read = [&list, &x].map(|name| format!("ARGUMENTS_FILE={name}"));
            let mut expected: Vec<_> = read.into();
            expected.extend(["INPUT=a.bam", "INPUT=b.bam", "OUTPUT=out.bam"].map(str::to_owned));
            let a = modern("MergeSamFiles", &["--arguments_file", &x]);
            assert_eq!(names(&a), expected);
        }
        // A list is only read for a collection, and a date is no file.
        let x = file("y.args", &lines);
        let groups = ["-LB", "l", "-PL", "p", "-PU", "u", "-SM", "s"];
        let args = [&["--arguments_file", &x][..], &groups].concat();
        let a = modern("AddOrReplaceReadGroups", &args);
        let expected = [
            format!("ARGUMENTS_FILE={x}"),
            format!("INPUT={list}"),
            "OUTPUT=out.bam".to_owned(),
        ];
        assert_eq!(names(&a), expected);

        let x = file("options", "O=out.bam\n");
        let caller = legacy_caller_arguments("MergeSamFiles").unwrap();
        let mut parser = LegacyCommandLineArgumentParser::new(caller, |_, _| {}).unwrap();
        let args = [format!("OPTIONS_FILE={x}"), "I=a.bam".to_owned()];
        assert!(parser.parseArguments(&mut std::io::sink(), &args).unwrap());
        let expected = [
            format!("ARGUMENTS_FILE={x}"),
            "INPUT=a.bam".to_owned(),
            "OUTPUT=out.bam".to_owned(),
        ];
        assert_eq!(names(&Arguments::new(&parser)), expected);
        std::fs::remove_dir_all(dir).unwrap();
    }
}
