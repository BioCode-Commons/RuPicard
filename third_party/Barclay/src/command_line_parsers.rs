//! Port of `org.broadinstitute.barclay.argparser` 5.0.0: both command line parsers as Picard uses them.
//!
//! [`CommandLineArgumentParser`] reads `--NAME value`, [`LegacyCommandLineArgumentParser`] reads
//! `NAME=value`. Types and methods keep the names of the Java classes they stand for. Java obtains
//! the argument definitions by reflection from annotated fields. Here the caller passes them:
//! an [`Argument`] holds the annotation and a [`Field`] holds the annotated field with its value,
//! in the order of `CommandLineParserUtilities.getAllFields`, with the arguments of an
//! `@ArgumentCollection` in the place of that field.
//!
//! Not ported, because Picard does not use it: command line plugins, `gatherArgumentValuesOfType`,
//! and `TaggedArgument` fields (no Picard argument accepts a tag, so a tag is always an error).
//!
//! Three orders decide which of several errors is reported and how sets are printed.
//! They were established by black-box runs of Picard 3.5.0 on Temurin 17:
//! - [`CommandLineArgumentParser`] stores values in the order of a `HashMap` keyed by jopt-simple's
//!   option specifications. The hash of a specification is the `List.hashCode` of its sorted names,
//!   with the lowest bit flipped for options whose value is optional.
//! - A `HashSet` whose elements have a value-based `hashCode` follows `java_behavior`.
//! - A `HashSet` of enum constants depends on identity hash codes, which are a property of the JVM
//!   run. Here it keeps insertion order.
#![allow(non_snake_case)]

use rupicard_jdk::java::{
    io::file::file_name,
    lang::{double, integer, j_str::JStr, long, object::JavaHash, throwable::ThrowableRef},
    util::{
        hash_map::{JavaHashMap, JavaKey},
        hash_set::JavaHashSet,
        regex::pattern::Pattern,
    },
};
use std::{
    borrow::Cow,
    cell::{Ref, RefCell},
    cmp::Ordering,
    fmt,
    io::Write,
    rc::Rc,
    sync::Arc,
};

pub type Text = Cow<'static, str>;
pub type Result<T> = std::result::Result<T, ThrowableRef>;
/// Receives log4j warnings: the simple name of the logging class and the message.
pub type Logger = fn(logger: &'static str, message: &str);

pub const COMMAND_LINE_EXCEPTION: &str =
    "org.broadinstitute.barclay.argparser.CommandLineException";
pub const BAD_ARGUMENT_VALUE: &str =
    "org.broadinstitute.barclay.argparser.CommandLineException$BadArgumentValue";
pub const MISSING_ARGUMENT: &str =
    "org.broadinstitute.barclay.argparser.CommandLineException$MissingArgument";
pub const OUT_OF_RANGE_ARGUMENT_VALUE: &str =
    "org.broadinstitute.barclay.argparser.CommandLineException$OutOfRangeArgumentValue";
pub const INTERNAL_EXCEPTION: &str =
    "org.broadinstitute.barclay.argparser.CommandLineException$CommandLineParserInternalException";

/// True for `CommandLineException` and its subclasses, which `CommandLineProgram.parseArgs` catches.
/// The internal exception is no subclass.
pub fn isCommandLineException(error: &ThrowableRef) -> bool {
    matches!(
        error.class(),
        COMMAND_LINE_EXCEPTION
            | BAD_ARGUMENT_VALUE
            | MISSING_ARGUMENT
            | OUT_OF_RANGE_ARGUMENT_VALUE
    )
}

fn throwable(class: &'static str, message: impl Into<JStr>) -> ThrowableRef {
    ThrowableRef::message(class, Some(Arc::new(message.into())))
}
fn command_line_exception(message: impl Into<JStr>) -> ThrowableRef {
    throwable(COMMAND_LINE_EXCEPTION, message)
}
fn internal_exception(message: impl Into<JStr>) -> ThrowableRef {
    throwable(INTERNAL_EXCEPTION, message)
}
fn illegal_value(message: &str) -> ThrowableRef {
    throwable(
        BAD_ARGUMENT_VALUE,
        format!("Illegal argument value: {message}"),
    )
}
fn bad_argument_value(name: &str, value: &str, message: &str) -> ThrowableRef {
    throwable(
        BAD_ARGUMENT_VALUE,
        format!("Argument {name} has a bad value: {value}. {message}"),
    )
}
fn missing_argument(name: &str, message: &str) -> ThrowableRef {
    throwable(
        MISSING_ARGUMENT,
        format!("Argument {name} was missing: {message}"),
    )
}

/// `new FileReader(path)` read to the end. The cause has the text of `FileNotFoundException`.
fn read_file(path: &str, message: &str) -> Result<String> {
    match std::fs::read(path) {
        Ok(bytes) => Ok(String::from_utf8_lossy(&bytes).into_owned()),
        Err(e) => {
            let reason = e.to_string();
            let reason = reason
                .split_once(" (os error")
                .map_or(reason.as_str(), |x| x.0);
            let cause = throwable(
                "java.io.FileNotFoundException",
                format!("{} ({reason})", file_name(path)),
            );
            Err(ThrowableRef::with_cause(
                COMMAND_LINE_EXCEPTION,
                Some(Arc::new(message.into())),
                Some(cause),
            ))
        }
    }
}
/// The lines of `BufferedReader.readLine`.
fn lines(text: &str) -> Vec<&str> {
    let mut result = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        let end = rest.find(['\n', '\r']).unwrap_or(rest.len());
        result.push(&rest[..end]);
        let skip = if rest[end..].starts_with("\r\n") {
            2
        } else {
            1
        };
        rest = rest.get(end + skip..).unwrap_or_default();
    }
    result
}
/// `String.trim`.
fn trim(text: &str) -> &str {
    text.trim_matches(|c| c <= ' ')
}
/// `Character.isWhitespace`.
fn is_java_whitespace(c: char) -> bool {
    matches!(c, '\u{1c}'..='\u{1f}')
        || c.is_whitespace() && !matches!(c, '\u{85}' | '\u{a0}' | '\u{2007}' | '\u{202f}')
}

// ------------------------------------------------------------------------------------------------
// Values and fields
// ------------------------------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EnumConstant {
    pub name: Text,
    /// `toString()`.
    pub text: Text,
    /// `ClpEnum.getHelpDoc()`.
    pub help_doc: Option<Text>,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct EnumClass {
    pub simple_name: Text,
    /// Implements `CommandLineParser.ClpEnum`.
    pub clp_enum: bool,
    pub constants: Vec<EnumConstant>,
}
impl EnumClass {
    /// An enum which overrides neither `toString` nor implements `ClpEnum`.
    pub fn plain(simple_name: &'static str, names: &[&'static str]) -> Rc<Self> {
        Rc::new(Self {
            simple_name: simple_name.into(),
            clp_enum: false,
            constants: names
                .iter()
                .map(|&name| EnumConstant {
                    name: name.into(),
                    text: name.into(),
                    help_doc: None,
                })
                .collect(),
        })
    }
    fn valueOf(self: &Rc<Self>, name: &str) -> Option<Value> {
        let i = self.constants.iter().position(|c| c.name == name)?;
        Some(Value::Enum(self.clone(), i))
    }
}

/// `new T(String)` of a class outside this module. The result is `toString()` of the new object.
pub type Constructor = fn(&str) -> std::result::Result<String, ThrowableRef>;

/// The class of one value: the element type of a collection, the wrapper type of a primitive.
#[derive(Clone, Debug)]
pub enum FieldClass {
    String,
    Integer,
    Long,
    Float,
    Double,
    Boolean,
    File,
    Enum(Rc<EnumClass>),
    Other(Text, Constructor),
}
impl FieldClass {
    pub fn getSimpleName(&self) -> &str {
        match self {
            Self::String => "String",
            Self::Integer => "Integer",
            Self::Long => "Long",
            Self::Float => "Float",
            Self::Double => "Double",
            Self::Boolean => "Boolean",
            Self::File => "File",
            Self::Enum(class) => &class.simple_name,
            Self::Other(name, _) => name,
        }
    }
    fn primitive_name(&self) -> &'static str {
        match self {
            Self::Integer => "int",
            Self::Long => "long",
            Self::Float => "float",
            Self::Double => "double",
            _ => "boolean",
        }
    }
    fn is_number(&self) -> bool {
        matches!(
            self,
            Self::Integer | Self::Long | Self::Float | Self::Double
        )
    }
    /// Java's string constructor or `Enum.valueOf`; `None` if it throws.
    pub fn construct(&self, text: &str) -> Option<Value> {
        let java = || JStr::from(text);
        Some(match self {
            Self::String => Value::String(text.into()),
            Self::Integer => Value::Integer(integer::parseInt(&java()).ok()?),
            Self::Long => Value::Long(long::parseLong(&java()).ok()?),
            Self::Float => Value::Float(double::parseFloat(&java()).ok()?),
            Self::Double => Value::Double(double::parseDouble(&java()).ok()?),
            Self::Boolean => Value::Boolean(text.eq_ignore_ascii_case("true")),
            Self::File => Value::File(file_name(text)),
            Self::Enum(class) => class.valueOf(text)?,
            Self::Other(_, constructor) => Value::Other {
                text: constructor(text).ok()?,
                source: text.into(),
            },
        })
    }
}

#[derive(Clone, Debug)]
pub enum Value {
    String(String),
    Integer(i32),
    Long(i64),
    Float(f32),
    Double(f64),
    Boolean(bool),
    File(String),
    Enum(Rc<EnumClass>, usize),
    /// `text` is `toString()` of the object. It can say less than `source`, from which the
    /// object was made: a time zone may have no name that can be read again.
    Other {
        text: String,
        source: String,
    },
}
/// Java's `toString()`.
impl fmt::Display for Value {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::String(v) | Self::File(v) | Self::Other { text: v, .. } => f.write_str(v),
            Self::Integer(v) => v.fmt(f),
            Self::Long(v) => v.fmt(f),
            Self::Float(v) => f.write_str(&double::floatToString(*v)),
            Self::Double(v) => f.write_str(&double::toString(*v)),
            Self::Boolean(v) => v.fmt(f),
            Self::Enum(class, i) => f.write_str(&class.constants[*i].text),
        }
    }
}
impl Value {
    /// `Enum.name()`; `toString()` of any other value.
    pub fn name(&self) -> String {
        match self {
            Self::Enum(class, i) => class.constants[*i].name.clone().into_owned(),
            _ => self.to_string(),
        }
    }
    /// The text of a string, a path, or an object of a class outside this module.
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Self::String(v) | Self::File(v) | Self::Other { text: v, .. } => Some(v),
            _ => None,
        }
    }
    /// `Number.doubleValue()`; NaN for a value which is no number.
    pub fn doubleValue(&self) -> f64 {
        match self {
            Self::Integer(v) => f64::from(*v),
            Self::Long(v) => *v as f64,
            Self::Float(v) => f64::from(*v),
            Self::Double(v) => *v,
            _ => f64::NAN,
        }
    }
    /// `compareTo`. All elements of a collection have one class.
    fn compareTo(&self, other: &Self) -> Ordering {
        match (self, other) {
            (Self::Integer(a), Self::Integer(b)) => a.cmp(b),
            (Self::Long(a), Self::Long(b)) => a.cmp(b),
            (Self::Float(a), Self::Float(b)) => a.total_cmp(b),
            (Self::Double(a), Self::Double(b)) => a.total_cmp(b),
            (Self::Enum(_, a), Self::Enum(_, b)) => a.cmp(b),
            _ => self
                .to_string()
                .encode_utf16()
                .cmp(other.to_string().encode_utf16()),
        }
    }
}
impl JavaKey for Value {
    fn hash_code(&self) -> i32 {
        let long = |v: i64| (v ^ ((v as u64) >> 32) as i64) as i32;
        match self {
            Self::Integer(v) => *v,
            Self::Long(v) => long(*v),
            Self::Float(v) => v.to_bits() as i32,
            Self::Double(v) => long(v.to_bits() as i64),
            Self::Boolean(v) => {
                if *v {
                    1231
                } else {
                    1237
                }
            }
            // The Javadoc of java.io.File gives this value for UNIX systems.
            Self::File(v) => v.java_hash() ^ 1_234_321,
            Self::String(v) | Self::Other { text: v, .. } => v.java_hash(),
            Self::Enum(_, i) => *i as i32,
        }
    }
    fn equals(&self, other: &Self) -> bool {
        self.compareTo(other) == Ordering::Equal
    }
    fn compare_to(&self, other: &Self) -> Option<Ordering> {
        (!matches!(self, Self::Enum(..) | Self::Other { .. })).then(|| self.compareTo(other))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CollectionClass {
    List,
    HashSet,
    LinkedHashSet,
    TreeSet,
    EnumSet,
}
/// The object in a collection field. Fields of several programs may share it.
pub struct Collection {
    class: CollectionClass,
    items: Vec<Value>,
    /// Present for a `HashSet` whose order the JDK model can give.
    hashed: Option<JavaHashSet<Value>>,
}
impl Collection {
    pub fn new(class: CollectionClass, items: impl IntoIterator<Item = Value>) -> Self {
        let mut result = Self {
            class,
            items: Vec::new(),
            hashed: (class == CollectionClass::HashSet).then(JavaHashSet::new),
        };
        for item in items {
            result.add(item);
        }
        result
    }
    pub fn add(&mut self, value: Value) {
        if self.class != CollectionClass::List && self.items.iter().any(|item| item.equals(&value))
        {
            return;
        }
        if matches!(value, Value::Enum(..)) {
            self.hashed = None;
        } else if let Some(set) = &mut self.hashed {
            set.add(value.clone());
        }
        let end = match self.class {
            CollectionClass::TreeSet | CollectionClass::EnumSet => self
                .items
                .partition_point(|item| item.compareTo(&value) == Ordering::Less),
            _ => self.items.len(),
        };
        self.items.insert(end, value);
    }
    pub fn clear(&mut self) {
        self.items.clear();
        if let Some(set) = &mut self.hashed {
            set.clear();
        } else if self.class == CollectionClass::HashSet {
            self.hashed = Some(JavaHashSet::new());
        }
    }
    pub fn class(&self) -> CollectionClass {
        self.class
    }
    pub fn size(&self) -> usize {
        self.items.len()
    }
    /// The elements in iteration order.
    pub fn iter(&self) -> Vec<&Value> {
        match &self.hashed {
            Some(set) => set.iter().collect(),
            None => self.items.iter().collect(),
        }
    }
}
/// `AbstractCollection.toString()`.
impl fmt::Display for Collection {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "[{}]", join(self.iter(), ", "))
    }
}
fn join<T: fmt::Display>(items: impl IntoIterator<Item = T>, delimiter: &str) -> String {
    let items: Vec<_> = items.into_iter().map(|item| item.to_string()).collect();
    items.join(delimiter)
}

#[derive(Clone)]
pub enum FieldValue {
    Scalar(Option<Value>),
    /// `None` is a null reference. The parsers replace it by an empty list.
    Collection(Option<Rc<RefCell<Collection>>>),
}

/// An annotated field of the caller's object.
#[derive(Clone)]
pub struct Field {
    pub name: Text,
    /// The class which declares the field, for the text of Java's reflection error.
    pub declaring_class: Text,
    pub class: FieldClass,
    pub primitive: bool,
    /// Declared `final`. Reflection sets such a field all the same.
    pub isFinal: bool,
    /// `@Hidden`.
    pub hidden: bool,
    /// `@Advanced`.
    pub advanced: bool,
    /// `@DeprecatedFeature` with its detail text.
    pub deprecated: Option<Text>,
    pub value: FieldValue,
}
impl Field {
    pub fn scalar(
        declaring_class: impl Into<Text>,
        name: impl Into<Text>,
        class: FieldClass,
        value: Option<Value>,
    ) -> Self {
        Self {
            name: name.into(),
            declaring_class: declaring_class.into(),
            class,
            primitive: false,
            isFinal: false,
            hidden: false,
            advanced: false,
            deprecated: None,
            value: FieldValue::Scalar(value),
        }
    }
    pub fn primitive(
        declaring_class: impl Into<Text>,
        name: impl Into<Text>,
        class: FieldClass,
        value: Value,
    ) -> Self {
        Self {
            primitive: true,
            ..Self::scalar(declaring_class, name, class, Some(value))
        }
    }
    pub fn collection(
        declaring_class: impl Into<Text>,
        name: impl Into<Text>,
        class: FieldClass,
        value: Option<Collection>,
    ) -> Self {
        Self {
            value: FieldValue::Collection(value.map(|v| Rc::new(RefCell::new(v)))),
            ..Self::scalar(declaring_class, name, class, None)
        }
    }
    pub fn isCollection(&self) -> bool {
        matches!(self.value, FieldValue::Collection(_))
    }
    /// The value of a field which is no collection.
    pub fn get(&self) -> Option<&Value> {
        match &self.value {
            FieldValue::Scalar(value) => value.as_ref(),
            FieldValue::Collection(_) => None,
        }
    }
    /// The object in a collection field.
    pub fn elements(&self) -> Option<Ref<'_, Collection>> {
        match &self.value {
            FieldValue::Collection(Some(value)) => Some(value.borrow()),
            _ => None,
        }
    }
    fn is_null(&self) -> bool {
        matches!(
            self.value,
            FieldValue::Scalar(None) | FieldValue::Collection(None)
        )
    }
    fn initialize_collection(&mut self) {
        if let FieldValue::Collection(value @ None) = &mut self.value {
            let list = Collection::new(CollectionClass::List, []);
            *value = Some(Rc::new(RefCell::new(list)));
        }
    }
    fn update(&self, change: impl FnOnce(&mut Collection)) {
        if let FieldValue::Collection(Some(value)) = &self.value {
            change(&mut value.borrow_mut());
        }
    }
    fn size(&self) -> usize {
        self.elements().map_or(0, |c| c.size())
    }
    /// Null and an empty collection are the same to both parsers.
    fn default_text(&self) -> String {
        match &self.value {
            FieldValue::Scalar(Some(value)) => value.to_string(),
            FieldValue::Collection(Some(c)) if c.borrow().size() > 0 => c.borrow().to_string(),
            _ => NULL_ARGUMENT_STRING.into(),
        }
    }
    fn text(&self) -> String {
        match &self.value {
            FieldValue::Scalar(Some(value)) => value.to_string(),
            FieldValue::Collection(Some(c)) => c.borrow().to_string(),
            _ => "null".into(),
        }
    }
}

/// `@Argument`.
#[derive(Clone, Debug)]
pub struct Argument {
    pub fullName: Text,
    pub shortName: Text,
    pub doc: Text,
    pub optional: bool,
    pub mutex: Vec<Text>,
    pub common: bool,
    pub suppressFileExpansion: bool,
    pub special: bool,
    pub sensitive: bool,
    pub minElements: i32,
    pub maxElements: i32,
    pub minValue: f64,
    pub maxValue: f64,
    pub minRecommendedValue: f64,
    pub maxRecommendedValue: f64,
}
impl Default for Argument {
    fn default() -> Self {
        Self {
            fullName: "".into(),
            shortName: "".into(),
            doc: "Undocumented option".into(),
            optional: false,
            mutex: Vec::new(),
            common: false,
            suppressFileExpansion: false,
            special: false,
            sensitive: false,
            minElements: 0,
            maxElements: i32::MAX,
            minValue: f64::NEG_INFINITY,
            maxValue: f64::INFINITY,
            minRecommendedValue: f64::NEG_INFINITY,
            maxRecommendedValue: f64::INFINITY,
        }
    }
}
/// `@PositionalArguments`.
#[derive(Clone, Debug)]
pub struct PositionalArguments {
    pub minElements: i32,
    pub maxElements: i32,
    pub doc: Text,
}

/// The caller's object: what the parsers read from its class, and its annotated fields.
#[derive(Clone, Default)]
pub struct CallerArguments {
    pub simple_name: Text,
    pub package_name: Text,
    /// `Package.getImplementationVersion()`.
    pub implementation_version: Option<Text>,
    /// `CommandLineProgramProperties.summary`; `None` without the annotation.
    pub summary: Option<Text>,
    /// `@ExperimentalFeature`.
    pub experimental: bool,
    /// `@BetaFeature`.
    pub beta: bool,
    pub arguments: Vec<(Argument, Field)>,
    pub positional: Option<(PositionalArguments, Field)>,
}
impl CallerArguments {
    /// The names and values of `SpecialArgumentsCollection`. `CommandLineProgram` declares it after
    /// the reference argument, and leaves it out if it chooses the legacy parser.
    pub fn special_arguments() -> Vec<(Argument, Field)> {
        const CLASS: &str = "org.broadinstitute.barclay.argparser.SpecialArgumentsCollection";
        let flag =
            |field: &'static str, full: &'static str, short: &'static str, doc: &'static str| {
                (
                    Argument {
                        fullName: full.into(),
                        shortName: short.into(),
                        doc: doc.into(),
                        special: true,
                        ..Argument::default()
                    },
                    Field::primitive(CLASS, field, FieldClass::Boolean, Value::Boolean(false)),
                )
            };
        let mut hidden = flag(
            "SHOW_HIDDEN",
            SHOW_HIDDEN_FULLNAME,
            SHOW_HIDDEN_FULLNAME,
            "display hidden arguments",
        );
        hidden.1.advanced = true;
        vec![
            flag("HELP", HELP_FULLNAME, "h", "display the help message"),
            flag(
                "VERSION",
                VERSION_FULLNAME,
                "",
                "display the version number for this tool",
            ),
            (
                Argument {
                    fullName: ARGUMENTS_FILE_FULLNAME.into(),
                    doc: "read one or more arguments files and add them to the command line".into(),
                    optional: true,
                    special: true,
                    ..Argument::default()
                },
                Field::collection(
                    CLASS,
                    "ARGUMENTS_FILE",
                    FieldClass::File,
                    Some(Collection::new(CollectionClass::List, [])),
                ),
            ),
            hidden,
        ]
    }
    /// What remains if `specialArgumentsCollection` is a `new Object()`.
    pub fn without_special_arguments(mut self) -> Self {
        self.arguments.retain(|(argument, _)| !argument.special);
        self
    }
}

pub trait CommandLineParser {
    /// Returns true if the program should run. The legacy parser reports an invalid command line on
    /// `messageStream` and returns false; the other parser returns an exception.
    fn parseArguments(&mut self, messageStream: &mut dyn Write, args: &[String]) -> Result<bool>;
    fn getCommandLine(&self) -> String;
    fn getStandardUsagePreamble(&self) -> String;
    fn getVersion(&self) -> String;
    fn usage(&self, printCommon: bool, printHidden: bool) -> Result<String>;
    /// The annotated fields in definition order, with the values set so far.
    fn getFields(&self) -> Vec<&Field>;
    /// Looks up a field by name only if supplied by the caller, including via a file.
    fn getExplicitField(&self, name: &str) -> Option<&Field>;
    fn getPositionalField(&self) -> Option<&Field>;
    /// The files from which arguments or values were read. No field has these names if the lines of
    /// the file have become the values.
    fn files_read(&self) -> Vec<&str>;
}

const NULL_ARGUMENT_STRING: &str = "null";
const HELP_FULLNAME: &str = "help";
const VERSION_FULLNAME: &str = "version";
const ARGUMENTS_FILE_FULLNAME: &str = "arguments_file";
const SHOW_HIDDEN_FULLNAME: &str = "showHidden";
const OPTION_DOC_PREFIX: &str = "Possible values: {";
const OPTION_DOC_SUFFIX: &str = "} ";
const BETA_PREFIX: &str = "\n\n**BETA FEATURE - WORK IN PROGRESS**\n\n";
const EXPERIMENTAL_PREFIX: &str = "\n\n**EXPERIMENTAL FEATURE - USE AT YOUR OWN RISK**\n\n";
const ARGUMENT_COLUMN_WIDTH: usize = 30;
const DESCRIPTION_COLUMN_WIDTH: usize = 90;

fn feature_prefix(caller: &CallerArguments) -> &'static str {
    if caller.experimental {
        EXPERIMENTAL_PREFIX
    } else if caller.beta {
        BETA_PREFIX
    } else {
        ""
    }
}
fn check_features(caller: &CallerArguments) -> Result<()> {
    if caller.experimental && caller.beta {
        return Err(internal_exception(
            "Features cannot be both Beta and Experimental",
        ));
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------------
// Text layout
// ------------------------------------------------------------------------------------------------

/// `WordUtils.wrap(line, width)` of Commons Lang: breaks at spaces, never inside a word.
fn wrap(line: &str, width: usize) -> String {
    const SPACE: u16 = b' ' as u16;
    let units: Vec<u16> = line.encode_utf16().collect();
    let mut out: Vec<u16> = Vec::with_capacity(units.len() + 32);
    let mut offset = 0;
    while offset < units.len() {
        let window = &units[offset..units.len().min(offset + width + 1)];
        if window[0] == SPACE {
            offset += 1;
            continue;
        }
        if units.len() - offset <= width {
            break;
        }
        let cut = window
            .iter()
            .rposition(|&u| u == SPACE)
            .map(|i| offset + i)
            .or_else(|| {
                let start = offset + width;
                units[start..]
                    .iter()
                    .position(|&u| u == SPACE)
                    .map(|i| start + i)
            });
        let Some(cut) = cut else {
            break;
        };
        out.extend_from_slice(&units[offset..cut]);
        out.push(b'\n' as u16);
        offset = cut + 1;
    }
    out.extend_from_slice(&units[offset..]);
    String::from_utf16_lossy(&out)
}
/// `Utils.wrapParagraph`.
fn wrapParagraph(input: &str, width: usize) -> String {
    let mut out = join(lines(input).into_iter().map(|line| wrap(line, width)), "\n");
    if input.ends_with('\n') {
        out.push('\n');
    }
    out
}
/// Appends a wrapped description behind the label column.
fn push_description(out: &mut String, description: &str) {
    let wrapped = wrapParagraph(description, DESCRIPTION_COLUMN_WIDTH);
    // String.split drops trailing empty strings, but keeps the only one.
    for (i, line) in wrapped.trim_end_matches('\n').split('\n').enumerate() {
        if i > 0 {
            push_spaces(out, ARGUMENT_COLUMN_WIDTH);
        }
        out.push_str(line);
        out.push('\n');
    }
}
fn push_spaces(out: &mut String, count: usize) {
    out.extend(std::iter::repeat_n(' ', count));
}
/// Fills the label column, or starts a new line if the last label is wider.
fn push_label_gap(out: &mut String, label: &str) {
    let width = label.encode_utf16().count();
    if width > ARGUMENT_COLUMN_WIDTH {
        out.push('\n');
        push_spaces(out, ARGUMENT_COLUMN_WIDTH);
    } else {
        push_spaces(out, ARGUMENT_COLUMN_WIDTH - width);
    }
}

// ------------------------------------------------------------------------------------------------
// Definitions of the POSIX style parser
// ------------------------------------------------------------------------------------------------

/// `ArgumentDefinition.constructFromString`.
fn constructFromString(class: &FieldClass, stringValue: &str, argumentName: &str) -> Result<Value> {
    class.construct(stringValue).ok_or_else(|| {
        let message = match class {
            FieldClass::Enum(class) => format!(
                "'{stringValue}' is not a valid value for {}. Allowed values are {}",
                class.simple_name,
                getEnumOptions(class)
            ),
            _ => format!(
                "Failure constructing '{}' from the string '{stringValue}'.",
                class.getSimpleName()
            ),
        };
        bad_argument_value(argumentName, stringValue, &message)
    })
}
fn getEnumOptions(class: &EnumClass) -> String {
    if class.clp_enum {
        let options = class.constants.iter().map(|c| {
            let doc = c.help_doc.as_deref().unwrap_or("null");
            format!("{} ({doc})", c.name)
        });
        join(options, "\n")
    } else {
        let names = join(class.constants.iter().map(|c| &c.name), ", ");
        format!("{OPTION_DOC_PREFIX}{names}{OPTION_DOC_SUFFIX}")
    }
}

pub struct NamedArgumentDefinition {
    argument: Argument,
    field: Field,
    defaultValueAsString: String,
    isOptional: bool,
    mutuallyExclusiveArgs: Vec<Text>,
    hasBeenSet: bool,
    originalCommandLineValues: Option<Vec<String>>,
}
impl NamedArgumentDefinition {
    fn new(argument: Argument, mut field: Field) -> Result<Self> {
        let defaultValueAsString = field.default_text();
        let isOptional = argument.optional || defaultValueAsString != NULL_ARGUMENT_STRING;
        let mut mutuallyExclusiveArgs: Vec<Text> = Vec::new();
        for name in &argument.mutex {
            if !mutuallyExclusiveArgs.contains(name) {
                mutuallyExclusiveArgs.push(name.clone());
            }
        }
        if field.isCollection() {
            field.initialize_collection();
        }
        let definition = Self {
            argument,
            field,
            defaultValueAsString,
            isOptional,
            mutuallyExclusiveArgs,
            hasBeenSet: false,
            originalCommandLineValues: None,
        };
        if !isOptional && (definition.isHidden() || definition.isAdvanced()) {
            let annotation = if definition.isHidden() {
                "Hidden"
            } else {
                "Advanced"
            };
            return Err(internal_exception(format!(
                "A required argument cannot be annotated with @{annotation}: {}",
                definition.getLongName()
            )));
        }
        if !definition.isCollection() && definition.argument.suppressFileExpansion {
            return Err(internal_exception(
                "suppressFileExpansion can only be used for collection arguments",
            ));
        }
        definition.validateBoundsDefinitions()?;
        Ok(definition)
    }
    pub fn getUnderlyingField(&self) -> &Field {
        &self.field
    }
    pub fn getArgumentAnnotation(&self) -> &Argument {
        &self.argument
    }
    pub fn getShortName(&self) -> &str {
        &self.argument.shortName
    }
    pub fn getLongName(&self) -> &str {
        if self.argument.fullName.is_empty() {
            &self.field.name
        } else {
            &self.argument.fullName
        }
    }
    pub fn isOptional(&self) -> bool {
        self.isOptional
    }
    pub fn isHidden(&self) -> bool {
        self.field.hidden
    }
    pub fn isAdvanced(&self) -> bool {
        self.field.advanced
    }
    pub fn isCollection(&self) -> bool {
        self.field.isCollection()
    }
    /// For a collection of booleans too, as `getUnderlyingFieldClass` is the element class.
    pub fn isFlag(&self) -> bool {
        matches!(self.field.class, FieldClass::Boolean)
    }
    pub fn getHasBeenSet(&self) -> bool {
        self.hasBeenSet
    }
    pub fn getDefaultValueAsString(&self) -> &str {
        &self.defaultValueAsString
    }
    fn hasBoundedRange(&self) -> bool {
        self.argument.minValue != f64::NEG_INFINITY || self.argument.maxValue != f64::INFINITY
    }
    fn hasRecommendedRange(&self) -> bool {
        self.argument.minRecommendedValue != f64::NEG_INFINITY
            || self.argument.maxRecommendedValue != f64::INFINITY
    }
    fn addMutexTarget(&mut self, target: &str) {
        if !self.mutuallyExclusiveArgs.iter().any(|name| name == target) {
            self.mutuallyExclusiveArgs.push(target.to_owned().into());
        }
    }
    pub fn getArgumentAliases(&self) -> Vec<&str> {
        let mut aliases = Vec::with_capacity(2);
        if !self.getShortName().is_empty() {
            aliases.push(self.getShortName());
        }
        aliases.push(self.getLongName());
        aliases
    }
    pub fn getArgumentAliasDisplayString(&self) -> String {
        self.getArgumentAliases().join("/")
    }
    fn validateBoundsDefinitions(&self) -> Result<()> {
        let a = &self.argument;
        if !self.field.class.is_number() {
            if self.hasBoundedRange() || self.hasRecommendedRange() {
                return Err(internal_exception(format!(
                    "Min/max value ranges can only be set for numeric arguments. Argument --{} has a minimum or maximum value but has a non-numeric type.",
                    self.getLongName()
                )));
            }
        } else if matches!(self.field.class, FieldClass::Integer)
            && [
                a.maxValue,
                a.minValue,
                a.maxRecommendedValue,
                a.minRecommendedValue,
            ]
            .iter()
            .any(|v| !v.is_infinite() && v.fract() != 0.0)
        {
            return Err(internal_exception(format!(
                "Integer argument --{} has a minimum or maximum attribute with a non-integral value.",
                self.getLongName()
            )));
        }
        Ok(())
    }

    fn setArgumentValues(
        &mut self,
        parser: &ParserState,
        messageStream: &mut dyn Write,
        preprocessedValues: Vec<String>,
    ) -> Result<()> {
        if self.isCollection() {
            self.setCollectionValues(parser, messageStream, preprocessedValues)?;
        } else {
            self.setScalarValue(parser, preprocessedValues)?;
        }
        self.hasBeenSet = true;
        Ok(())
    }
    fn setCollectionValues(
        &mut self,
        parser: &ParserState,
        messageStream: &mut dyn Write,
        preprocessedValues: Vec<String>,
    ) -> Result<()> {
        if !parser.appendToCollections {
            self.field.update(Collection::clear);
        }
        for (i, stringValue) in preprocessedValues.iter().enumerate() {
            if stringValue == NULL_ARGUMENT_STRING {
                if i != 0 {
                    (parser.logger)(
                        "NamedArgumentDefinition",
                        &format!(
                            "A \"null\" value was detected for an option after values for that option were already set. Clobbering previously set values for this option: {}.",
                            self.getArgumentAliasDisplayString()
                        ),
                    );
                }
                if !self.isOptional {
                    return Err(command_line_exception(format!(
                        "Non \"null\" value must be provided for '{}'",
                        self.getArgumentAliasDisplayString()
                    )));
                }
                self.field.update(Collection::clear);
                continue;
            }
            let (tag, value) = parser.tagParser.getTaggedOptionForSurrogate(stringValue);
            let expanded = if self.argument.suppressFileExpansion {
                None
            } else {
                expandFromExpansionFile(messageStream, value)?
            };
            let values = match expanded {
                Some(values) => {
                    self.originalCommandLineValues = Some(preprocessedValues.clone());
                    values
                }
                None => vec![value.to_owned()],
            };
            for value in values {
                let actual = self.getValuePopulatedWithTags(tag, &value)?;
                self.checkArgumentRange(Some(&actual), parser.logger)?;
                self.field.update(|c| c.add(actual));
            }
        }
        Ok(())
    }
    fn setScalarValue(&mut self, parser: &ParserState, originalValues: Vec<String>) -> Result<()> {
        if self.hasBeenSet || originalValues.len() > 1 {
            return Err(illegal_value(&format!(
                "Argument '{}' cannot be specified more than once.",
                self.getArgumentAliasDisplayString()
            )));
        }
        let Some(stringValue) = originalValues.first() else {
            // Only a flag can appear without a value.
            self.field.value = FieldValue::Scalar(Some(Value::Boolean(true)));
            return Ok(());
        };
        let value = if stringValue == NULL_ARGUMENT_STRING {
            if self.field.primitive {
                return Err(illegal_value(&format!(
                    "Argument '{}' is not a nullable argument type.",
                    self.getArgumentAliasDisplayString()
                )));
            }
            None
        } else {
            let (tag, value) = parser.tagParser.getTaggedOptionForSurrogate(stringValue);
            Some(self.getValuePopulatedWithTags(tag, value)?)
        };
        self.checkArgumentRange(value.as_ref(), parser.logger)?;
        self.field.value = FieldValue::Scalar(value);
        Ok(())
    }
    fn getValuePopulatedWithTags(&self, tag: Option<&str>, stringValue: &str) -> Result<Value> {
        let value = constructFromString(&self.field.class, stringValue, self.getLongName())?;
        if let Some(tag) = tag {
            return Err(command_line_exception(format!(
                "The argument: \"{}/{}\" does not accept tags: \"{tag}\"",
                self.argument.shortName, self.argument.fullName
            )));
        }
        Ok(value)
    }
    fn checkArgumentRange(&self, value: Option<&Value>, logger: Logger) -> Result<()> {
        if !self.field.class.is_number() {
            return Ok(());
        }
        let a = &self.argument;
        let number = value.map(Value::doubleValue);
        let out_of_range = number.is_none_or(|v| {
            a.minValue != f64::NEG_INFINITY && v < a.minValue
                || a.maxValue != f64::INFINITY && v > a.maxValue
        });
        if !out_of_range {
            return Ok(());
        }
        let text = value.map_or_else(|| "null".into(), Value::to_string);
        if self.hasBoundedRange() {
            let bound = |v: f64| {
                if matches!(value, Some(Value::Integer(_))) {
                    (v as i32).to_string()
                } else {
                    double::toString(v)
                }
            };
            let message = match (a.minValue != f64::NEG_INFINITY, a.maxValue != f64::INFINITY) {
                (true, true) => format!(
                    "allowed range [{}, {}].",
                    bound(a.minValue),
                    bound(a.maxValue)
                ),
                (true, false) => format!("minimum allowed value {}", bound(a.minValue)),
                _ => format!("maximum allowed value {}", bound(a.maxValue)),
            };
            return Err(throwable(
                OUT_OF_RANGE_ARGUMENT_VALUE,
                format!(
                    "Argument {} has a bad value: {text}. {message}",
                    self.getLongName()
                ),
            ));
        }
        if self.hasRecommendedRange() {
            // The condition above uses the hard limits, as in Java. So this happens for null only.
            let (min, max) = (a.minRecommendedValue, a.maxRecommendedValue);
            let advice = match (min != f64::NEG_INFINITY, max != f64::INFINITY) {
                (true, true) => format!(
                    "recommended within range ({},{})",
                    double::toString(min),
                    double::toString(max)
                ),
                (true, false) => format!("minimum recommended is {}", double::toString(min)),
                _ => format!("maximum recommended is {}", double::toString(max)),
            };
            logger(
                "NamedArgumentDefinition",
                &format!(
                    "Argument --{} has value {text}, but {advice}",
                    self.getLongName()
                ),
            );
        }
        Ok(())
    }

    pub fn getCommandLineDisplayString(&self) -> String {
        let pair = |value: &dyn fmt::Display| {
            if self.argument.sensitive {
                format!("--{} ***********", self.getLongName())
            } else {
                format!("--{} {value}", self.getLongName())
            }
        };
        match (&self.originalCommandLineValues, &self.field.value) {
            (Some(values), _) => join(values.iter().map(|v| pair(v)), " "),
            (None, FieldValue::Collection(Some(c))) => {
                join(c.borrow().iter().into_iter().map(|v| pair(v)), " ")
            }
            (None, FieldValue::Scalar(Some(value))) => pair(value),
            _ => String::new(),
        }
    }
    fn getArgumentUsage(&self, all: &[NamedArgumentDefinition]) -> String {
        let mut out = format!("--{}", self.getLongName());
        if !self.getShortName().is_empty() && self.getShortName() != self.getLongName() {
            out.push_str(",-");
            out.push_str(self.getShortName());
        }
        out.push_str(&format!(" <{}>", self.field.class.getSimpleName()));
        let label = out.clone();
        push_label_gap(&mut out, &label);
        let mut description = self.getArgumentDescription(all);
        if let Some(detail) = &self.field.deprecated {
            description = format!("This argument is DEPRECATED ({detail}). {description}");
        }
        push_description(&mut out, &description);
        out.push('\n');
        out
    }
    fn getArgumentDescription(&self, all: &[NamedArgumentDefinition]) -> String {
        let mut out = String::new();
        if !self.argument.doc.is_empty() {
            out.push_str(&self.argument.doc);
            out.push_str("  ");
        }
        if self.isCollection() {
            out.push_str(if self.isOptional {
                "This argument may be specified 0 or more times. "
            } else {
                "This argument must be specified at least once. "
            });
        }
        if self.isOptional {
            out.push_str(&format!("Default value: {}. ", self.defaultValueAsString));
        } else {
            out.push_str("Required. ");
        }
        match &self.field.class {
            FieldClass::Boolean => {
                out.push_str(&format!(
                    "{OPTION_DOC_PREFIX}true, false{OPTION_DOC_SUFFIX}"
                ));
            }
            FieldClass::Enum(class) => out.push_str(&getEnumOptions(class)),
            _ => {}
        }
        if !self.mutuallyExclusiveArgs.is_empty() {
            out.push_str(" Cannot be used in conjunction with argument(s)");
            for name in &self.mutuallyExclusiveArgs {
                // The constructor of the parser has checked that every target exists.
                for target in all.iter().filter(|d| d.has_alias(name)) {
                    out.push(' ');
                    out.push_str(&target.field.name);
                    if !target.getShortName().is_empty() {
                        out.push_str(&format!(" ({})", target.getShortName()));
                    }
                }
            }
        }
        out
    }
    fn has_alias(&self, name: &str) -> bool {
        self.getArgumentAliases().contains(&name)
    }
    fn validateValues(&self, all: &[NamedArgumentDefinition]) -> Result<()> {
        let fullName = self.getLongName();
        let provided: Vec<_> = self
            .mutuallyExclusiveArgs
            .iter()
            .flat_map(|name| all.iter().filter(move |d| d.has_alias(name)))
            .filter(|d| d.hasBeenSet)
            .map(NamedArgumentDefinition::getLongName)
            .collect();
        if self.hasBeenSet && !provided.is_empty() {
            return Err(command_line_exception(format!(
                "Argument '{fullName}' cannot be used in conjunction with argument(s) {}",
                provided.join(" ")
            )));
        }
        let absent = if self.isCollection() {
            self.field.size() == 0
        } else {
            !self.hasBeenSet
        };
        if !self.isOptional && absent && provided.is_empty() {
            let message = if self.mutuallyExclusiveArgs.is_empty() {
                format!("Argument '{fullName}' is required")
            } else {
                format!(
                    "Argument '{fullName}' is required unless one of {{[{}]}} are provided",
                    self.mutuallyExclusiveArgs.join(", ")
                )
            };
            return Err(missing_argument(fullName, &message));
        }
        Ok(())
    }
}

pub struct PositionalArgumentDefinition {
    annotation: PositionalArguments,
    field: Field,
    originalCommandLineValues: Option<Vec<String>>,
}
impl PositionalArgumentDefinition {
    const NAME: &str = "Positional Argument";
    fn new(annotation: PositionalArguments, mut field: Field) -> Result<Self> {
        if !field.isCollection() {
            return Err(internal_exception(
                "@PositionalArguments must be applied to a Collection",
            ));
        }
        if annotation.minElements > annotation.maxElements {
            return Err(internal_exception(
                "In @PositionalArguments, minElements cannot be > maxElements",
            ));
        }
        field.initialize_collection();
        Ok(Self {
            annotation,
            field,
            originalCommandLineValues: None,
        })
    }
    fn getCommandLineDisplayString(&self) -> String {
        match &self.originalCommandLineValues {
            Some(values) => values.join(" "),
            None => self
                .field
                .elements()
                .map_or_else(String::new, |c| join(c.iter(), " ")),
        }
    }
    fn setArgumentValues(
        &mut self,
        messageStream: &mut dyn Write,
        stringValues: Vec<String>,
    ) -> Result<()> {
        let mut expanded = Vec::new();
        for value in &stringValues {
            if let Some(values) = expandFromExpansionFile(messageStream, value)? {
                self.originalCommandLineValues = Some(stringValues.clone());
                expanded.extend(values);
            } else {
                expanded.push(value.clone());
            }
        }
        for value in expanded {
            let value = constructFromString(&self.field.class, &value, Self::NAME)?;
            if self.field.size() as i64 >= i64::from(self.annotation.maxElements) {
                return Err(command_line_exception(format!(
                    "No more than {} positional arguments may be specified.",
                    self.annotation.maxElements
                )));
            }
            self.field.update(|c| c.add(value));
        }
        Ok(())
    }
    fn validateValues(&self) -> Result<()> {
        if (self.field.size() as i64) < i64::from(self.annotation.minElements) {
            return Err(missing_argument(
                Self::NAME,
                &format!(
                    "At least {} positional arguments must be specified.",
                    self.annotation.minElements
                ),
            ));
        }
        Ok(())
    }
    fn getArgumentUsage(&self) -> String {
        let mut out = format!(
            "--POSITIONAL (must be first) <{}>",
            self.field.class.getSimpleName()
        );
        let label = out.clone();
        push_label_gap(&mut out, &label);
        let mut description = String::new();
        if !self.annotation.doc.is_empty() {
            description.push_str(&self.annotation.doc);
            description.push_str("  ");
        }
        description.push_str("This argument must be specified at least once. ");
        if let Some(detail) = &self.field.deprecated {
            description = format!("This argument is DEPRECATED ({detail}). {description}");
        }
        push_description(&mut out, &description);
        out.push('\n');
        out
    }
}

fn is_expansion_file(name: &str) -> bool {
    name.ends_with(".list") || name.ends_with(".args")
}

/// The values in a `.list` or `.args` file, or `None` if the name has another extension.
fn expandFromExpansionFile(
    messageStream: &mut dyn Write,
    stringValue: &str,
) -> Result<Option<Vec<String>>> {
    if !is_expansion_file(stringValue) {
        return Ok(None);
    }
    let message = format!("I/O error loading list file:{stringValue}");
    let text = read_file(stringValue, &message)?;
    let values: Vec<_> = lines(&text)
        .into_iter()
        .map(trim)
        .filter(|line| !line.is_empty() && !line.starts_with('#'))
        .map(str::to_owned)
        .collect();
    if let Some(line) = values.iter().find(|line| line.starts_with('@')) {
        let _ = writeln!(
            messageStream,
            "WARNING: the file {stringValue} has a file extension that causes it to be expanded by the argument parser into multiple argument values , but contains lines with leading '@' characters that may indicate this was unintentional ([{line}])."
        );
    }
    Ok(Some(values))
}

/// Replaces `--name:tag value` by `--name key`, where the key leads back to tag and value.
#[derive(Default)]
struct TaggedArgumentParser {
    /// Key, tag and raw value.
    tagSurrogates: Vec<(String, String, String)>,
}
impl TaggedArgumentParser {
    fn isShortOptionToken(argument: &str) -> bool {
        argument.starts_with('-') && argument != "-" && !Self::isLongOptionToken(argument)
    }
    fn isLongOptionToken(argument: &str) -> bool {
        argument.starts_with("--")
    }
    fn preprocessTaggedOptions(&mut self, args: &[String]) -> Result<Vec<String>> {
        let mut result = Vec::with_capacity(args.len());
        let mut rest = args.iter();
        while let Some(arg) = rest.next() {
            let prefix = if Self::isShortOptionToken(arg) {
                "-"
            } else if Self::isLongOptionToken(arg) {
                "--"
            } else {
                result.push(arg.clone());
                continue;
            };
            self.replaceTaggedOption(prefix, &arg[prefix.len()..], &mut rest, &mut result)?;
        }
        Ok(result)
    }
    fn replaceTaggedOption(
        &mut self,
        optionPrefix: &str,
        optionString: &str,
        userArgIt: &mut std::slice::Iter<'_, String>,
        finalArgList: &mut Vec<String>,
    ) -> Result<()> {
        let Some((optionName, tag)) = optionString.split_once(':') else {
            Self::detectAndRejectHybridSyntax(optionString)?;
            finalArgList.push(format!("{optionPrefix}{optionString}"));
            return Ok(());
        };
        Self::detectAndRejectHybridSyntax(optionName)?;
        let no_value = || {
            command_line_exception(format!(
                "No argument value found for tagged argument: {optionString}"
            ))
        };
        let argValue = userArgIt.as_slice().first().ok_or_else(no_value)?;
        for (part, name) in [(optionName, "argument"), (tag, "tag")] {
            if part.is_empty() {
                return Err(command_line_exception(format!(
                    "Zero length {name} name found in tagged argument: {optionString}"
                )));
            }
        }
        userArgIt.next();
        if Self::isLongOptionToken(argValue) || Self::isShortOptionToken(argValue) {
            return Err(no_value());
        }
        let key = format!("{optionString}:{argValue}");
        if self.tagSurrogates.iter().any(|(k, _, _)| *k == key) {
            return Err(illegal_value(&format!(
                "The argument value: \"{optionString} {argValue}\" was duplicated on the command line"
            )));
        }
        finalArgList.push(format!("{optionPrefix}{optionName}"));
        finalArgList.push(key.clone());
        self.tagSurrogates.push((key, tag.into(), argValue.clone()));
        Ok(())
    }
    fn detectAndRejectHybridSyntax(optionName: &str) -> Result<()> {
        if optionName.contains('=') {
            return Err(command_line_exception(format!(
                "Can't parse option name containing an embedded '=' ({optionName})"
            )));
        }
        Ok(())
    }
    /// The tag and the raw value behind a key, or no tag and the value itself.
    fn getTaggedOptionForSurrogate<'a>(&'a self, value: &'a str) -> (Option<&'a str>, &'a str) {
        self.tagSurrogates
            .iter()
            .find(|(key, _, _)| key == value)
            .map_or((None, value), |(_, tag, raw)| (Some(tag), raw))
    }
}

// ------------------------------------------------------------------------------------------------
// The part of jopt-simple 5 behind joptsimple.BarclayOptionParser
// ------------------------------------------------------------------------------------------------

/// `OptionSpec.options()`: names of one letter first, then the others, each group sorted.
fn option_names(definition: &NamedArgumentDefinition) -> Vec<&str> {
    let mut names = definition.getArgumentAliases();
    names.sort_by_key(|name| {
        (
            name.encode_utf16().count() != 1,
            JStr::from(*name).into_units(),
        )
    });
    names
}
/// `OptionSpec.hashCode()`.
fn option_hash(definition: &NamedArgumentDefinition) -> i32 {
    let list = option_names(definition).iter().fold(1i32, |hash, name| {
        hash.wrapping_mul(31).wrapping_add(name.java_hash())
    });
    list ^ i32::from(definition.isFlag())
}
/// The key of an option specification in jopt-simple's maps.
struct OptionKey {
    hash: i32,
    index: usize,
}
impl JavaKey for OptionKey {
    fn hash_code(&self) -> i32 {
        self.hash
    }
    fn equals(&self, other: &Self) -> bool {
        self.index == other.index
    }
}
/// The indexes of the definitions in the order in which `OptionSet.asMap()` converts their values,
/// and in the order of its key set. The first is a copy of the parser's map from names to options,
/// which also holds the name of the positional arguments.
fn option_order(definitions: &[NamedArgumentDefinition]) -> (Vec<usize>, Vec<usize>) {
    let mut names = JavaHashMap::new();
    names.put("[arguments]", None);
    for (index, definition) in definitions.iter().enumerate() {
        for name in option_names(definition) {
            names.put(name, Some(index));
        }
    }
    let recognized = JavaHashMap::from_entries(names.iter().map(|(name, index)| (*name, *index)));
    let converted: Vec<usize> = recognized.iter().filter_map(|(_, index)| *index).collect();
    let mut specs = JavaHashMap::new();
    for &index in &converted {
        let hash = option_hash(&definitions[index]);
        specs.put(OptionKey { hash, index }, ());
    }
    let keys = specs.iter().map(|(key, _)| key.index).collect();
    (converted, keys)
}
/// The error of an empty value after a flag, which the parser accepts at first.
fn check_conversion(definition: &NamedArgumentDefinition, values: &[String]) -> Result<()> {
    if definition.isFlag() && values.iter().any(String::is_empty) {
        let cause = throwable(
            "joptsimple.ValueConversionException",
            " does not match one of T|True|F|False",
        );
        let names = option_names(definition).join("/");
        return Err(ThrowableRef::with_cause(
            "joptsimple.OptionArgumentConversionException",
            Some(Arc::new(
                format!("Cannot parse argument '' of option {names}").into(),
            )),
            Some(cause),
        ));
    }
    Ok(())
}

/// `joptsimple.OptionSet`.
struct OptionSet {
    /// For each definition the values given, if the option was given.
    values: Vec<Option<Vec<String>>>,
    nonOptionArguments: Vec<String>,
}
/// `StrictBooleanConverter.convert`.
fn strict_boolean(value: &str) -> Option<&'static str> {
    // For equalsIgnoreCase the long s is an s too. No other letter outside ASCII matters here.
    let value = value.replace('\u{17f}', "s");
    let is = |text: &str| value.eq_ignore_ascii_case(text);
    if is("true") || is("t") {
        Some("true")
    } else if is("false") || is("f") {
        Some("false")
    } else {
        None
    }
}
/// `OptionParser.parse`. `BarclayOptionParser` disables clusters of short options.
fn parse_options(definitions: &[NamedArgumentDefinition], args: &[String]) -> Result<OptionSet> {
    let mut set = OptionSet {
        values: definitions.iter().map(|_| None).collect(),
        nonOptionArguments: Vec::new(),
    };
    let mut rest = args.iter();
    while let Some(arg) = rest.next() {
        if arg == "--" {
            set.nonOptionArguments.extend(rest.cloned());
            break;
        }
        let name = if TaggedArgumentParser::isLongOptionToken(arg) {
            &arg[2..]
        } else if TaggedArgumentParser::isShortOptionToken(arg) {
            &arg[1..]
        } else {
            set.nonOptionArguments.push(arg.clone());
            continue;
        };
        let Some(index) = definitions.iter().position(|d| d.has_alias(name)) else {
            // A long option is reported without its dashes, a short one with its dash.
            let shown = arg.strip_prefix("--").unwrap_or(arg);
            return Err(command_line_exception(format!(
                "{shown} is not a recognized option"
            )));
        };
        let definition = &definitions[index];
        let values = set.values[index].get_or_insert_default();
        if definition.isFlag() {
            // The next token is taken only if it is a value of the flag, or empty.
            if let Some(value) = rest.as_slice().first().and_then(|v| {
                if v.is_empty() {
                    Some("")
                } else {
                    strict_boolean(v)
                }
            }) {
                values.push(value.into());
                rest.next();
            }
        } else {
            // A required value may look like an option.
            let value = rest.next().ok_or_else(|| {
                command_line_exception(format!(
                    "Option {} requires an argument",
                    option_names(definition).join("/")
                ))
            })?;
            values.push(value.clone());
        }
    }
    Ok(set)
}

// ------------------------------------------------------------------------------------------------
// The POSIX style parser
// ------------------------------------------------------------------------------------------------

/// `CommandLineParserOptions`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(non_camel_case_types)]
pub enum CommandLineParserOptions {
    APPEND_TO_COLLECTIONS,
}
struct ParserState {
    appendToCollections: bool,
    tagParser: TaggedArgumentParser,
    argumentsFilesLoadedAlready: Vec<String>,
    logger: Logger,
}
pub struct CommandLineArgumentParser {
    caller: CallerArguments,
    namedArgumentDefinitions: Vec<NamedArgumentDefinition>,
    positionalArgumentDefinition: Option<PositionalArgumentDefinition>,
    state: ParserState,
}
impl CommandLineArgumentParser {
    pub fn new(
        mut callerArguments: CallerArguments,
        parserOptions: &[CommandLineParserOptions],
        logger: Logger,
    ) -> Result<Self> {
        check_features(&callerArguments)?;
        let mut definitions: Vec<NamedArgumentDefinition> = Vec::new();
        for (argument, field) in std::mem::take(&mut callerArguments.arguments) {
            let definition = NamedArgumentDefinition::new(argument, field)?;
            let aliases = definition.getArgumentAliases();
            if aliases
                .iter()
                .any(|name| definitions.iter().any(|d| d.has_alias(name)))
            {
                return Err(internal_exception(format!(
                    "{} has already been used.",
                    definition.getArgumentAliasDisplayString()
                )));
            }
            definitions.push(definition);
        }
        let positionalArgumentDefinition = callerArguments
            .positional
            .take()
            .map(|(annotation, field)| PositionalArgumentDefinition::new(annotation, field))
            .transpose()?;
        // validateArgumentDefinitions: every mutex target exists, and the relation is symmetric.
        for source in 0..definitions.len() {
            for name in definitions[source].mutuallyExclusiveArgs.clone() {
                let Some(target) = definitions.iter().position(|d| d.has_alias(&name)) else {
                    return Err(internal_exception(format!(
                        "Argument '{}' references a nonexistent mutex argument '{name}'",
                        definitions[source].getArgumentAliasDisplayString()
                    )));
                };
                let long = definitions[source].getLongName().to_owned();
                definitions[target].addMutexTarget(&long);
            }
        }
        Ok(Self {
            caller: callerArguments,
            namedArgumentDefinitions: definitions,
            positionalArgumentDefinition,
            state: ParserState {
                appendToCollections: parserOptions
                    .contains(&CommandLineParserOptions::APPEND_TO_COLLECTIONS),
                tagParser: TaggedArgumentParser::default(),
                argumentsFilesLoadedAlready: Vec::new(),
                logger,
            },
        })
    }
    pub fn getNamedArgumentDefinitions(&self) -> &[NamedArgumentDefinition] {
        &self.namedArgumentDefinitions
    }
    pub fn getNamedArgumentDefinitionByAlias(
        &self,
        argumentAlias: &str,
    ) -> Option<&NamedArgumentDefinition> {
        self.namedArgumentDefinitions
            .iter()
            .find(|d| d.has_alias(argumentAlias))
    }
    /// The definition of a special argument, and its values if it was given.
    fn special_values<'a>(
        &self,
        parsed: &'a OptionSet,
        name: &str,
    ) -> Option<(&NamedArgumentDefinition, &'a [String])> {
        let mut definitions = self.namedArgumentDefinitions.iter().zip(&parsed.values);
        let (definition, values) = definitions.find(|(d, _)| d.has_alias(name))?;
        Some((definition, values.as_deref()?))
    }
    fn isSpecialFlagSet(&self, parsedArguments: &OptionSet, flagName: &str) -> Result<bool> {
        let Some((definition, values)) = self.special_values(parsedArguments, flagName) else {
            return Ok(false);
        };
        check_conversion(definition, values)?;
        if values.len() > 1 {
            return Err(throwable(
                "joptsimple.MultipleArgumentsForOptionException",
                format!(
                    "Found multiple arguments for option {}, but you asked for only one",
                    option_names(definition).join("/")
                ),
            ));
        }
        Ok(values.first().is_none_or(|value| value != "false"))
    }
    fn expandFromArgumentFile(&mut self, argfiles: &[String]) -> Result<Vec<String>> {
        let mut newArgs = Vec::new();
        for (i, file) in argfiles.iter().enumerate() {
            if argfiles[..i].contains(file) || self.state.argumentsFilesLoadedAlready.contains(file)
            {
                continue;
            }
            newArgs.extend(Self::loadArgumentsFile(file)?);
        }
        self.state
            .argumentsFilesLoadedAlready
            .extend_from_slice(argfiles);
        Ok(newArgs)
    }
    fn loadArgumentsFile(argumentsFile: &str) -> Result<Vec<String>> {
        let message = format!("I/O error loading arguments file:{argumentsFile}");
        let text = read_file(argumentsFile, &message)?;
        Ok(lines(&text)
            .into_iter()
            .filter(|line| !line.starts_with('#'))
            .flat_map(|line| line.split(is_java_whitespace))
            .filter(|token| !token.is_empty())
            .map(str::to_owned)
            .collect())
    }
    fn propagateParsedValues(
        &mut self,
        mut parsedArguments: OptionSet,
        messageStream: &mut dyn Write,
    ) -> Result<()> {
        let (converted, keys) = option_order(&self.namedArgumentDefinitions);
        for index in converted {
            if let Some(values) = &parsedArguments.values[index] {
                check_conversion(&self.namedArgumentDefinitions[index], values)?;
            }
        }
        for index in keys {
            if let Some(values) = parsedArguments.values[index].take() {
                self.namedArgumentDefinitions[index].setArgumentValues(
                    &self.state,
                    messageStream,
                    values,
                )?;
            }
        }
        let positional = parsedArguments.nonOptionArguments;
        if !positional.is_empty() {
            let Some(definition) = &mut self.positionalArgumentDefinition else {
                // Java passes the brackets of the list as the separator and the prefix.
                return Err(illegal_value(&format!(
                    "Positional arguments were provided ',{}}}' but no positional argument is defined for this tool.",
                    positional.join("{")
                )));
            };
            definition.setArgumentValues(messageStream, positional)?;
        }
        self.validateArgumentValues()
    }
    fn validateArgumentValues(&self) -> Result<()> {
        for definition in &self.namedArgumentDefinitions {
            definition.validateValues(&self.namedArgumentDefinitions)?;
        }
        if let Some(definition) = &self.positionalArgumentDefinition {
            definition.validateValues()?;
        }
        Ok(())
    }
    fn getUsagePreamble(&self) -> &str {
        match (&self.caller.summary, &self.positionalArgumentDefinition) {
            (Some(summary), _) => summary,
            (None, None) => "Usage: program [arguments...]\n",
            (None, Some(_)) => "Usage: program [arguments...] [positional-arguments...]\n",
        }
    }
    fn printArgumentUsageBlock(
        &self,
        out: &mut String,
        preamble: &str,
        mut args: Vec<&NamedArgumentDefinition>,
    ) {
        if args.is_empty() {
            return;
        }
        out.push_str(preamble);
        // String.CASE_INSENSITIVE_ORDER; all argument names are ASCII.
        args.sort_by_key(|d| d.getLongName().to_ascii_lowercase());
        for definition in args {
            out.push_str(&definition.getArgumentUsage(&self.namedArgumentDefinitions));
        }
    }
}
impl CommandLineParser for CommandLineArgumentParser {
    fn parseArguments(&mut self, messageStream: &mut dyn Write, args: &[String]) -> Result<bool> {
        let mut args = args.to_vec();
        loop {
            let tokens = self.state.tagParser.preprocessTaggedOptions(&args)?;
            let parsed = parse_options(&self.namedArgumentDefinitions, &tokens)?;
            if self.isSpecialFlagSet(&parsed, HELP_FULLNAME)? {
                let hidden = self.isSpecialFlagSet(&parsed, SHOW_HIDDEN_FULLNAME)?;
                let _ = write!(messageStream, "{}", self.usage(true, hidden)?);
                return Ok(false);
            }
            if self.isSpecialFlagSet(&parsed, VERSION_FULLNAME)? {
                let _ = writeln!(messageStream, "{}", self.getVersion());
                return Ok(false);
            }
            if let Some((_, files)) = self.special_values(&parsed, ARGUMENTS_FILE_FULLNAME) {
                let mut newArgs = self.expandFromArgumentFile(files)?;
                if !newArgs.is_empty() {
                    self.state.tagParser.tagSurrogates.clear();
                    newArgs.append(&mut args);
                    args = newArgs;
                    continue;
                }
            }
            self.propagateParsedValues(parsed, messageStream)?;
            return Ok(true);
        }
    }
    fn getCommandLine(&self) -> String {
        let mut out = self.caller.simple_name.clone().into_owned();
        let mut push = |text: String| {
            if !text.is_empty() {
                out.push(' ');
                out.push_str(&text);
            }
        };
        if let Some(definition) = &self.positionalArgumentDefinition {
            push(definition.getCommandLineDisplayString());
        }
        let display = |include: &dyn Fn(&&NamedArgumentDefinition) -> bool| {
            join(
                self.namedArgumentDefinitions
                    .iter()
                    .filter(include)
                    .map(NamedArgumentDefinition::getCommandLineDisplayString),
                " ",
            )
        };
        push(display(&|d| d.hasBeenSet));
        push(display(&|d| {
            !d.hasBeenSet && d.defaultValueAsString != NULL_ARGUMENT_STRING
        }));
        out
    }
    fn getStandardUsagePreamble(&self) -> String {
        format!(
            "{}USAGE: {} [arguments]\n\n",
            feature_prefix(&self.caller),
            self.caller.simple_name
        )
    }
    fn getVersion(&self) -> String {
        let version = self.caller.implementation_version.as_deref();
        format!("Version:{}", version.unwrap_or("null"))
    }
    fn usage(&self, printCommon: bool, printHidden: bool) -> Result<String> {
        let preamble = self.getStandardUsagePreamble() + self.getUsagePreamble();
        let mut out = wrapParagraph(&preamble, DESCRIPTION_COLUMN_WIDTH + ARGUMENT_COLUMN_WIDTH);
        out.push_str(&format!("\n{}\n", self.getVersion()));
        if let Some(definition) = &self.positionalArgumentDefinition {
            out.push_str("\n\nPositional Arguments:\n\n");
            out.push_str(&definition.getArgumentUsage());
        }
        let (optional, required): (Vec<_>, Vec<_>) = self
            .namedArgumentDefinitions
            .iter()
            .filter(|d| (printCommon || !d.argument.common) && (printHidden || !d.isHidden()))
            .partition(|d| d.isOptional);
        self.printArgumentUsageBlock(&mut out, "\n\nRequired Arguments:\n\n", required);
        let (advanced, plain) = optional.into_iter().partition(|d| d.isAdvanced());
        self.printArgumentUsageBlock(&mut out, "\nOptional Arguments:\n\n", plain);
        self.printArgumentUsageBlock(&mut out, "\nAdvanced Arguments:\n\n", advanced);
        Ok(out)
    }
    fn getFields(&self) -> Vec<&Field> {
        let definitions = self.namedArgumentDefinitions.iter();
        definitions.map(|d| &d.field).collect()
    }
    fn getExplicitField(&self, name: &str) -> Option<&Field> {
        self.namedArgumentDefinitions
            .iter()
            .find(|d| d.hasBeenSet && d.field.name == name)
            .map(|d| &d.field)
    }
    fn getPositionalField(&self) -> Option<&Field> {
        self.positionalArgumentDefinition.as_ref().map(|d| &d.field)
    }
    fn files_read(&self) -> Vec<&str> {
        let named = self.namedArgumentDefinitions.iter();
        let positional = self.positionalArgumentDefinition.iter();
        // Values are kept as they were given if one of them was the name of a list.
        let given = named
            .filter_map(|d| d.originalCommandLineValues.as_ref())
            .chain(positional.filter_map(|d| d.originalCommandLineValues.as_ref()));
        let lists = given.flatten().filter(|value| is_expansion_file(value));
        let files = self.state.argumentsFilesLoadedAlready.iter().chain(lists);
        files.map(String::as_str).collect()
    }
}

// ------------------------------------------------------------------------------------------------
// The KEY=VALUE parser
// ------------------------------------------------------------------------------------------------

const OPTIONS_FILE: &str = "OPTIONS_FILE";
const FRAMEWORK_OPTION_DOC: [(&str, &str, &str); 3] = [
    ("--help", "-h", "Displays options specific to this tool."),
    (
        "--stdhelp",
        "-H",
        "Displays options specific to this tool AND options common to all Picard command line tools.",
    ),
    ("--version", "", "Displays program version."),
];

fn upper_case(text: &str) -> String {
    JStr::from(text).toUpperCase_en_US().to_string_lossy()
}

struct OptionDefinition {
    argument: Argument,
    field: Field,
    name: String,
    shortName: String,
    optional: bool,
    defaultValue: String,
    hasBeenSet: bool,
    hasBeenSetFromOptionsFile: bool,
    mutuallyExclusive: Collection,
}
impl OptionDefinition {
    fn new(argument: Argument, mut field: Field, logger: Logger) -> Self {
        field.initialize_collection();
        let name = upper_case(&field.name);
        if field.hidden {
            logger(
                LegacyCommandLineArgumentParser::LOGGER,
                &format!("Hidden annotation is not honored for --{name}"),
            );
        }
        Self {
            shortName: upper_case(&argument.shortName),
            optional: argument.optional || !field.is_null(),
            defaultValue: field.default_text(),
            hasBeenSet: false,
            hasBeenSetFromOptionsFile: false,
            mutuallyExclusive: Collection::new(
                CollectionClass::HashSet,
                argument.mutex.iter().map(|m| Value::String(m.to_string())),
            ),
            name,
            argument,
            field,
        }
    }
    fn is(&self, key: &str) -> bool {
        self.name == key || !self.shortName.is_empty() && self.shortName == key
    }
}

pub struct LegacyCommandLineArgumentParser {
    caller: CallerArguments,
    optionDefinitions: Vec<OptionDefinition>,
    positionalArguments: Option<(PositionalArguments, Field)>,
    commandLine: String,
    /// Options files being read, to end a recursion which exhausts file handles in Java.
    active_files: Vec<String>,
    files_read: Vec<String>,
    logger: Logger,
}
impl LegacyCommandLineArgumentParser {
    const LOGGER: &str = "LegacyCommandLineArgumentParser";

    /// The caller leaves out the special arguments, see
    /// [`CallerArguments::without_special_arguments`].
    pub fn new(mut callerOptions: CallerArguments, logger: Logger) -> Result<Self> {
        let mut definitions: Vec<OptionDefinition> = Vec::new();
        for (argument, field) in std::mem::take(&mut callerOptions.arguments) {
            // handleOptionAnnotation
            if field.isCollection() && argument.maxElements == 0 {
                return Err(internal_exception(format!(
                    "@Argument member {}has maxElements = 0",
                    field.name
                )));
            }
            if field.isCollection() && argument.minElements > argument.maxElements {
                return Err(internal_exception(format!(
                    "In @Argument member {}, minElements cannot be > maxElements",
                    field.name
                )));
            }
            let definition = OptionDefinition::new(argument, field, logger);
            let a = &definition.argument;
            for (set, text) in [
                (
                    a.maxValue != f64::INFINITY,
                    "Maximum allowed value for argument --{} is not enforced",
                ),
                (
                    a.minValue != f64::NEG_INFINITY,
                    "Minimum allowed value for argument --{} is not enforced",
                ),
                (
                    a.maxRecommendedValue != f64::INFINITY,
                    "Maximum recommended value for argument --{} is not checked",
                ),
                (
                    a.minRecommendedValue != f64::NEG_INFINITY,
                    "Minimum recommended value for argument --{} is not checked",
                ),
            ] {
                if set {
                    logger(Self::LOGGER, &text.replace("{}", &definition.name));
                }
            }
            // Only arguments declared before this one learn about it.
            for option in &a.mutex {
                if let Some(target) = definitions.iter_mut().find(|d| d.is(option)) {
                    let name = Value::String(definition.field.name.to_string());
                    target.mutuallyExclusive.add(name);
                }
            }
            for (name, end) in [(&definition.name, "."), (&definition.shortName, "")] {
                if !name.is_empty() && definitions.iter().any(|d| d.is(name)) {
                    return Err(internal_exception(format!(
                        "{name} has already been used{end}"
                    )));
                }
            }
            definitions.push(definition);
        }
        let mut positionalArguments = callerOptions.positional.take();
        if let Some((annotation, field)) = &mut positionalArguments {
            if !field.isCollection() {
                return Err(internal_exception(
                    "@PositionalArguments must be applied to a Collection",
                ));
            }
            if annotation.minElements > annotation.maxElements {
                return Err(internal_exception(
                    "In @PositionalArguments, minElements cannot be > maxElements",
                ));
            }
            field.initialize_collection();
        }
        check_features(&callerOptions)?;
        Ok(Self {
            caller: callerOptions,
            optionDefinitions: definitions,
            positionalArguments,
            commandLine: String::new(),
            active_files: Vec::new(),
            files_read: Vec::new(),
            logger,
        })
    }
    fn hasWebDocumentation(&self) -> bool {
        self.caller.package_name.starts_with("picard")
    }
    fn constructFromString(class: &FieldClass, s: &str) -> std::result::Result<Value, String> {
        class.construct(s).ok_or_else(|| match class {
            FieldClass::Enum(class) => {
                format!("'{s}' is not a valid value for {}.", class.simple_name)
            }
            _ => format!(
                "Problem constructing {} from the string '{s}'.",
                class.getSimpleName()
            ),
        })
    }
    fn parsePositionalArgument(&mut self, out: &mut dyn Write, stringValue: &str) -> bool {
        let error = match &mut self.positionalArguments {
            None => format!("Invalid argument '{stringValue}'."),
            Some((annotation, field)) => {
                match Self::constructFromString(&field.class, stringValue) {
                    Err(message) => message,
                    Ok(_) if field.size() as i64 >= i64::from(annotation.maxElements) => format!(
                        "No more than {} positional arguments may be specified on the command line.",
                        annotation.maxElements
                    ),
                    Ok(value) => {
                        field.update(|c| c.add(value));
                        return true;
                    }
                }
            }
        };
        let _ = writeln!(out, "ERROR: {error}");
        false
    }
    fn parseOption(
        &mut self,
        out: &mut dyn Write,
        key: &str,
        stringValue: &str,
        optionsFile: bool,
    ) -> Result<bool> {
        let key = upper_case(key);
        if key == OPTIONS_FILE {
            self.commandLine
                .push_str(&format!(" {OPTIONS_FILE}={stringValue}"));
            return self.parseOptionsFile(out, stringValue, true);
        }
        let Some(definition) = self.optionDefinitions.iter_mut().find(|d| d.is(&key)) else {
            if !optionsFile {
                let _ = writeln!(out, "ERROR: Unrecognized option: {key}");
            }
            return Ok(optionsFile);
        };
        let collection = definition.field.isCollection();
        let mut fail = |message: String| {
            let _ = writeln!(out, "ERROR: {message}");
            Ok(false)
        };
        if !collection && definition.hasBeenSet && !definition.hasBeenSetFromOptionsFile {
            return fail(format!(
                "Option '{key}' cannot be specified more than once."
            ));
        }
        let value = if stringValue == NULL_ARGUMENT_STRING {
            if !definition.optional {
                return fail(format!("non-null value must be provided for '{key}'."));
            }
            None
        } else {
            match Self::constructFromString(&definition.field.class, stringValue) {
                Ok(value) => Some(value),
                Err(message) => return fail(message),
            }
        };
        if collection {
            match value {
                None => definition.field.update(Collection::clear),
                Some(_)
                    if definition.field.size() as i64
                        >= i64::from(definition.argument.maxElements) =>
                {
                    return fail(format!(
                        "Option '{key}' cannot be used more than {} times.",
                        definition.argument.maxElements
                    ));
                }
                Some(value) => definition.field.update(|c| c.add(value)),
            }
        } else {
            if value.is_none() && definition.field.primitive {
                return Err(throwable(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "Can not set {}{} field {}.{} to null value",
                        if definition.field.isFinal {
                            "final "
                        } else {
                            ""
                        },
                        definition.field.class.primitive_name(),
                        definition.field.declaring_class,
                        definition.field.name
                    ),
                ));
            }
            definition.field.value = FieldValue::Scalar(value);
        }
        definition.hasBeenSet = true;
        definition.hasBeenSetFromOptionsFile = optionsFile;
        Ok(true)
    }
    /// With `optionFileStyleValidation` unknown options are ignored, and an option set in the file
    /// may be set again.
    pub fn parseOptionsFile(
        &mut self,
        out: &mut dyn Write,
        optionsFile: &str,
        optionFileStyleValidation: bool,
    ) -> Result<bool> {
        let message = format!("I/O error loading OPTIONS_FILE={optionsFile}");
        if self.active_files.iter().any(|file| file == optionsFile) {
            return Err(command_line_exception(message));
        }
        let text = read_file(optionsFile, &message)?;
        self.active_files.push(optionsFile.into());
        for line in lines(&text) {
            if line.starts_with('#') || trim(line).is_empty() {
                continue;
            }
            let valid = if let Some((key, value)) = line.split_once('=') {
                let valid = self.parseOption(out, key, value, optionFileStyleValidation)?;
                if !valid {
                    let _ = writeln!(out);
                }
                valid
            } else {
                let _ = writeln!(out, "Strange line in OPTIONS_FILE {optionsFile}: {line}");
                false
            };
            if !valid {
                let _ = write!(out, "{}", self.usage(true, true)?);
                return Ok(false);
            }
        }
        self.files_read.extend(self.active_files.pop());
        Ok(true)
    }
    /// Checks required arguments and completes the command line.
    fn checkNumArguments(&mut self, out: &mut dyn Write) -> bool {
        for definition in &self.optionDefinitions {
            let name = &definition.name;
            let mut others = String::new();
            for option in definition.mutuallyExclusive.iter() {
                let option = option.to_string();
                if let Some(other) = self.optionDefinitions.iter().find(|d| d.is(&option))
                    && other.hasBeenSet
                {
                    others.push(' ');
                    others.push_str(&other.name);
                }
            }
            if definition.hasBeenSet && !others.is_empty() {
                let _ = writeln!(
                    out,
                    "ERROR: Option '{name}' cannot be used in conjunction with option(s){others}"
                );
                return false;
            }
            if definition.field.isCollection() {
                let min = definition.argument.minElements;
                if (definition.field.size() as i64) < i64::from(min) {
                    let _ = writeln!(
                        out,
                        "ERROR: Option '{name}' must be specified at least {min} times."
                    );
                    return false;
                }
            } else if !definition.optional && !definition.hasBeenSet && others.is_empty() {
                let _ = write!(out, "ERROR: Option '{name}' is required");
                let _ = if definition.mutuallyExclusive.size() == 0 {
                    writeln!(out, ".")
                } else {
                    writeln!(
                        out,
                        " unless any of {} are specified.",
                        definition.mutuallyExclusive
                    )
                };
                return false;
            }
        }
        let mut line = String::new();
        if let Some((annotation, field)) = &self.positionalArguments
            && let Some(values) = field.elements()
        {
            if (values.size() as i64) < i64::from(annotation.minElements) {
                let _ = writeln!(
                    out,
                    "ERROR: At least {} positional arguments must be specified.",
                    annotation.minElements
                );
                return false;
            }
            for value in values.iter() {
                line.push_str(&format!(" {value}"));
            }
        }
        for d in self.optionDefinitions.iter().filter(|d| d.hasBeenSet) {
            line.push_str(&format!(" {}={}", d.name, d.field.text()));
        }
        line.push_str("   ");
        for d in &self.optionDefinitions {
            if !d.hasBeenSet && d.defaultValue != NULL_ARGUMENT_STRING {
                line.push_str(&format!(" {}={}", d.name, d.defaultValue));
            }
        }
        self.commandLine.push_str(&line);
        true
    }
    fn getUsagePreamble(&self) -> &str {
        match (&self.caller.summary, &self.positionalArguments) {
            (Some(summary), _) => summary,
            (None, None) => "Usage: program [options...]\n",
            (None, Some(_)) => "Usage: program [options...] [positional-arguments...]\n",
        }
    }
    fn checkForNonASCII(documentationText: &str, location: &str) -> Result<()> {
        let mut units = documentationText.encode_utf16();
        let single = units.next().is_some_and(|u| u > 127) && units.next().is_none();
        let entity = documentationText.split('&').skip(1).any(|rest| {
            rest.trim_start_matches(|c: char| c.is_ascii_alphabetic())
                .starts_with(';')
        });
        if single || entity {
            return Err(throwable(
                "java.lang.AssertionError",
                format!(
                    "Non-ASCII character used in documentation ({location}). Only ASCII characters are allowed."
                ),
            ));
        }
        Ok(())
    }
    fn convertFromHtml(textToConvert: &str) -> Result<String> {
        let mut text = textToConvert.to_owned();
        if !text.contains('<') {
            return Ok(text);
        }
        for (expression, replacement) in [
            (r#"< *a *href=['"](.*?)['"] *>(.*?)</ *a *>"#, "$2 ($1)"),
            (r#"< *a *href=['"](.*?)['"] *>(.*?)< *a */>"#, "$2 ($1)"),
            ("</ *(br|p|table|h[1-4]|pre|hr|li|ul) *>", "\n"),
            ("< *(br|p|table|h[1-4]|pre|hr|li|ul) */>", "\n"),
            ("< *(p|table|h[1-4]|ul|pre) *>", "\n"),
            ("<li>", " - "),
            ("</th>", "\t"),
            (r"<\w*?>", ""),
        ] {
            text = Pattern::compile(expression)
                .and_then(|pattern| pattern.replace_all(&text, replacement))
                .map_err(|e| ThrowableRef::message(e.class, e.message.map(Arc::new)))?;
        }
        Ok(text)
    }
    fn htmlUnescape(text: &str) -> String {
        [
            ("&lt;", "<"),
            ("&gt;", ">"),
            ("&ge;", ">="),
            ("&le;", "<="),
            ("<p>", "\n"),
        ]
        .iter()
        .fold(text.to_owned(), |text, (from, to)| text.replace(from, to))
    }
    fn printOptionUsage(&self, out: &mut String, definition: &OptionDefinition) -> Result<()> {
        Self::printOptionParamUsage(
            out,
            &definition.name,
            &definition.shortName,
            Some(definition.field.class.getSimpleName()),
            &self.makeOptionDescription(definition)?,
        )
    }
    fn printOptionParamUsage(
        out: &mut String,
        name: &str,
        shortName: &str,
        class: Option<&str>,
        optionDescription: &str,
    ) -> Result<()> {
        let label = |name: &str| match class {
            Some(class) => format!("{name}={class}"),
            None => name.to_owned(),
        };
        let mut optionLabel = label(name);
        out.push_str(&optionLabel);
        if !shortName.is_empty() {
            optionLabel = label(shortName);
            out.push('\n');
            out.push_str(&optionLabel);
        }
        push_label_gap(out, &optionLabel);
        Self::checkForNonASCII(optionDescription, name)?;
        push_description(out, &Self::convertFromHtml(optionDescription)?);
        out.push('\n');
        Ok(())
    }
    fn makeOptionDescription(&self, definition: &OptionDefinition) -> Result<String> {
        let mut out = String::new();
        let collection = definition.field.isCollection();
        let has_default = definition.defaultValue != NULL_ARGUMENT_STRING;
        if !definition.argument.doc.is_empty() {
            out.push_str(&definition.argument.doc);
            out.push_str("  ");
        }
        if definition.optional {
            out.push_str(&format!("Default value: {}. ", definition.defaultValue));
            if has_default {
                out.push_str("This option can be set to 'null' to clear the default value. ");
            }
        } else if !collection {
            out.push_str("Required. ");
        }
        match &definition.field.class {
            FieldClass::Boolean => out.push_str("Possible values: {true, false} "),
            FieldClass::Enum(class) if class.clp_enum && !class.constants.is_empty() => {
                out.push_str("Possible values: {\n");
                for c in &class.constants {
                    let doc = c.help_doc.as_deref().unwrap_or("null");
                    out.push_str(&format!("{} ({doc})\n", c.text));
                }
                out.push_str("} ");
            }
            FieldClass::Enum(class) => out.push_str(&format!(
                "Possible values: {{{}}} ",
                join(class.constants.iter().map(|c| &c.text), ", ")
            )),
            _ => {}
        }
        if collection {
            let (min, max) = (
                definition.argument.minElements,
                definition.argument.maxElements,
            );
            out.push_str(&match (min, max) {
                (0, i32::MAX) => "This option may be specified 0 or more times. ".into(),
                (0, _) => format!("This option must be specified no more than {max} times. "),
                (_, i32::MAX) => {
                    format!("This option must be specified at least {min} times. ")
                }
                _ => format!("This option may be specified between {min} and {max} times. "),
            });
            if has_default {
                out.push_str("This option can be set to 'null' to clear the default list. ");
            }
        }
        if definition.mutuallyExclusive.size() > 0 {
            out.push_str(" Cannot be used in conjuction with option(s)");
            for option in definition.mutuallyExclusive.iter() {
                let option = option.to_string();
                let Some(other) = self.optionDefinitions.iter().find(|d| d.is(&option)) else {
                    return Err(command_line_exception(format!(
                        "Invalid option definition in source code.  {option} doesn't match any known option."
                    )));
                };
                out.push(' ');
                out.push_str(&other.name);
                if !other.shortName.is_empty() {
                    out.push_str(&format!(" ({})", other.shortName));
                }
            }
        }
        Ok(out)
    }
}
impl CommandLineParser for LegacyCommandLineArgumentParser {
    fn parseArguments(&mut self, messageStream: &mut dyn Write, args: &[String]) -> Result<bool> {
        self.commandLine = self.caller.simple_name.clone().into_owned();
        let mut rest = args.iter();
        while let Some(arg) = rest.next() {
            let help = match arg.as_str() {
                "-h" | "--help" => Some(false),
                "-H" | "--stdhelp" => Some(true),
                "--version" => {
                    let _ = writeln!(messageStream, "{}", self.getVersion());
                    return Ok(false);
                }
                _ => None,
            };
            if let Some(common) = help {
                let _ = write!(messageStream, "{}", self.usage(common, true)?);
                return Ok(false);
            }
            let (valid, common) = match arg.split_once('=') {
                Some((key, value)) => {
                    let value = if value.is_empty() {
                        rest.next().map_or("", String::as_str)
                    } else {
                        value
                    };
                    (self.parseOption(messageStream, key, value, false)?, true)
                }
                None => (self.parsePositionalArgument(messageStream, arg), false),
            };
            if !valid {
                let _ = write!(messageStream, "\n{}", self.usage(common, true)?);
                return Ok(false);
            }
        }
        if !self.checkNumArguments(messageStream) {
            let _ = write!(messageStream, "\n{}", self.usage(false, true)?);
            return Ok(false);
        }
        Ok(true)
    }
    fn getCommandLine(&self) -> String {
        self.commandLine.clone()
    }
    fn getStandardUsagePreamble(&self) -> String {
        let name = &self.caller.simple_name;
        let documentation = if self.hasWebDocumentation() {
            format!(
                "Documentation: http://broadinstitute.github.io/picard/command-line-overview.html#{name}\n\n"
            )
        } else {
            String::new()
        };
        format!(
            "{}USAGE: {name} [options]\n\n{documentation}",
            feature_prefix(&self.caller)
        )
    }
    fn getVersion(&self) -> String {
        let version = self.caller.implementation_version.as_deref();
        version.unwrap_or("null").into()
    }
    fn usage(&self, printCommon: bool, printHidden: bool) -> Result<String> {
        if !printHidden {
            (self.logger)(
                Self::LOGGER,
                "Hidden arguments are always printed in LegacyCommandLineArgumentParser",
            );
        }
        let preamble = self.getStandardUsagePreamble() + self.getUsagePreamble();
        let preamble = Self::htmlUnescape(&Self::convertFromHtml(&preamble)?);
        Self::checkForNonASCII(&preamble, "Tool description")?;
        let mut out = wrapParagraph(&preamble, ARGUMENT_COLUMN_WIDTH + DESCRIPTION_COLUMN_WIDTH);
        out.push_str(&format!(
            "\nVersion: {}\n\n\nOptions:\n\n",
            self.getVersion()
        ));
        for (name, shortName, doc) in FRAMEWORK_OPTION_DOC {
            Self::printOptionParamUsage(&mut out, name, shortName, None, doc)?;
        }
        for definition in &self.optionDefinitions {
            if printCommon || !definition.argument.common {
                self.printOptionUsage(&mut out, definition)?;
            }
        }
        if printCommon {
            let doc = "File of OPTION_NAME=value pairs.  No positional parameters allowed.  Unlike command-line options, unrecognized options are ignored.  A single-valued option set in an options file may be overridden by a subsequent command-line option.  A line starting with '#' is considered a comment.  Required. ";
            Self::printOptionParamUsage(&mut out, OPTIONS_FILE, "", Some("File"), doc)?;
        }
        Ok(out)
    }
    fn getFields(&self) -> Vec<&Field> {
        self.optionDefinitions.iter().map(|d| &d.field).collect()
    }
    fn getExplicitField(&self, name: &str) -> Option<&Field> {
        self.optionDefinitions
            .iter()
            .find(|d| d.hasBeenSet && d.field.name == name)
            .map(|d| &d.field)
    }
    fn getPositionalField(&self) -> Option<&Field> {
        self.positionalArguments.as_ref().map(|(_, field)| field)
    }
    fn files_read(&self) -> Vec<&str> {
        self.files_read.iter().map(String::as_str).collect()
    }
}

/// The expected texts are the output of Barclay 5.0.0 in the Picard 3.5.0 jar for a Java class
/// with these fields.
#[cfg(test)]
mod tests {
    use super::*;

    fn silent(_: &'static str, _: &str) {}
    fn small() -> CallerArguments {
        let argument = |doc: &'static str, shortName: &'static str| Argument {
            doc: doc.into(),
            shortName: shortName.into(),
            ..Argument::default()
        };
        let string = |s: &str| Value::String(s.into());
        let mut arguments = vec![
            (
                Argument {
                    minValue: 0.0,
                    maxValue: 10.0,
                    ..argument("A count.", "N")
                },
                Field::primitive("Small", "NUM", FieldClass::Integer, Value::Integer(3)),
            ),
            (
                argument("A weight.", "W"),
                Field::scalar("Small", "WEIGHT", FieldClass::Float, None),
            ),
            (
                Argument {
                    optional: true,
                    ..argument("A color.", "")
                },
                Field::scalar(
                    "Small",
                    "COLOR",
                    FieldClass::Enum(EnumClass::plain("Color", &["red", "Green"])),
                    None,
                ),
            ),
            (
                argument("A switch.", "F"),
                Field::scalar(
                    "Small",
                    "FLAG",
                    FieldClass::Boolean,
                    Some(Value::Boolean(false)),
                ),
            ),
            (
                Argument {
                    mutex: vec!["MANY".into()],
                    ..argument("One input.", "")
                },
                Field::scalar("Small", "ONE", FieldClass::String, None),
            ),
            (
                Argument {
                    mutex: vec!["ONE".into()],
                    ..argument("Many inputs.", "M")
                },
                Field::collection("Small", "MANY", FieldClass::String, None),
            ),
            (
                argument("Names.", ""),
                Field::collection(
                    "Small",
                    "NAMES",
                    FieldClass::String,
                    Some(Collection::new(
                        CollectionClass::HashSet,
                        [string("x"), string("yy")],
                    )),
                ),
            ),
        ];
        arguments.extend(CallerArguments::special_arguments());
        CallerArguments {
            simple_name: "Small".into(),
            summary: Some("Tests <b>both</b> parsers.<br />".into()),
            arguments,
            ..CallerArguments::default()
        }
    }
    fn modern() -> CommandLineArgumentParser {
        let options = [CommandLineParserOptions::APPEND_TO_COLLECTIONS];
        CommandLineArgumentParser::new(small(), &options, silent).unwrap()
    }
    fn legacy() -> LegacyCommandLineArgumentParser {
        LegacyCommandLineArgumentParser::new(small().without_special_arguments(), silent).unwrap()
    }
    /// The command line, the exception, or the first line on the message stream.
    fn outcome(parser: &mut dyn CommandLineParser, args: &str) -> String {
        let args: Vec<String> = match args {
            "" => Vec::new(),
            args => args.split('|').map(str::to_owned).collect(),
        };
        let mut messages = Vec::new();
        match parser.parseArguments(&mut messages, &args) {
            Ok(true) => format!("CL {}", parser.getCommandLine()),
            Ok(false) => {
                let text = String::from_utf8(messages).unwrap();
                text.lines().next().unwrap().to_owned()
            }
            Err(e) => {
                let mut text = e.toString().to_string_lossy();
                if let Some(cause) = e.getCause() {
                    text += &format!(" CAUSE {}", cause.toString());
                }
                text.replace("org.broadinstitute.barclay.argparser.", "")
            }
        }
    }

    #[test]
    fn posix_style() {
        for (args, expected) in [
            (
                "",
                "CommandLineException$MissingArgument: Argument WEIGHT was missing: Argument 'WEIGHT' is required",
            ),
            (
                "-W|1|--ONE|a",
                "CL Small --WEIGHT 1.0 --ONE a --NUM 3 --FLAG false --NAMES yy --NAMES x --help false --version false --showHidden false",
            ),
            (
                "-W|1|--ONE|a|--NAMES|q|--NAMES|zz|--FLAG|-N|-0",
                "CL Small --NUM 0 --WEIGHT 1.0 --FLAG true --ONE a --NAMES yy --NAMES zz --NAMES q --NAMES x --help false --version false --showHidden false",
            ),
            (
                "-W|1|--ONE|a|--NAMES|null",
                "CL Small --WEIGHT 1.0 --ONE a  --NUM 3 --FLAG false --help false --version false --showHidden false",
            ),
            (
                "-W|1|--ONE|a|--FLAG|t|--COLOR|null",
                "CL Small --WEIGHT 1.0  --FLAG true --ONE a --NUM 3 --NAMES yy --NAMES x --help false --version false --showHidden false",
            ),
            (
                "-W|1|--ONE|a|--NUM:t|5",
                "CommandLineException: The argument: \"N/\" does not accept tags: \"t\"",
            ),
            (
                "-W|1|--ONE|a|x|y",
                "CommandLineException$BadArgumentValue: Illegal argument value: Positional arguments were provided ',x{y}' but no positional argument is defined for this tool.",
            ),
            (
                "-W|1|--ONE|a|--NOPE",
                "CommandLineException: NOPE is not a recognized option",
            ),
            (
                "-W|1|--ONE|a|-NOPE",
                "CommandLineException: -NOPE is not a recognized option",
            ),
            (
                "-W|1|--ONE|a|-N",
                "CommandLineException: Option N/NUM requires an argument",
            ),
            (
                "-W|1|--ONE|a|-N|null",
                "CommandLineException$BadArgumentValue: Illegal argument value: Argument 'N/NUM' is not a nullable argument type.",
            ),
            (
                "-W|1|--ONE|a|-N|1f",
                "CommandLineException$BadArgumentValue: Argument NUM has a bad value: 1f. Failure constructing 'Integer' from the string '1f'.",
            ),
            (
                "-W|1|--ONE|a|-N|1|-N|2",
                "CommandLineException$BadArgumentValue: Illegal argument value: Argument 'N/NUM' cannot be specified more than once.",
            ),
            (
                "-W|1|--ONE|a|--NUM|11",
                "CommandLineException$OutOfRangeArgumentValue: Argument NUM has a bad value: 11. allowed range [0, 10].",
            ),
            (
                "-W|1|--ONE|a|--NUM=5",
                "CommandLineException: Can't parse option name containing an embedded '=' (NUM=5)",
            ),
            (
                "-W|1|--ONE|a|-M|1",
                "CommandLineException: Argument 'ONE' cannot be used in conjunction with argument(s) MANY",
            ),
            (
                "-W|1",
                "CommandLineException$MissingArgument: Argument ONE was missing: Argument 'ONE' is required unless one of {[MANY]} are provided",
            ),
            (
                "-W|1|--ONE|a|-h|T|-h|F",
                "joptsimple.MultipleArgumentsForOptionException: Found multiple arguments for option h/help, but you asked for only one",
            ),
            (
                "-W|1|--ONE|a|--FLAG|",
                "joptsimple.OptionArgumentConversionException: Cannot parse argument '' of option F/FLAG CAUSE joptsimple.ValueConversionException:  does not match one of T|True|F|False",
            ),
            (
                "-W|1|--ONE|a|--COLOR|green",
                "CommandLineException$BadArgumentValue: Argument COLOR has a bad value: green. 'green' is not a valid value for Color. Allowed values are Possible values: {red, Green} ",
            ),
            (
                "-W|0x1p-1f|-M|b|-M|c",
                "CL Small --WEIGHT 0.5 --MANY b --MANY c --NUM 3 --FLAG false --NAMES yy --NAMES x --help false --version false --showHidden false",
            ),
            (
                "-W|1|--NAMES|x.list",
                "CommandLineException: I/O error loading list file:x.list CAUSE java.io.FileNotFoundException: x.list (No such file or directory)",
            ),
            (
                "-N|x|--COLOR|y|-W|z",
                "CommandLineException$BadArgumentValue: Argument WEIGHT has a bad value: z. Failure constructing 'Float' from the string 'z'.",
            ),
        ] {
            assert_eq!(outcome(&mut modern(), args), expected, "{args}");
        }
    }
    #[test]
    fn legacy_style() {
        for (args, expected) in [
            ("", "ERROR: Option 'WEIGHT' is required."),
            (
                "w=1|One=a",
                "CL Small WEIGHT=1.0 ONE=a    NUM=3 FLAG=false NAMES=[yy, x]",
            ),
            (
                "W=1|ONE=a|N=null",
                "java.lang.IllegalArgumentException: Can not set int field Small.NUM to null value",
            ),
            (
                "W=1|ONE=a|N=1f",
                "ERROR: Problem constructing Integer from the string '1f'.",
            ),
            (
                "W=1|ONE=a|COLOR=green",
                "ERROR: 'green' is not a valid value for Color.",
            ),
            (
                "W=1|ONE=a|N=1|num=2",
                "ERROR: Option 'NUM' cannot be specified more than once.",
            ),
            (
                "W=1|ONE=a|M=2",
                "ERROR: Option 'ONE' cannot be used in conjunction with option(s) MANY",
            ),
            ("W=1|junk", "ERROR: Invalid argument 'junk'."),
            ("NOPE=1", "ERROR: Unrecognized option: NOPE"),
            ("W=null", "ERROR: non-null value must be provided for 'W'."),
            (
                "W=1e-46|MANY=|v|FLAG=yes|N=11|NAMES=q",
                "CL Small NUM=11 WEIGHT=0.0 FLAG=false MANY=[v] NAMES=[yy, q, x]   ",
            ),
            (
                "OPTIONS_FILE=nofile",
                "CommandLineException: I/O error loading OPTIONS_FILE=nofile CAUSE java.io.FileNotFoundException: nofile (No such file or directory)",
            ),
        ] {
            assert_eq!(outcome(&mut legacy(), args), expected, "{args}");
        }
    }
    #[test]
    fn replaces_collections_without_the_append_option() {
        let mut parser = CommandLineArgumentParser::new(small(), &[], silent).unwrap();
        let line = outcome(&mut parser, "-W|1|--ONE|a|--NAMES|q");
        assert!(line.starts_with("CL Small --WEIGHT 1.0 --ONE a --NAMES q --NUM 3 "));
    }
    #[test]
    fn programs_can_share_a_collection() {
        let caller = small();
        let mut first = CommandLineArgumentParser::new(caller.clone(), &[], silent).unwrap();
        outcome(&mut first, "-W|1|--ONE|a|--NAMES|q");
        assert_eq!(caller.arguments[6].1.text(), "[q]");
    }
    #[test]
    fn usage() {
        assert_eq!(
            super::CommandLineParser::usage(&modern(), true, false).unwrap(),
            POSIX_USAGE
        );
        assert_eq!(
            super::CommandLineParser::usage(&legacy(), false, true).unwrap(),
            LEGACY_USAGE
        );
    }
    const POSIX_USAGE: &str = concat!(
        "USAGE: Small [arguments]\n",
        "\n",
        "Tests <b>both</b> parsers.<br />\n",
        "Version:null\n",
        "\n",
        "\n",
        "Required Arguments:\n",
        "\n",
        "--MANY,-M <String>            Many inputs.  This argument must be specified at least once. Required.  Cannot be used in\n",
        "                              conjunction with argument(s) ONE\n",
        "\n",
        "--ONE <String>                One input.  Required.  Cannot be used in conjunction with argument(s) MANY (M)\n",
        "\n",
        "--WEIGHT,-W <Float>           A weight.  Required. \n",
        "\n",
        "\n",
        "Optional Arguments:\n",
        "\n",
        "--arguments_file <File>       read one or more arguments files and add them to the command line  This argument may be\n",
        "                              specified 0 or more times. Default value: null. \n",
        "\n",
        "--COLOR <Color>               A color.  Default value: null. Possible values: {red, Green} \n",
        "\n",
        "--FLAG,-F <Boolean>           A switch.  Default value: false. Possible values: {true, false} \n",
        "\n",
        "--help,-h <Boolean>           display the help message  Default value: false. Possible values: {true, false} \n",
        "\n",
        "--NAMES <String>              Names.  This argument may be specified 0 or more times. Default value: [yy, x]. \n",
        "\n",
        "--NUM,-N <Integer>            A count.  Default value: 3. \n",
        "\n",
        "--version <Boolean>           display the version number for this tool  Default value: false. Possible values: {true,\n",
        "                              false} \n",
        "\n",
        "\n",
        "Advanced Arguments:\n",
        "\n",
        "--showHidden <Boolean>        display hidden arguments  Default value: false. Possible values: {true, false} \n",
        "\n",
    );
    const LEGACY_USAGE: &str = concat!(
        "USAGE: Small [options]\n",
        "\n",
        "Tests both</b> parsers.\n",
        "\n",
        "Version: null\n",
        "\n",
        "\n",
        "Options:\n",
        "\n",
        "--help\n",
        "-h                            Displays options specific to this tool.\n",
        "\n",
        "--stdhelp\n",
        "-H                            Displays options specific to this tool AND options common to all Picard command line\n",
        "                              tools.\n",
        "\n",
        "--version                     Displays program version.\n",
        "\n",
        "NUM=Integer\n",
        "N=Integer                     A count.  Default value: 3. This option can be set to 'null' to clear the default value. \n",
        "\n",
        "WEIGHT=Float\n",
        "W=Float                       A weight.  Required. \n",
        "\n",
        "COLOR=Color                   A color.  Default value: null. Possible values: {red, Green} \n",
        "\n",
        "FLAG=Boolean\n",
        "F=Boolean                     A switch.  Default value: false. This option can be set to 'null' to clear the default\n",
        "                              value. Possible values: {true, false} \n",
        "\n",
        "ONE=String                    One input.  Required.  Cannot be used in conjuction with option(s) MANY (M)\n",
        "\n",
        "MANY=String\n",
        "M=String                      Many inputs.  Default value: null. This option may be specified 0 or more times.  Cannot\n",
        "                              be used in conjuction with option(s) ONE\n",
        "\n",
        "NAMES=String                  Names.  Default value: [yy, x]. This option can be set to 'null' to clear the default\n",
        "                              value. This option may be specified 0 or more times. This option can be set to 'null' to\n",
        "                              clear the default list. \n",
        "\n",
    );
}
