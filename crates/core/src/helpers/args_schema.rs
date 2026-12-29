//! The arguments of every Picard tool, as Barclay sees them, from `layout/args-definitions.tsv`.
//!
//! `scripts/gen_args_schema.py` generates the file from the annotated fields in the Picard jar.
//! [`caller_arguments`] turns the rows of one tool into the input of Barclay's two parsers. It
//! stands for `new Tool()` followed by the reflection of the parser's constructor.
//!
//! Rows are tab separated. `\n`, `\t`, `\r`, `\p` and `\\` stand for a newline, a tab, a carriage
//! return, `|` and a backslash. `-` is a missing value; where a value may be any text it follows `=`.
//!
//! ```text
//! enum   <n>  <Java class>  <simple name>  enum|clp  <name|toString[|help doc]|...>
//! field  <n>  <declaring class>  <field>  <value class>  <collection>  <initial value>  <flags>
//!        <bounds>  <full name>  <short name>  <mutex>  <deprecation detail>  <doc>
//! tool   <Java class>  <simple name>  <package>  <version>  experimental|beta|-  <summary>  <n,n,...>
//! ```
//!
//! The value class is the class of one value: a class of `java.lang`, `File`, `enum:<n>`, or
//! `class:<Java class>` for a class with its own string constructor. The elements of a collection
//! are separated by `|`. A tool names its fields in the order in which the parsers define them.
//! The flag `late` marks a field without a value when the tool's constructor makes the parser.

use crate::helpers::exceptions;
use crate::picard::{
    cmdline::command_line_program::NativeResult, illumina::parser::read_structure::ReadStructure,
    nio::picard_hts_path::PicardHtsPath,
    sam::markduplicates::estimate_library_complexity::EstimateLibraryComplexity,
};
use ruhtsjdk::htsjdk::samtools::util::Iso8601Date;
use rupicard_barclay::command_line_parsers::{
    Argument, CallerArguments, Collection, CollectionClass, Constructor, EnumClass, EnumConstant,
    Field, FieldClass, PositionalArguments, Text, Value,
};
use rupicard_jdk::java::{lang::throwable::ThrowableRef, util::date};
use std::rc::Rc;

/// The annotated fields of a new tool object with their initial values, as
/// `CommandLineArgumentParser` finds them.
pub fn caller_arguments(tool: &str) -> NativeResult<CallerArguments> {
    arguments(tool, false)
}
/// The same for `LegacyCommandLineArgumentParser`, which Picard makes when the object is complete.
pub fn legacy_caller_arguments(tool: &str) -> NativeResult<CallerArguments> {
    Ok(arguments(tool, true)?.without_special_arguments())
}
fn arguments(tool: &str, complete: bool) -> NativeResult<CallerArguments> {
    let mut schema = Schema::new(crate::ARG_DEFINITIONS);
    schema.complete = complete;
    schema
        .tool(tool)
        .ok_or_else(|| format!("No argument definitions for {tool}").into())
}

/// The rows of the schema. A method returns `None` if there is no such row, or if it is malformed.
#[derive(Default)]
struct Schema {
    enums: Vec<&'static str>,
    fields: Vec<&'static str>,
    tools: Vec<&'static str>,
    /// The parser is made after the constructor of the tool, so that it sees every initial value.
    complete: bool,
}
impl Schema {
    fn new(text: &'static str) -> Self {
        let mut schema = Self::default();
        for line in text.lines() {
            match line.split_once('\t') {
                Some(("enum", row)) => schema.enums.push(row),
                Some(("field", row)) => schema.fields.push(row),
                Some(("tool", row)) => schema.tools.push(row),
                _ => {}
            }
        }
        schema
    }
    /// The cells of a row behind its number, which is its position.
    fn numbered(rows: &[&'static str], number: usize) -> Option<Vec<&'static str>> {
        let (n, row) = rows.get(number)?.split_once('\t')?;
        (n.parse() == Ok(number)).then(|| row.split('\t').collect())
    }
    fn tool(&self, tool: &str) -> Option<CallerArguments> {
        for row in &self.tools {
            let cells: Vec<_> = row.split('\t').collect();
            let [_, simple_name, package, version, feature, summary, numbers] = cells[..] else {
                return None;
            };
            if simple_name != tool {
                continue;
            }
            let mut caller = CallerArguments {
                simple_name: simple_name.into(),
                package_name: package.into(),
                implementation_version: Some(version.into()),
                summary: Some(unescape(summary)),
                experimental: feature == "experimental",
                beta: feature == "beta",
                ..CallerArguments::default()
            };
            for number in numbers.split(',') {
                self.add_field(&mut caller, number.parse().ok()?)?;
            }
            return Some(caller);
        }
        None
    }
    fn add_field(&self, caller: &mut CallerArguments, number: usize) -> Option<()> {
        let cells = Self::numbered(&self.fields, number)?;
        let [
            declaring,
            name,
            class,
            collection,
            initial,
            flags,
            bounds,
            full_name,
            short_name,
            mutex,
            deprecated,
            doc,
        ] = cells[..]
        else {
            return None;
        };
        let class = self.value_class(class)?;
        let value = |text: &str| {
            let text = unescape_text(text);
            class.construct(match text.as_str() {
                // The two defaults which depend on the process.
                "{heap}" => return Some(Value::Integer(default_records_in_ram())),
                "{cwd}/." => return Some(Value::File(format!("{}/.", current_directory()))),
                text => text,
            })
        };
        // A field initialiser of ViewSam makes the parser, before the fields behind it have a value.
        let late = !self.complete && flags.split(',').any(|flag| flag == "late");
        let initial = initial.strip_prefix('=').filter(|_| !late);
        let mut field = if collection == "-" {
            let initial = match initial {
                Some(text) => Some(value(text)?),
                None => None,
            };
            Field::scalar(declaring, name, class.clone(), initial)
        } else {
            let elements = initial.unwrap_or_default().split('|');
            let items = match initial {
                None | Some("") => Vec::new(),
                Some(_) => elements.map(value).collect::<Option<_>>()?,
            };
            let kind = match collection {
                "null" => None,
                "List" => Some(CollectionClass::List),
                "HashSet" => Some(CollectionClass::HashSet),
                "LinkedHashSet" => Some(CollectionClass::LinkedHashSet),
                "TreeSet" => Some(CollectionClass::TreeSet),
                "EnumSet" => Some(CollectionClass::EnumSet),
                _ => return None,
            };
            let elements = kind.map(|kind| Collection::new(kind, items));
            Field::collection(declaring, name, class.clone(), elements)
        };
        field.deprecated = deprecated.strip_prefix('=').map(unescape);
        let doc = unescape(doc.strip_prefix('=')?);
        let optional_name = |name: &'static str| if name == "-" { "" } else { name }.into();
        let mut argument = Argument {
            fullName: optional_name(full_name),
            shortName: optional_name(short_name),
            doc,
            mutex: match mutex {
                "-" => Vec::new(),
                names => names.split(',').map(Text::from).collect(),
            },
            ..Argument::default()
        };
        let mut positional = false;
        for flag in flags
            .split(',')
            .filter(|flag| !matches!(*flag, "-" | "late"))
        {
            *match flag {
                "positional" => &mut positional,
                "primitive" => &mut field.primitive,
                "final" => &mut field.isFinal,
                "hidden" => &mut field.hidden,
                "advanced" => &mut field.advanced,
                "optional" => &mut argument.optional,
                "common" => &mut argument.common,
                "suppressFileExpansion" => &mut argument.suppressFileExpansion,
                "special" => &mut argument.special,
                "sensitive" => &mut argument.sensitive,
                _ => return None,
            } = true;
        }
        for bound in bounds.split(',').filter(|bound| *bound != "-") {
            let (name, limit) = bound.split_once('=')?;
            match name {
                "minElements" => argument.minElements = limit.parse().ok()?,
                "maxElements" => argument.maxElements = limit.parse().ok()?,
                "minValue" => argument.minValue = limit.parse().ok()?,
                "maxValue" => argument.maxValue = limit.parse().ok()?,
                "minRecommendedValue" => argument.minRecommendedValue = limit.parse().ok()?,
                "maxRecommendedValue" => argument.maxRecommendedValue = limit.parse().ok()?,
                _ => return None,
            }
        }
        if positional {
            let annotation = PositionalArguments {
                minElements: argument.minElements,
                maxElements: argument.maxElements,
                doc: argument.doc,
            };
            caller.positional = Some((annotation, field));
        } else {
            caller.arguments.push((argument, field));
        }
        Some(())
    }
    fn value_class(&self, class: &'static str) -> Option<FieldClass> {
        if let Some(number) = class.strip_prefix("enum:") {
            return self.enum_class(number.parse().ok()?);
        }
        if let Some(name) = class.strip_prefix("class:") {
            let simple_name = name.rsplit(['.', '$']).next()?;
            return Some(FieldClass::Other(simple_name.into(), constructor(name)?));
        }
        Some(match class {
            "String" => FieldClass::String,
            "Integer" => FieldClass::Integer,
            "Long" => FieldClass::Long,
            "Float" => FieldClass::Float,
            "Double" => FieldClass::Double,
            "Boolean" => FieldClass::Boolean,
            "File" => FieldClass::File,
            _ => return None,
        })
    }
    fn enum_class(&self, number: usize) -> Option<FieldClass> {
        let cells = Self::numbered(&self.enums, number)?;
        let [_, simple_name, kind, constants] = cells[..] else {
            return None;
        };
        let clp_enum = kind == "clp";
        let cells: Vec<_> = constants.split('|').collect();
        let constants = cells
            .chunks(if clp_enum { 3 } else { 2 })
            .map(|cells| {
                Some(EnumConstant {
                    name: (*cells.first()?).into(),
                    text: unescape(cells.get(1)?),
                    help_doc: cells.get(2).map(|doc| unescape(doc)),
                })
            })
            .collect::<Option<_>>()?;
        Some(FieldClass::Enum(Rc::new(EnumClass {
            simple_name: simple_name.into(),
            clp_enum,
            constants,
        })))
    }
}

/// The string constructors of the classes which Barclay does not know itself.
fn constructor(class: &str) -> Option<Constructor> {
    fn failed(message: String) -> ThrowableRef {
        exceptions::illegal_argument(message).into()
    }
    let constructor: Constructor = match class {
        "htsjdk.io.HtsPath" | "picard.nio.PicardHtsPath" => |text| {
            PicardHtsPath::from_raw(Some(text))?;
            Ok(text.into())
        },
        "htsjdk.samtools.util.Iso8601Date" => |text| {
            Iso8601Date::new(text)
                .map(|date| date.toString())
                .map_err(|e| failed(e.to_string()))
        },
        "picard.illumina.parser.ReadStructure" => |text| {
            ReadStructure::parse(Some(text))
                .and_then(|structure| structure.to_string_java())
                .map_err(|e| failed(e.to_string()))
        },
        "java.util.Date" => |text| match date::parse(text) {
            Some(millis) => Ok(date::millis_to_string(millis)),
            None => Err(ThrowableRef::from(exceptions::without_message(
                "java.lang.IllegalArgumentException",
            ))),
        },
        _ => return None,
    };
    Some(constructor)
}

/// `EstimateLibraryComplexity()` derives this limit from the maximum heap size.
fn default_records_in_ram() -> i32 {
    EstimateLibraryComplexity::new().max_records_in_ram
}
/// The system property `user.dir`.
fn current_directory() -> String {
    std::env::current_dir().map_or_else(|_| String::new(), |path| path.to_string_lossy().into())
}

fn unescape(text: &'static str) -> Text {
    if text.contains('\\') {
        unescape_text(text).into()
    } else {
        text.into()
    }
}
fn unescape_text(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut chars = text.chars();
    while let Some(c) = chars.next() {
        out.push(match c {
            '\\' => match chars.next() {
                Some('n') => '\n',
                Some('t') => '\t',
                Some('r') => '\r',
                Some('p') => '|',
                _ => '\\',
            },
            c => c,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use rupicard_barclay::command_line_parsers::{
        CommandLineArgumentParser, CommandLineParser, LegacyCommandLineArgumentParser,
    };

    #[test]
    fn every_tool_makes_both_parsers() {
        let names: Vec<_> = Schema::new(crate::ARG_DEFINITIONS)
            .tools
            .iter()
            .map(|row| row.split('\t').nth(1).unwrap())
            .collect();
        assert_eq!(names.len(), 121);
        for name in names {
            let caller = || caller_arguments(name).unwrap_or_else(|e| panic!("{e}"));
            let modern = CommandLineArgumentParser::new(caller(), &[], |_, _| {}).unwrap();
            assert!(modern.usage(true, true).unwrap().contains("Version:3.5.0"));
            let caller = legacy_caller_arguments(name).unwrap();
            let legacy = LegacyCommandLineArgumentParser::new(caller, |_, _| {}).unwrap();
            assert!(legacy.usage(true, true).unwrap().contains("Version: 3.5.0"));
        }
        assert!(caller_arguments("NoSuchTool").is_err());
    }
}
