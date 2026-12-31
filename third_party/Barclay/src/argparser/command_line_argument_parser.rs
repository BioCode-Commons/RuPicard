//! Modern named argument handling from Barclay 5.0.0. Callers supply the
//! definitions that the JVM parser obtains from fields and plugin descriptors.
//! Defaults, type construction, ranges and plugin resolution remain with the caller.
#![allow(non_snake_case)]

pub use super::command_line_exception::CommandLineException;
use super::strict_boolean_converter::StrictBooleanConverter;
use super::tagged_argument_parser::{ParsedArgument, TaggedArgumentParser, option_name};
use std::borrow::Cow;
use std::collections::{HashMap, HashSet};
use std::fs;

type Error = CommandLineException;

#[derive(Clone, Copy, Debug)]
pub struct ArgumentSpec<'a> {
    pub name: &'a str,
    pub short: &'a str,
    pub flag: bool,
    pub collection: bool,
    pub required: bool,
    pub taggable: bool,
    pub suppress_file_expansion: bool,
}

impl<'a> ArgumentSpec<'a> {
    pub const fn new(name: &'a str, short: &'a str, flag: bool, collection: bool) -> Self {
        Self {
            name,
            short,
            flag,
            collection,
            required: false,
            taggable: false,
            suppress_file_expansion: false,
        }
    }

    pub const fn required(mut self) -> Self {
        self.required = true;
        self
    }

    pub const fn taggable(mut self) -> Self {
        self.taggable = true;
        self
    }

    pub const fn suppress_file_expansion(mut self) -> Self {
        self.suppress_file_expansion = true;
        self
    }

    // Missing operands are reported by jopt-simple, before Barclay validates
    // repeated values. It sorts single UTF-16 units first, then each group
    // by Java String order. Equal aliases are retained (verbosity/verbosity).
    fn missing_operand_name(&self) -> String {
        if self.short.is_empty() {
            return self.name.into();
        }
        let mut names = [self.short, self.name];
        let long = |s: &str| s.encode_utf16().count() != 1;
        names.sort_unstable_by(|a, b| {
            long(a)
                .cmp(&long(b))
                .then_with(|| a.encode_utf16().cmp(b.encode_utf16()))
        });
        names.join("/")
    }

    fn display(&self) -> String {
        if self.short.is_empty() {
            self.name.into()
        } else {
            format!("{}/{}", self.short, self.name)
        }
    }
}

const SPECIAL: [ArgumentSpec<'static>; 4] = [
    ArgumentSpec::new("help", "h", true, false),
    ArgumentSpec::new("version", "", true, false),
    ArgumentSpec::new("arguments_file", "", false, true),
    ArgumentSpec::new("showHidden", "showHidden", true, false),
];

#[derive(Debug, Default)]
struct Values {
    values: Vec<String>,
    tags: Vec<Option<String>>,
}

// Preserve the exact tagged surrogate and the start of its untagged value
// in one allocation. A tag may contain colons and a path may be a URI.
#[derive(Debug)]
struct SuppliedOperand {
    raw: Box<str>,
    value_start: usize,
}

#[derive(Debug, Default)]
pub struct ParsedArguments<'a> {
    fields: HashMap<&'a str, Values>,
    names: Vec<&'a str>,
    occurrences: Vec<(&'a str, Option<SuppliedOperand>)>,
    cleared: Vec<(&'a str, Values)>,
    pub warnings: Vec<String>,
}

impl<'a> ParsedArguments<'a> {
    /// Access by full name. Absence and an explicitly cleared collection differ.
    pub fn has(&self, name: &str) -> bool {
        self.fields.contains_key(name)
    }
    pub fn get(&self, name: &str) -> Option<&str> {
        self.values(name).first().map(String::as_str)
    }
    pub fn values(&self, name: &str) -> &[String] {
        self.fields.get(name).map_or(&[], |v| v.values.as_slice())
    }
    pub fn tags(&self, name: &str) -> &[Option<String>] {
        self.fields.get(name).map_or(&[], |v| v.tags.as_slice())
    }
    /// Expanded values and parallel tags discarded by each untagged `null`,
    /// in order, including empty groups for initial or consecutive clears.
    /// This lets a caller construct typed values before applying each clear.
    /// The surviving group is available through `values` and `tags` as usual.
    pub fn clearedGroups<'s>(
        &'s self,
        name: &'s str,
    ) -> impl Iterator<Item = (&'s [String], &'s [Option<String>])> + 's {
        self.cleared.iter().filter_map(move |(key, group)| {
            (*key == name).then_some((group.values.as_slice(), group.tags.as_slice()))
        })
    }
    pub fn names(&self) -> impl Iterator<Item = &'a str> + '_ {
        self.names.iter().copied()
    }
    /// Full names and supplied operands after argument-file expansion, before
    /// Boolean conversion and collection expansion. Bare flags have no operand.
    pub fn occurrences(&self) -> impl Iterator<Item = (&'a str, Option<&str>)> + '_ {
        self.occurrences
            .iter()
            .map(|(name, value)| (*name, value.as_ref().map(|v| &v.raw[v.value_start..])))
    }

    /// NamedArgumentDefinition keeps the entire original value list when
    /// expanding a collection. Its display includes tag surrogates with the
    /// spelling of the supplied alias, even for a later cleared group.
    pub fn originalCommandLineValues<'s>(
        &'s self,
        name: &'s str,
    ) -> impl Iterator<Item = &'s str> + 's {
        self.occurrences.iter().filter_map(move |(key, value)| {
            if *key == name {
                value.as_ref().map(|v| v.raw.as_ref())
            } else {
                None
            }
        })
    }
}

pub struct CommandLineArgumentParser<'a> {
    specs: &'a [ArgumentSpec<'a>],
    aliases: HashMap<&'a str, ArgumentSpec<'a>>,
}

impl<'a> CommandLineArgumentParser<'a> {
    pub fn new(specs: &'a [ArgumentSpec<'a>]) -> Self {
        let mut aliases = HashMap::new();
        for spec in SPECIAL.iter().chain(specs) {
            aliases.insert(spec.name, *spec);
            if !spec.short.is_empty() {
                aliases.insert(spec.short, *spec);
            }
        }
        Self { specs, aliases }
    }

    /// Scan the supplied tokens through the same tag and option parsers used
    /// before Barclay checks its special flags. This does not open argument
    /// files, expand collections, or validate required fields. Use the result
    /// only for dispatch. Normal execution still requires `parseArguments`.
    pub fn parseOptionSet(&self, args: &[String]) -> Result<ParsedArguments<'a>, Error> {
        let mut tags = TaggedArgumentParser::default();
        let curated = tags.preprocessTaggedOptions(args)?;
        let (parsed, _) = self.parseOptions(&curated, &tags)?;
        Ok(parsed)
    }

    pub fn parseArguments(&self, args: &[String]) -> Result<ParsedArguments<'a>, Error> {
        self.parse_arguments(args, |parsed| {
            Ok(parsed.get("help") == Some("true") || parsed.get("version") == Some("true"))
        }, |_| Ok(()))
    }

    /// Resolve plugins once, after propagation (including argument files and
    /// required collection clears) and before checking for missing arguments.
    pub fn parseArgumentsWithPlugins(
        &self,
        args: &[String],
        validate: impl FnOnce(&ParsedArguments<'a>) -> Result<(), String>,
    ) -> Result<ParsedArguments<'a>, Error> {
        self.parse_arguments(args, |parsed| {
            // Barclay looks up help first. Only a help request reads
            // showHidden, and it returns without looking up version.
            let enabled = |name: &str| -> Result<bool, Error> {
                if parsed.values(name).len() > 1 {
                    let option = self.aliases[name].missing_operand_name();
                    return Err(Error {
                        class_name: "joptsimple.MultipleArgumentsForOptionException",
                        message: format!("Found multiple arguments for option {option}, but you asked for only one"),
                    });
                }
                Ok(parsed.get(name) == Some("true"))
            };
            if enabled("help")? {
                enabled("showHidden")?;
                return Ok(true);
            }
            enabled("version")
        }, validate)
    }

    fn parse_arguments(
        &self,
        args: &[String],
        special: impl Fn(&ParsedArguments<'a>) -> Result<bool, Error>,
        validate: impl FnOnce(&ParsedArguments<'a>) -> Result<(), String>,
    ) -> Result<ParsedArguments<'a>, Error> {
        let mut raw = Cow::Borrowed(args);
        let mut tags = TaggedArgumentParser::default();
        let mut loaded = HashSet::new();
        loop {
            let curated = tags.preprocessTaggedOptions(&raw)?;
            let (mut parsed, positional) = self.parseOptions(&curated, &tags)?;
            if special(&parsed)? {
                return Ok(parsed);
            }
            let mut prefix = Vec::new();
            for path in parsed.values("arguments_file") {
                if loaded.insert(path.clone()) {
                    prefix.extend(loadArgumentsFile(path)?);
                }
            }
            if !prefix.is_empty() {
                tags.resetTagSurrogates();
                prefix.extend(raw.into_owned());
                raw = Cow::Owned(prefix);
                continue;
            }
            self.propagateParsedValues(&mut parsed)?;
            if !positional.is_empty() {
                // The original Collectors.joining arguments use "{" as delimiter.
                let joined = positional.join("{");
                return Err(Error::illegal(format!(
                    "Positional arguments were provided ',{joined}}}' but no positional argument is defined for this tool."
                )));
            }
            validate(&parsed).map_err(Error::new)?;
            for spec in self.specs {
                if spec.required
                    && (!parsed.has(spec.name)
                        || (spec.collection && parsed.values(spec.name).is_empty()))
                {
                    return Err(Error::missing(spec.name));
                }
            }
            return Ok(parsed);
        }
    }

    fn parseOptions<'s>(
        &self,
        args: &'s [String],
        tags: &TaggedArgumentParser,
    ) -> Result<(ParsedArguments<'a>, Vec<&'s str>), Error> {
        let mut result = ParsedArguments::default();
        let mut positional = Vec::new();
        let mut rest = args.iter().map(String::as_str).peekable();
        while let Some(token) = rest.next() {
            if token == "--" {
                positional.extend(rest);
                break;
            }
            let Some(alias) = option_name(token) else {
                positional.push(token);
                continue;
            };
            let spec = self.aliases.get(alias).ok_or_else(|| {
                let bad = if token.starts_with("--") {
                    alias
                } else {
                    token
                };
                Error::new(format!("{bad} is not a recognized option"))
            })?;
            let name = spec.name;
            let (original, value) = if spec.flag {
                match rest.peek().and_then(|s| StrictBooleanConverter::convert(s)) {
                    Some(value) => (rest.next(), Some(value)),
                    None => (None, None),
                }
            } else {
                let operand = rest.next().ok_or_else(|| {
                    Error::new(format!(
                        "Option {} requires an argument",
                        spec.missing_operand_name()
                    ))
                })?;
                (Some(operand), Some(operand))
            };
            let field = result.fields.entry(name).or_insert_with(|| {
                result.names.push(name);
                Values::default()
            });
            let tagged = value.and_then(|v| tags.getTaggedOptionForSurrogate(v));
            let operand = match (value, tagged) {
                (Some(surrogate), Some((_, raw))) => Some(SuppliedOperand {
                    raw: surrogate.into(),
                    value_start: surrogate.len() - raw.len(),
                }),
                _ => original.map(|raw| SuppliedOperand {
                    raw: raw.into(),
                    value_start: 0,
                }),
            };
            result.occurrences.push((name, operand));
            if let Some(value) = value {
                field
                    .values
                    .push(tagged.map_or(value, |(_, v)| v).to_owned());
                field.tags.push(tagged.map(|(tag, _)| tag.to_owned()));
            }
        }
        for &name in &result.names {
            let spec = self.aliases[name];
            let field = result.fields.get_mut(name).expect("registered argument");
            if spec.flag && field.values.is_empty() {
                field.values.push("true".into());
                field.tags.push(None);
            }
        }
        Ok((result, positional))
    }

    fn propagateParsedValues(&self, result: &mut ParsedArguments<'a>) -> Result<(), Error> {
        for &name in &result.names {
            let spec = self.aliases[name];
            let field = result.fields.get_mut(name).expect("registered argument");
            if !spec.collection && field.values.len() > 1 {
                return Err(Error::illegal(format!(
                    "Argument '{}' cannot be specified more than once.",
                    spec.display()
                )));
            }
            for tag in field.tags.iter().flatten() {
                if !spec.taggable {
                    return Err(Error::new(format!(
                        "The argument: \"{}/{}\" does not accept tags: \"{tag}\"",
                        spec.short, name
                    )));
                }
                ParsedArgument::of(name, tag)?;
            }
            if spec.collection && field.values.iter().any(|v| v == "null" || is_expansion(v)) {
                expandCollection(spec, field, &mut result.warnings, &mut result.cleared)?;
            }
        }
        Ok(())
    }
}

fn is_expansion(value: &str) -> bool {
    value.ends_with(".list") || value.ends_with(".args")
}

/// Java Character.isWhitespace excludes non-breaking spaces and includes U+001C..1F.
pub fn is_whitespace(c: char) -> bool {
    matches!(c, '\u{0009}'..='\u{000d}' | '\u{001c}'..='\u{0020}' | '\u{1680}'
        | '\u{2000}'..='\u{2006}' | '\u{2008}'..='\u{200a}' | '\u{2028}' | '\u{2029}'
        | '\u{205f}' | '\u{3000}')
}

fn loadArgumentsFile(path: &str) -> Result<Vec<String>, Error> {
    let data = fs::read(path)
        .map_err(|_| Error::new(format!("I/O error loading arguments file:{path}")))?;
    let text = String::from_utf8_lossy(&data);
    Ok(text
        .split(['\r', '\n'])
        .filter(|line| !line.starts_with('#') && !line.trim_matches(|c| c <= ' ').is_empty())
        .flat_map(|line| line.split(is_whitespace))
        .filter(|part| !part.is_empty())
        .map(String::from)
        .collect())
}

fn expandCollection<'a>(
    spec: ArgumentSpec<'a>,
    field: &mut Values,
    warnings: &mut Vec<String>,
    cleared: &mut Vec<(&'a str, Values)>,
) -> Result<(), Error> {
    let previous = std::mem::take(field);
    for (index, (value, tag)) in previous.values.into_iter().zip(previous.tags).enumerate() {
        if value == "null" && tag.is_none() {
            if index != 0 {
                warnings.push(format!(
                    "A \"null\" value was detected for an option after values for that option were already set. Clobbering previously set values for this option: {}.", spec.display()
                ));
            }
            if spec.required {
                return Err(Error::new(format!(
                    "Non \"null\" value must be provided for '{}'",
                    spec.display()
                )));
            }
            // Move the already expanded group. Ordinary collections never
            // allocate this history and no list file has to be opened again.
            cleared.push((spec.name, std::mem::take(field)));
        } else if !spec.suppress_file_expansion && is_expansion(&value) {
            let data = fs::read(&value)
                .map_err(|_| Error::new(format!("I/O error loading list file:{value}")))?;
            let text = String::from_utf8_lossy(&data);
            let mut warned = false;
            for line in text
                .split(['\r', '\n'])
                .map(|line| line.trim_matches(|c| c <= ' '))
            {
                if line.is_empty() || line.starts_with('#') {
                    continue;
                }
                if !warned && line.starts_with('@') {
                    warnings.push(format!(
                        "WARNING: the file {value} has a file extension that causes it to be expanded by the argument parser into multiple argument values , but contains lines with leading '@' characters that may indicate this was unintentional ([{line}])."
                    ));
                    warned = true;
                }
                field.values.push(line.to_owned());
                field.tags.push(tag.clone());
            }
        } else {
            field.values.push(value);
            field.tags.push(tag);
        }
    }
    Ok(())
}
