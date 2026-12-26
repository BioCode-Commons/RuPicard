//! Barclay 5.0.0 TaggedArgumentParser. Option preprocessing and field assignment
//! are separate passes so argument files and short-circuit flags work in order.
#![allow(non_snake_case)]

use super::command_line_exception::CommandLineException as Error;
use std::borrow::Cow;
use std::collections::HashMap;

const USAGE: &str =
    "Tagged arguments must be of the form argument_name or argument_name:logical_name(,key=value)*";

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ParsedArgument {
    pub name: String,
    /// LinkedHashMap iteration order is the user-supplied order.
    pub attributes: Vec<(String, String)>,
}

impl ParsedArgument {
    pub fn of(long_arg_name: &str, raw: &str) -> Result<Self, Error> {
        let mut tokens = raw.split(',');
        let name = tokens.next().unwrap_or_default();
        if name.contains('=') {
            return Err(Error::illegal(format!(
                "Missing tag name for argument: {raw}"
            )));
        }
        if name.is_empty() || tokens.clone().any(str::is_empty) {
            return Err(Error::bad_value(format!(
                "Argument {long_arg_name} has a bad value: {raw}. Empty tag or attribute encountered. {USAGE}"
            )));
        }
        let mut attributes = Vec::new();
        for token in tokens {
            let (key, value) = token
                .split_once('=')
                .filter(|(k, v)| !k.is_empty() && !v.is_empty() && !v.contains('='))
                .ok_or_else(|| {
                    Error::bad_value(format!("Argument  has a bad value: {raw}. {USAGE}"))
                })?;
            if attributes.iter().any(|(k, _): &(String, String)| k == key) {
                return Err(Error::bad_value(format!(
                    "Argument  has a bad value: {raw}. Duplicate key {key}\n{USAGE}"
                )));
            }
            attributes.push((key.to_owned(), value.to_owned()));
        }
        Ok(Self {
            name: name.to_owned(),
            attributes,
        })
    }

    pub fn getDisplayString(&self, long_arg_name: &str) -> String {
        let mut display = format!("{long_arg_name}:{}", self.name);
        for (key, value) in &self.attributes {
            display.push(',');
            display.push_str(key);
            display.push('=');
            display.push_str(value);
        }
        display
    }
}

#[derive(Default)]
pub struct TaggedArgumentParser {
    surrogates: HashMap<String, (String, String)>,
}

pub(crate) fn option_name(token: &str) -> Option<&str> {
    token
        .strip_prefix("--")
        .or_else(|| token.strip_prefix('-').filter(|name| !name.is_empty()))
}

impl TaggedArgumentParser {
    pub fn resetTagSurrogates(&mut self) {
        self.surrogates.clear();
    }

    pub fn getTaggedOptionForSurrogate(&self, key: &str) -> Option<(&str, &str)> {
        self.surrogates
            .get(key)
            .map(|(tag, value)| (tag.as_str(), value.as_str()))
    }

    pub fn preprocessTaggedOptions<'a>(
        &mut self,
        args: &'a [String],
    ) -> Result<Cow<'a, [String]>, Error> {
        let mut result = Cow::Borrowed(args);
        let mut iter = args.iter().enumerate();
        while let Some((index, token)) = iter.next() {
            let Some(option) = option_name(token) else {
                continue;
            };
            let (name, tag) = match option.split_once(':') {
                Some((name, tag)) => (name, Some(tag)),
                None => (option, None),
            };
            if name.contains('=') {
                return Err(Error::new(format!(
                    "Can't parse option name containing an embedded '=' ({name})"
                )));
            }
            let Some(tag) = tag else { continue };
            let missing = || {
                Error::new(format!(
                    "No argument value found for tagged argument: {option}"
                ))
            };
            let (next, value) = iter.next().ok_or_else(missing)?;
            if name.is_empty() {
                return Err(Error::new(format!(
                    "Zero length argument name found in tagged argument: {option}"
                )));
            }
            if tag.is_empty() {
                return Err(Error::new(format!(
                    "Zero length tag name found in tagged argument: {option}"
                )));
            }
            if option_name(value).is_some() {
                return Err(missing());
            }
            let key = format!("{option}:{value}");
            if self
                .surrogates
                .insert(key.clone(), (tag.to_owned(), value.clone()))
                .is_some()
            {
                return Err(Error::illegal(format!(
                    "The argument value: \"{option} {value}\" was duplicated on the command line"
                )));
            }
            let replaced = result.to_mut();
            replaced[index].truncate(token.len() - tag.len() - 1);
            replaced[next] = key;
        }
        Ok(result)
    }
}
