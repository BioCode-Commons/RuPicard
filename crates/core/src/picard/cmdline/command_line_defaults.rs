//! Picard command-line properties. Values are scoped to one invocation.
use super::command_line_program::NativeResult;
use std::{collections::BTreeMap, path::PathBuf};
#[derive(Debug, Default)]
pub struct CommandLineDefaults(BTreeMap<String, String>);
#[allow(non_snake_case)]
impl CommandLineDefaults {
    pub fn from_arguments(args: &[String]) -> (Self, &[String]) {
        let mut settings = Self::default();
        let mut rest = args;
        while let Some(property) = rest
            .first()
            .and_then(|a| a.strip_prefix("-Dpicard.cmdline."))
        {
            let (key, value) = property.split_once('=').unwrap_or((property, ""));
            settings.0.insert(key.to_owned(), value.to_owned());
            rest = &rest[1..];
        }
        (settings, rest)
    }
    pub fn getStringProperty<'a>(&'a self, name: &str, default: &'a str) -> &'a str {
        self.0.get(name).map_or(default, String::as_str)
    }
    pub fn getBooleanProperty(&self, name: &str, default: bool) -> bool {
        self.getStringProperty(name, if default { "true" } else { "false" })
            .eq_ignore_ascii_case("true")
    }
    pub fn getIntProperty(&self, name: &str, default: i32) -> NativeResult<i32> {
        Ok(self.getStringProperty(name, &default.to_string()).parse()?)
    }
    pub fn getFileProperty(&self, name: &str, default: &str) -> PathBuf {
        self.getStringProperty(name, default).into()
    }
    pub fn color_status(&self) -> bool {
        self.getBooleanProperty("color_status", true)
    }
}
#[test]
fn properties_are_scoped_to_one_command() {
    let args = [
        "-Dpicard.cmdline.color_status=False",
        "-Dpicard.cmdline.n=+8",
        "-Dpicard.cmdline.p=two words",
        "ViewSam",
        "-I",
        "x",
    ]
    .map(String::from);
    let (props, tail) = CommandLineDefaults::from_arguments(&args);
    assert_eq!(tail, ["ViewSam", "-I", "x"]);
    assert!(CommandLineDefaults::default().color_status());
    assert!(!props.color_status());
    assert_eq!(props.getIntProperty("n", -1).unwrap(), 8);
    assert_eq!(props.getFileProperty("p", "."), PathBuf::from("two words"));
}
