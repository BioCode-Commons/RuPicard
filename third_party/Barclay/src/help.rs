//! Native inputs to the Barclay 5 help callbacks used by Picard.
//!
//! A source reader supplies reflection order, source-element traversal order
//! and decoded documentation fragments separately. This module performs the
//! DocWorkUnit defaults and map construction. It does not load classes.

use rupicard_jdk::java::{
    lang::{
        j_str::JStr,
        throwable::{JResult, JavaException},
    },
    util::hash_map::StringValueMap,
};
use std::{cell::RefCell, rc::Rc};

pub trait HelpDoclet {
    fn has_environment(&self) -> bool;
}

/// Java HashMap with String keys, including Java entry iteration order.
pub struct Bindings<V>(StringValueMap<(String, V)>);
impl<V> Default for Bindings<V> {
    fn default() -> Self {
        Self(StringValueMap::default())
    }
}
impl<V> Bindings<V> {
    pub fn put(&mut self, key: &str, value: V) {
        self.0.put(Some(JStr::from(key)), (key.into(), value));
    }
    pub fn entries(&self) -> impl Iterator<Item = (&str, &V)> {
        self.0.values().map(|(k, v)| (k.as_str(), v))
    }
    pub fn get(&self, key: &str) -> Option<&V> {
        self.entries().find_map(|(k, v)| (k == key).then_some(v))
    }
}
pub type StringMap = Bindings<String>;
pub type Rows = Rc<RefCell<Vec<StringMap>>>;
pub enum Property {
    Text(String),
    Rows(Rows),
}

/// Source members in ElementScanner14 traversal order. The name may occur
/// more than once in nested types. Absent documentation gives empty text.
#[derive(Default)]
pub struct Element {
    pub first_sentence: String,
    pub inline_tags: Vec<(String, Vec<String>)>,
    pub declared_fields: Vec<(String, String)>,
}
impl Element {
    pub fn field_comment(&self, name: &str) -> Option<&str> {
        self.declared_fields
            .iter()
            .rev()
            .find_map(|(n, text)| (n == name).then_some(text.as_str()))
    }
}
#[derive(Default)]
pub struct DocumentedFeature {
    pub summary: String,
    pub group_name: String,
    pub group_summary: String,
}
#[derive(Default)]
pub struct CommandLineProperties {
    pub summary: String,
    pub one_line_summary: String,
    pub group_name: String,
    pub group_description: String,
}
#[derive(Default, Clone, Copy, PartialEq, Eq)]
pub enum ClassKind {
    Command,
    Metric,
    #[default]
    Other,
}

/// The caller supplies assignability and annotation metadata for the class.
/// Public fields follow Class.getFields(), including inherited and static ones.
#[derive(Default)]
pub struct Class {
    pub simple_name: String,
    pub kind: ClassKind,
    pub public_fields: Vec<String>,
    pub program: Option<CommandLineProperties>,
    pub beta: bool,
    pub experimental: bool,
    pub deprecated: bool,
}
pub struct DocWorkUnit<'a, H> {
    pub handler: H,
    pub element: &'a Element,
    pub class: &'a Class,
    pub feature: &'a DocumentedFeature,
    pub summary: String,
    pub group_name: String,
    pub group_summary: String,
    pub root: Bindings<Property>,
}
pub fn null_pointer(reason: &str) -> JavaException {
    JavaException {
        class: "java.lang.NullPointerException",
        message: Some(reason.into()),
    }
}
fn invalid(reason: &str) -> JavaException {
    JavaException {
        class: "java.lang.IllegalArgumentException",
        message: Some(reason.into()),
    }
}
impl<'a, H> DocWorkUnit<'a, H> {
    pub fn create(
        handler: H,
        has_environment: bool,
        element: Option<&'a Element>,
        class: Option<&'a Class>,
        feature: Option<&'a DocumentedFeature>,
    ) -> JResult<Self> {
        let feature =
            feature.ok_or_else(|| invalid("DocumentedFeature annotation cannot be null"))?;
        let element = element.ok_or_else(|| invalid("classDoc cannot be null"))?;
        let class = class.ok_or_else(|| invalid("class cannot be null"))?;
        if [class.beta, class.experimental, class.deprecated]
            .into_iter()
            .filter(|v| *v)
            .count()
            > 1
        {
            // The original checks mutually exclusive annotations before it
            // assigns this.clazz, then dereferences that field on failure.
            return Err(null_pointer(
                r#"Cannot invoke "java.lang.Class.getSimpleName()" because "this.clazz" is null"#,
            ));
        }
        let program = class.program.as_ref();
        let first = |x: &String, y: Option<&String>| {
            if x.is_empty() {
                y.cloned().unwrap_or_default()
            } else {
                x.clone()
            }
        };
        let mut summary = first(&feature.summary, program.map(|p| &p.one_line_summary));
        if summary.is_empty() {
            if !has_environment {
                return Err(null_pointer(
                    r#"Cannot invoke "jdk.javadoc.doclet.DocletEnvironment.getDocTrees()" because "docEnv" is null"#,
                ));
            }
            summary.clone_from(&element.first_sentence);
        }
        Ok(Self {
            handler,
            element,
            class,
            feature,
            summary,
            group_name: first(&feature.group_name, program.map(|p| &p.group_name)),
            group_summary: first(
                &feature.group_summary,
                program.map(|p| &p.group_description),
            ),
            root: Bindings::default(),
        })
    }
    pub fn group_map(&self) -> StringMap {
        let mut result = StringMap::default();
        let id = self
            .group_name
            .chars()
            .filter(|c| c.is_ascii_alphanumeric() || *c == '_')
            .collect();
        result.put("id", id);
        result.put("name", self.group_name.clone());
        result.put("summary", self.group_summary.clone());
        result
    }
}
pub fn custom_bindings<'m, 's, H>(
    doclet: Option<&dyn HelpDoclet>,
    unit: Option<&'m mut DocWorkUnit<'s, H>>,
    prefix: &str,
) -> JResult<&'m mut DocWorkUnit<'s, H>> {
    let doclet=doclet.ok_or_else(||null_pointer(r#"Cannot invoke "org.broadinstitute.barclay.help.HelpDoclet.getDocletEnv()" because the return value of "org.broadinstitute.barclay.help.DefaultDocWorkUnitHandler.getDoclet()" is null"#))?;
    let unit=unit.ok_or_else(||null_pointer(r#"Cannot invoke "org.broadinstitute.barclay.help.DocWorkUnit.getDocElement()" because "currentWorkUnit" is null"#))?;
    if !doclet.has_environment() {
        return Err(invalid("doclet env"));
    }
    let mut tags = Bindings::default();
    for (key, fragments) in &unit.element.inline_tags {
        tags.put(key, fragments);
    }
    let selected = format!("{prefix}.");
    for (key, parts) in tags.entries() {
        if let Some(name) = key.strip_prefix(&selected) {
            unit.root.put(name, Property::Text(parts.join(" ")));
        }
    }
    Ok(unit)
}

#[cfg(test)]
mod tests {
    use super::*;
    struct Active;
    impl HelpDoclet for Active {
        fn has_environment(&self) -> bool {
            true
        }
    }
    #[test]
    fn defaults_and_duplicate_tags() {
        let feature = DocumentedFeature::default();
        let class = Class::default();
        let element = Element {
            first_sentence: "Text.".into(),
            inline_tags: vec![
                ("picard.note".into(), vec!["before".into()]),
                ("picard.note".into(), vec!["last".into(), "value".into()]),
                ("else.note".into(), vec!["ignored".into()]),
            ],
            ..Default::default()
        };
        let mut work =
            DocWorkUnit::create((), true, Some(&element), Some(&class), Some(&feature)).unwrap();
        assert_eq!(work.summary, "Text.");
        custom_bindings(Some(&Active), Some(&mut work), "picard").unwrap();
        assert!(matches!(work.root.get("note"),Some(Property::Text(s)) if s=="last value"));
    }
    #[test]
    fn duplicate_names_select_the_last_source_element() {
        let element = Element {
            declared_fields: vec![("a".into(), "first".into()), ("a".into(), "second".into())],
            ..Default::default()
        };
        assert_eq!(element.field_comment("a"), Some("second"));
        assert_eq!(element.field_comment("b"), None);
    }
}
