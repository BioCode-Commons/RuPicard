//! `java.util.regex.Pattern`. The engine is `java_behavior::regex`; this type hands its answers out as
//! the strings and exceptions of this crate.
use crate::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use java_behavior::regex::{self, Failure};

/// A compiled expression, which threads can share.
#[derive(Debug, Clone)]
pub struct Pattern(regex::Pattern);

impl Pattern {
    /// `Pattern.compile(expression)`.
    pub fn compile(expression: &str) -> JResult<Self> {
        regex::Pattern::compile(expression)
            .map(Self)
            .map_err(thrown)
    }

    /// `matches()` of a matcher for `text`, followed by `group(0)`, `group(1)` and so on. A group
    /// without a value is `None`, as `group` returns null for it.
    pub fn matches(&self, text: &str) -> JResult<Option<Vec<Option<JStr>>>> {
        let groups = self.0.matches(text).map_err(thrown)?;
        Ok(groups.map(|all| all.into_iter().map(|one| one.map(JStr::from)).collect()))
    }

    /// `replaceAll(replacement)`, where `$1` and `${name}` insert a group.
    pub fn replace_all(&self, text: &str, replacement: &str) -> JResult<String> {
        self.0.replace_all(text, replacement).map_err(thrown)
    }

    /// `replaceAll(Matcher.quoteReplacement(replacement))`.
    pub fn replace_all_literal(&self, text: &str, replacement: &str) -> JResult<String> {
        self.0
            .replace_all_literal(text, replacement)
            .map_err(thrown)
    }
}

/// A failure without a class is a limit of the engine, not an answer of Java. It has to end the
/// command, so it gets a class that no caller expects from an expression.
fn thrown(failure: Failure) -> JavaException {
    if failure.class.is_empty() {
        let reason = format!(
            "This regular expression is beyond the limits of the native engine: {}",
            failure.message
        );
        return JavaException::new("java.lang.UnsupportedOperationException", reason);
    }
    JavaException::new(failure.class, failure.message)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_answers_of_the_engine_arrive_as_java_values() {
        let flowcell = Pattern::compile(r"(\w+):(?:x(\d))?(\d*)").unwrap();
        let groups = flowcell.matches("Ä1:07").unwrap();
        assert!(groups.is_none(), "\\w has no letters outside ASCII");
        let groups = flowcell.matches("A1:07").unwrap().unwrap();
        let expected = [Some("A1:07"), Some("A1"), None, Some("07")];
        assert_eq!(groups, expected.map(|group| group.map(JStr::from)));

        let swap = Pattern::compile("(?<left>[a-z]+)=([0-9]+)").unwrap();
        let swapped = swap.replace_all("a=1;b=22", "$2=${left}").unwrap();
        assert_eq!(swapped, "1=a;22=b");
        let quoted = swap.replace_all_literal("a=1;b=22", "$2").unwrap();
        assert_eq!(quoted, "$2;$2");
    }

    #[test]
    fn a_failure_keeps_its_class_and_a_limit_gets_one() {
        let unclosed = Pattern::compile("(a").unwrap_err();
        assert_eq!(unclosed.class, "java.util.regex.PatternSyntaxException");
        assert_eq!(
            unclosed.message,
            Some("Unclosed group near index 2\n(a".into())
        );

        let deep = "(".repeat(1000) + &")".repeat(1000);
        let refused = Pattern::compile(&deep).unwrap_err();
        assert_eq!(refused.class, "java.lang.UnsupportedOperationException");
        let reason = refused.message.unwrap().to_string();
        assert!(reason.starts_with("This regular expression is beyond the limits"));
    }
}
