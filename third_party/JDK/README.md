# Java value semantics in Rust

The modules under `src/java/lang` and `src/java/util` implement the Java 17 behavior used by the Rust ports, including UTF-16 strings, primitive conversion, exceptions, pseudorandom numbers and collections. These modules run without a JVM.

See [the import record](IMPORT.md) and the notes on [Random](docs/Random-model.md). The iteration order of hash maps and sets, trees, logarithms and regular expressions come from the package [java-behavior](https://github.com/BioCode-Commons/RuHTSJDK/tree/main/java-behavior), which this crate re-exports or wraps.

## Regular expressions

`src/java/util/regex/pattern.rs` offers the methods of `java.util.regex.Pattern` and `Matcher` that the commands call: compile, match a whole text with its groups, and replace all matches. Syntax, groups and messages are those of Java 17. Their rules and what was compared are in the [document of the module](https://github.com/BioCode-Commons/RuHTSJDK/blob/main/java-behavior/docs/regex.md). The parser of read names compiles its expression at the first name; the default READ_NAME_REGEX doesn't use one.
