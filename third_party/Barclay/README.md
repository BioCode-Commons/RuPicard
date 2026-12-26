# Barclay argument parsing and help callbacks

This local Rust crate implements a subset of Barclay 5.0.0. Its only dependency is the workspace JDK port. See [LICENSE.txt](LICENSE.txt) for the upstream terms.

## Named arguments

The `argparser` module parses modern named options, including tagged values and strict booleans. Callers supply `ArgumentSpec` definitions in place of Java reflection. They remain responsible for defaults, value construction, range checks and plugin selection.

## Help callbacks

The input is a typed source model. An element supplies Javadoc first-sentence text, unknown inline tag names and content fragments, and field comments in source-element traversal order. Class information supplies the public reflection field sequence, including static and inherited members, assignability, feature flags and resolved command line annotations. The metadata producer handles command group construction and supplies its name and description.

The crate applies work-unit validation, summary and group fallback, group identifiers and custom-tag filtering. It preserves map iteration order through the workspace StringValueMap implementation. It accepts repeated names in both source order and reflection order. A matching field uses the last source element encountered. Missing comments yield empty strings. A field absent from source is skipped.

Source parsing, loading JVM classes, invoking arbitrary program group constructors and rendering FreeMarker templates are outside this interface. Its unit tests can be run with `cargo test --offline --locked -p rupicard-barclay` after workspace registration.
