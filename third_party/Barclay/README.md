# Barclay help callbacks

This local Rust crate implements the parts of Barclay 5.0.0 used by the Picard help extensions. Its only dependency is the workspace JDK port.

The input is a typed source model. An element supplies Javadoc first-sentence text, unknown inline tag names and content fragments, and field comments in source-element traversal order. Class information supplies the public reflection field sequence, including static and inherited members, assignability, feature flags and resolved command line annotations. The metadata producer handles command group construction and supplies its name and description.

The crate applies work-unit validation, summary and group fallback, group identifiers and custom-tag filtering. It preserves map iteration order through the workspace StringValueMap implementation. It accepts repeated names in both source order and reflection order. A matching field uses the last source element encountered. Missing comments yield empty strings. A field absent from source is skipped.

Source parsing, loading JVM classes, invoking arbitrary program group constructors and rendering FreeMarker templates are outside this interface. Its unit tests can be run with `cargo test --offline --locked -p rupicard-barclay` after workspace registration.
