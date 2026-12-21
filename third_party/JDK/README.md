# Java value semantics in Rust

The modules under `src/java/lang` and `src/java/util` implement the Java 17 behavior used by the Rust ports, including UTF-16 strings, primitive conversion, exceptions, pseudorandom numbers and collections. These modules run without a JVM.

See [the import record](IMPORT.md) and the [HashMap](docs/HashMap-model.md) and [Random](docs/Random-model.md) notes.

## Read-name patterns

The Rust implementation in src/java/util/regex compiles regular expressions on the first custom read-name match. A successful match returns group zero and nullable capture groups. The caller converts the first three captures to Java integers. The default read-name parser uses a separate delimiter scan.

Character classification and simple case mappings use compact tables from public Character API observations on the fixed Java 17 reference runtime. The compiled Rust library requires no JVM.
