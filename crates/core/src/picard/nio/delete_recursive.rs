//! `picard/nio/DeleteRecursive.java` (owner: S0C) has no Rust form: it is a
//! JVM shutdown hook over `java.nio.file.Path`, reached only from
//! `PicardIOUtils.deleteOnExit`, which no main code of Picard calls.
