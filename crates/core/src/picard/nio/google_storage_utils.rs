//! `picard/nio/GoogleStorageUtils.java` (owner: S0C) has no Rust form: its
//! whole body sets options of Google's NIO library, which runs in the JVM.
//! `PathProvider`'s initializer calls it there, at the stock position (see
//! [`super::path_provider`]).
