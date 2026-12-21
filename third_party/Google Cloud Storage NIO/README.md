# Google Cloud Storage NIO path metadata

This local Rust package implements the path construction used by Picard reference arguments with the Google Cloud Storage NIO provider in the Picard 3.5.0 reference. It checks bucket names and unsupported URI components, retaining the bucket separately from the decoded object path. Repeated separators and dot components in object keys are significant.

The package uses only the Rust standard library. Callers supply a parsed URI and its decoded path. No credential discovery, network clients, remote reads or writes are included. The scope is path metadata for the command-line getters. URI parsing belongs to the pinned RuHTSJDK dependency.

The implementation and tests were written for RuPicard. Upstream Google Cloud Storage NIO is distributed under the Apache License 2.0. No Google client binaries are required for this package.
