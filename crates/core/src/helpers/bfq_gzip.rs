//! BFQ uses an explicit finish so a failed pair retains its partial output.
pub(crate) use rupicard_zlib::gzip::GzipWriter as BfqGzip;
