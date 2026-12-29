# Streaming gzip for BFQ

This pure Rust encoder shares no process state with Java or the native compression backend used for alignment files. It exposes `gzip::GzipWriter` with compression levels 0 through 9. Call `finish()` to emit the final block and checksum. Dropping an unfinished writer retains only bytes already sent to its output. Picard exposes this difference after late failures while processing paired reads.

The match finder, Huffman encoder, gzip header and CRC implementation live in this package. The compression follows the algorithm and the tables of zlib 1.3.1 in an altered version, written in Rust. The notice of zlib is in [LICENSE](LICENSE). The BFQ writer owns record formatting, pairing and file creation.
