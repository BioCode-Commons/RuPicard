//! The number of threads of a run.
//!
//! RuHTSJDK's pool uses at most 8 of the allowed CPUs by default. An explicit
//! thread option can raise this budget. `RUPICARD_THREADS` takes precedence.
//! Commands still receive Picard's values, including for the number of VCF accumulators.
use ruhtsjdk::htsjdk::samtools::util::parallelism;
use rupicard_barclay::command_line_parsers::{CommandLineParser, Value};

/// Reads `RUPICARD_THREADS`. The command line calls this before it opens a file.
pub fn start() -> Result<(), String> {
    let value = std::env::var_os("RUPICARD_THREADS").unwrap_or_default();
    if let Some(threads) = limit(&value.to_string_lossy())? {
        parallelism::request(threads);
    }
    Ok(())
}

/// The value of `RUPICARD_THREADS`. An empty one counts as not set.
fn limit(text: &str) -> Result<Option<usize>, String> {
    if text.is_empty() {
        return Ok(None);
    }
    match parse(text) {
        None => Err(format!(
            "Invalid number of threads: RUPICARD_THREADS={text}"
        )),
        threads => Ok(threads),
    }
}

/// After parsing, before opening any input. The first request wins, so a limit
/// from `start` stays in force. RuHTSJDK clamps requests to the allowed CPUs.
pub fn request_from_options(parser: &dyn CommandLineParser) {
    for name in ["THREAD_COUNT", "NUM_PROCESSORS", "NUM_THREADS"] {
        let Some(Value::Integer(n)) = parser.getExplicitField(name).and_then(|field| field.get())
        else {
            continue;
        };
        // An explicit NUM_PROCESSORS=0 means all processors. An omitted
        // option with the same default leaves the pool at its usual limit.
        let count = if name == "NUM_PROCESSORS" && *n <= 0 {
            parallelism::java_processors().saturating_sub(n.unsigned_abs() as usize)
        } else {
            (*n).max(0) as usize
        };
        if count > parallelism::DEFAULT_LIMIT {
            parallelism::request(count);
        }
    }
}

/// A decimal number above 0. The integer parser would also accept a sign.
fn parse(text: &str) -> Option<usize> {
    let digits = text.bytes().all(|b| b.is_ascii_digit());
    text.parse().ok().filter(|&n| digits && n > 0)
}

#[cfg(test)]
mod tests {
    use super::{limit, parse};

    #[test]
    fn only_positive_decimal_numbers_are_accepted() {
        for (text, threads) in [("1", 1), ("8", 8), ("016", 16), ("1000", 1000)] {
            assert_eq!(parse(text), Some(threads));
            assert_eq!(limit(text), Ok(Some(threads)));
        }
        assert_eq!(limit(""), Ok(None));
        assert!(limit("0").is_err());
        for text in ["", "0", "-1", "+4", " 4", "4.0", "0x4", "four"] {
            assert_eq!(parse(text), None, "{text:?}");
        }
    }
}
