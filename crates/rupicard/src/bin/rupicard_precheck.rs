//! Private child. Stdin is a checked regular file, never an argument path.
#![forbid(unsafe_code)]

use rupicard_core::helpers::hts_precheck::{Miss, inspect};
use std::fs::OpenOptions;
use std::os::unix::fs::OpenOptionsExt;
use std::process::ExitCode;

fn check() -> Result<u8, Miss> {
    let request = std::env::args().nth(1).ok_or(Miss::Invalid)?;
    // A separate open description starts at zero and cannot move the
    // launcher's offset. Never retry without Linux O_NOATIME.
    let path = "/proc/self/fd/0";
    if !std::fs::metadata(path).is_ok_and(|m| m.is_file()) {
        return Err(Miss::Invalid);
    }
    let input = OpenOptions::new()
        .read(true)
        .custom_flags(0o1_000_000)
        .open(path)
        .map_err(|_| Miss::Invalid)?;
    inspect(input, &request)
}

fn main() -> ExitCode {
    ExitCode::from(check().unwrap_or_else(|miss| miss as u8))
}
