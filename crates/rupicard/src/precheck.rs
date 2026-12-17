//! Only the final step of preflight can start the child. Keep the actual
//! input descriptors until all answers and file identities have been checked.

use crate::preflight::Check;
use crate::routing::Arg;
use rupicard_core::helpers::hts_precheck::{COORDINATE, HOLDS, QUERYNAME, reason};
use std::fs::{File, Metadata};
use std::io::Read;
use std::os::unix::fs::MetadataExt;
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

const LIMIT: Duration = Duration::from_millis(250);

pub(crate) struct Header {
    name: String,
    file: File,
    before: Metadata,
}

impl Header {
    pub(crate) fn new(name: &str, file: File) -> Result<Self, String> {
        let before = file.metadata().map_err(|e| e.to_string())?;
        Ok(Self {
            name: name.to_owned(),
            file,
            before,
        })
    }

    fn unchanged(&self) -> bool {
        let stamp = |m: &Metadata| {
            (
                m.dev(),
                m.ino(),
                m.len(),
                m.mtime(),
                m.mtime_nsec(),
                m.ctime(),
                m.ctime_nsec(),
            )
        };
        std::fs::metadata(&self.name).is_ok_and(|m| stamp(&m) == stamp(&self.before))
    }

    fn ask(
        &self,
        helper: &Path,
        request: &str,
        end: Instant,
    ) -> Result<(u8, Option<[u8; 64]>), String> {
        let indexed = matches!(request, "indexed-header" | "indexed-bam");
        let error = |e| format!("cannot run header helper: {e}");
        let mut child = Command::new(helper)
            .arg(request)
            .env_clear()
            .stdin(self.file.try_clone().map_err(error)?)
            .stdout(if indexed {
                Stdio::piped()
            } else {
                Stdio::null()
            })
            .stderr(Stdio::null())
            .spawn()
            .map_err(error)?;
        loop {
            match child.try_wait() {
                Ok(Some(status)) if Instant::now() < end => {
                    let code = status
                        .code()
                        .ok_or_else(|| format!("header helper failed ({status})"))?
                        as u8;
                    if indexed && code == HOLDS {
                        let mut digest = [0; 64];
                        let mut pipe = child.stdout.take().ok_or("missing dictionary pipe")?;
                        pipe.read_exact(&mut digest).map_err(error)?;
                        if !digest.iter().all(u8::is_ascii_hexdigit)
                            || pipe.read(&mut [0]).map_err(error)? != 0
                        {
                            return Err("invalid dictionary digest".into());
                        }
                        return Ok((code, Some(digest)));
                    }
                    return Ok((code, None));
                }
                Ok(None) if Instant::now() < end => std::thread::sleep(Duration::from_micros(100)),
                other => {
                    if !matches!(other, Ok(Some(_))) {
                        let _ = child.kill();
                        let _ = child.wait();
                    }
                    return Err(other
                        .err()
                        .map_or_else(|| "header helper timed out".into(), error));
                }
            }
        }
    }
}

pub(crate) fn run(check: Check, tool: &str, args: &[Arg], inputs: &[Header]) -> Result<(), String> {
    let count = args.iter().filter(|a| a.name == "INPUT").count();
    let indexed = check == Check::IndexedBamOutput;
    let replacement = indexed && tool == "ReplaceSamHeader";
    if count + usize::from(replacement) != inputs.len() || count == 0 {
        return Err("missing checked INPUT".into());
    }
    let value = |name: &str| {
        args.iter()
            .find(|a| a.name == name)
            .map(|a| a.value.as_str())
    };
    // MergeSamFiles.doWork uses unsorted on any mismatch unless overridden.
    // With intervals, iteration starts in a HashMap's order. Never admit it.
    // openInputs uses the first header unless an assumption replaces it.
    let mut request = match check {
        Check::Vcf => "vcf",
        Check::IndexedBamOutput if (tool == "GatherBamFiles" || replacement) && count == 1 => {
            "indexed-bam"
        }
        Check::OneLibrary if count == 1 => "one-library",
        Check::MergeOrderSorted if value("INTERVALS").is_none() => {
            let assume = match value("ASSUME_SORTED") {
                None | Some("false") => false,
                Some("true") => true,
                _ => return Err("invalid ASSUME_SORTED".into()),
            };
            match tool {
                "MergeSamFiles" => match value("SORT_ORDER").unwrap_or("coordinate") {
                    "coordinate" | "queryname" if assume => "assumed",
                    order @ ("coordinate" | "queryname") => order,
                    _ => return Err("requires coordinate or queryname SORT_ORDER".into()),
                },
                "MarkDuplicates" => match (assume, value("ASSUME_SORT_ORDER")) {
                    (false, None) => "first",
                    (true, None) | (false, Some("coordinate" | "queryname")) => "assumed",
                    _ => return Err("unsupported sort assumption".into()),
                },
                _ => return Err("unknown merge semantics".into()),
            }
        }
        _ => return Err("unsupported header check".into()),
    };
    // One common deadline regardless of fan-in. Each descriptor must
    // still receive a positive reply and pass the final metadata check.
    let end = Instant::now() + LIMIT;
    let helper = std::env::current_exe()
        .map_err(|e| e.to_string())?
        .with_file_name("rupicard-precheck");
    let mut dictionary = None;
    for input in inputs {
        let operation = if replacement && value("HEADER") == Some(input.name.as_str()) {
            "indexed-header"
        } else if check == Check::Vcf && input.name.ends_with(".vcf.gz") {
            "vcf-bgzf"
        } else {
            request
        };
        let (code, digest) = input.ask(&helper, operation, end)?;
        if let Some(digest) = digest
            && dictionary.get_or_insert(digest) != &digest
        {
            return Err("incompatible sequence dictionaries for indexed block copy".into());
        }
        match (request, code) {
            ("first", COORDINATE) => request = "coordinate",
            ("first", QUERYNAME) => request = "queryname",
            (_, HOLDS) if request != "first" => (),
            (_, code) => return Err(format!("INPUT={} {}", input.name, reason(code))),
        }
    }
    if !inputs.iter().all(Header::unchanged) {
        return Err("INPUT changed during header check".into());
    }
    Ok(())
}
