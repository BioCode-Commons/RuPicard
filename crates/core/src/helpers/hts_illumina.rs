//! Single-lane Illumina inputs. Only complete, checked per-tile runs are
//! eligible. Read one tile at a time, with one column per requested cycle.
use std::{fs, io::Read, path::Path};

use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};

use super::hts_fastq;
use crate::picard::cmdline::command_line_program::Clp;

pub(crate) const EXTRACT: &str = "picard.illumina.ExtractBarcodesProgram";

pub(crate) fn integer<T: Transport>(
    clp: &mut Clp<'_, T>,
    class: &str,
    name: &str,
) -> Result<usize, Fault> {
    hts_fastq::number(clp, class, name)?
        .and_then(|n| usize::try_from(n).ok())
        .ok_or_else(|| Fault::Internal(format!("missing or negative {name}")))
}

pub(crate) fn text(s: &str) -> Value {
    Value::Str(JavaString::of(s))
}

pub(crate) fn info<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    line: &str,
) -> Result<(), Fault> {
    runtime::log(ch, class, runtime::Level::Info, None, &[text(line)])
}

pub(crate) fn read<T: Transport>(ch: &mut Channel<T>, path: &Path) -> Result<Vec<u8>, Fault> {
    let mut input = IOUtil::openFileForReading(path).map_err(|_| {
        bytes::failed_io_util_open(ch, &JavaString::of(&path.to_string_lossy()), false)
    })?;
    let mut data = Vec::new();
    input
        .read_to_end(&mut data)
        .map_err(|e| Fault::Internal(format!("{}: {e}", path.display())))?;
    Ok(data)
}

pub(crate) struct Lane {
    pub path: std::path::PathBuf,
    pub tiles: Vec<u32>,
}

impl Lane {
    pub fn new(base: &str) -> Result<Self, Fault> {
        let path = Path::new(base).join("L001");
        let mut tiles = Vec::new();
        for entry in fs::read_dir(&path).map_err(|e| Fault::Internal(e.to_string()))? {
            let entry = entry.map_err(|e| Fault::Internal(e.to_string()))?;
            let name = entry.file_name();
            if let Some(n) = name
                .to_str()
                .and_then(|s| s.strip_prefix("s_1_"))
                .and_then(|s| s.strip_suffix(".filter"))
                .and_then(|s| s.parse().ok())
            {
                tiles.push(n);
            }
        }
        tiles.sort_unstable();
        if tiles.is_empty() {
            return Err(Fault::Internal("empty preflighted lane".into()));
        }
        Ok(Self { path, tiles })
    }

    pub fn filter<T: Transport>(&self, ch: &mut Channel<T>, tile: u32) -> Result<Vec<u8>, Fault> {
        let mut data = read(ch, &self.path.join(format!("s_1_{tile}.filter")))?;
        if data.len() < 12
            || data[..8] != [0, 0, 0, 0, 3, 0, 0, 0]
            || data[8..12] != ((data.len() - 12) as u32).to_le_bytes()
            || data[12..].iter().any(|&n| n > 1)
        {
            return Err(Fault::Internal("filter changed after preflight".into()));
        }
        Ok(data.split_off(12))
    }

    pub fn cycles<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        tile: u32,
        cycles: std::ops::RangeInclusive<usize>,
        count: usize,
    ) -> Result<Calls, Fault> {
        let mut columns = Vec::new();
        for cycle in cycles {
            let mut p = self.path.join(format!("C{cycle}.1/s_1_{tile}.bcl"));
            if !p.exists() {
                p.set_extension("bcl.gz");
            }
            let data = read(ch, &p)?;
            if data.len() != 4 + count || data[..4] != (count as u32).to_le_bytes() {
                return Err(Fault::Internal("BCL changed after preflight".into()));
            }
            columns.push(data);
        }
        Ok(Calls(columns))
    }
}

pub(crate) struct Calls(Vec<Vec<u8>>);

impl Calls {
    // BaseBclReader and BclQualityEvaluationStrategy. The zero byte has
    // its own no-call quality, independent of the quality bits.
    pub fn cluster(&self, index: usize) -> (Vec<u8>, Vec<u8>) {
        self.0
            .iter()
            .map(|column| {
                let b = column[4 + index];
                if b == 0 {
                    (b'N', 2)
                } else {
                    (b"ACGT"[(b & 3) as usize], (b >> 2).max(1))
                }
            })
            .unzip()
    }
}

impl Lane {
    /// ClocsFileReader. Stored offsets are already in tenths of a pixel.
    /// Convert bin coordinates to the QSEQ grid in these same units.
    pub fn positions<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        tile: u32,
    ) -> Result<Vec<(u32, u32)>, Fault> {
        let file = self
            .path
            .parent()
            .and_then(Path::parent)
            .ok_or_else(|| Fault::Internal("missing Intensities".into()))?
            .join("L001")
            .join(format!("s_1_{tile}.clocs"));
        let data = read(ch, &file)?;
        let bad = || Fault::Internal("CLOCS changed after preflight".into());
        let mut rest = data.get(5..).ok_or_else(bad)?;
        let bins = u32::from_le_bytes(data[1..5].try_into().map_err(|_| bad())?);
        let mut result = Vec::new();
        for bin in 0..bins {
            let (&n, bytes) = rest.split_first().ok_or_else(bad)?;
            let (pairs, next) = bytes.split_at_checked(usize::from(n) * 2).ok_or_else(bad)?;
            for pair in pairs.as_chunks::<2>().0 {
                result.push((
                    1000 + 250 * (bin % 82) + u32::from(pair[0]),
                    1000 + 250 * (bin / 82) + u32::from(pair[1]),
                ));
            }
            rest = next;
        }
        Ok(result)
    }
}

/// Picard BclParser.runEamssForReadInPlace, independently on each read.
/// A tie selects the leftmost maximum. Extend over a sufficiently long
/// run of G, with the limited intervening exceptions allowed by skipBy.
pub(crate) fn eamss(bases: &[u8], qualities: &mut [u8]) {
    let mut score = 0;
    let mut peak = 0;
    let mut start = 0;
    for (i, q) in qualities.iter().enumerate().rev() {
        score += match q {
            30.. => -2,
            0..15 => 1,
            _ => 0,
        };
        if score >= peak {
            peak = score;
            start = i;
        }
    }
    if peak < 1 {
        return;
    }
    let mut run = 0usize;
    let mut exceptions = 0;
    while run <= start {
        let i = start - run;
        if bases[i] == b'G' {
            run += 1;
        } else if let Some(skip) = (1..=i)
            .take_while(|&n| exceptions + n <= ((run + n) / 10).max(1))
            .find(|&n| bases[i - n] == b'G')
        {
            run += skip;
            exceptions += skip;
        } else {
            break;
        }
    }
    if run >= 10 {
        start = start + 1 - run;
    }
    qualities[start..].fill(2);
}
