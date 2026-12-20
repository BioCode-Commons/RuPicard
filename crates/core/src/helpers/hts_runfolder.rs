//! File formats shared by the launcher and the single-lane Illumina readers.
//! A closed inventory is important: Picard's preferred data format can
//! change when a second file with a different suffix appears.
use ruhtsjdk::htsjdk::samtools::util::GzipCodec;
use std::collections::{BTreeMap, BTreeSet};

pub type Files = BTreeMap<String, Vec<u8>>;

/// One small gzip member. Do not allocate from an unchecked ISIZE.
pub fn gunzip(raw: &[u8], limit: usize) -> Result<Vec<u8>, String> {
    if raw.len() < 18
        || !matches!(raw[3], 0 | 8)
        || raw[3..].windows(3).any(|w| w == [31, 139, 8])
        || u32::from_le_bytes(raw[raw.len() - 4..].try_into().unwrap()) as usize > limit
    {
        return Err("unsupported run gzip member".into());
    }
    let mut codec = GzipCodec::new();
    codec.setCheckCrcs(true);
    codec
        .decompress(raw)
        .map_err(|_| "damaged run gzip member".into())
}

pub fn sheet(data: &[u8]) -> Result<(), String> {
    let mut lines = std::str::from_utf8(data)
        .map_err(|_| "non-UTF8 barcode sheet")?
        .lines();
    if lines.next() != Some("barcode_sequence_1\tbarcode_name\tlibrary_name") {
        return Err("unsupported barcode header".into());
    }
    let mut seen = BTreeSet::new();
    let label = |s: &str| {
        !s.is_empty() && s.len() <= 64 && s.bytes().all(|x| x.is_ascii_alphanumeric() || x == b'_')
    };
    for line in lines {
        let mut parts = line.split('\t');
        let (Some(b), Some(n), Some(l), None) =
            (parts.next(), parts.next(), parts.next(), parts.next())
        else {
            return Err("invalid barcode row".into());
        };
        if b.len() != 8
            || !b.bytes().all(|x| b"ACGT".contains(&x))
            || !seen.insert(b)
            || !label(n)
            || !label(l)
            || seen.len() > 96
        {
            return Err("unsupported barcode row".into());
        }
    }
    if seen.is_empty() {
        return Err("empty barcode sheet".into());
    }
    Ok(())
}

fn assignments(data: &[u8], n: usize, width: usize) -> bool {
    let Ok(text) = std::str::from_utf8(data) else {
        return false;
    };
    text.lines().count() == n
        && text.lines().all(|line| {
            let parts: Vec<_> = line.split('\t').collect();
            let [read, flag, label, d, second] = parts.as_slice() else {
                return false;
            };
            read.len() == width
                && read.bytes().all(|b| b"ACGTN.".contains(&b))
                && match *flag {
                    "Y" => label.len() == width && label.bytes().all(|b| b"ACGT.".contains(&b)),
                    "N" => {
                        label.is_empty()
                            || label.len() == width && label.bytes().all(|b| b"acgt".contains(&b))
                    }
                    _ => false,
                }
                && d.parse::<u8>().is_ok()
                && second.parse::<u8>().is_ok()
        })
}

// ClocsFileReader iterates one count byte and its pairs per bin.
fn clocs(data: &[u8], count: usize, unique: bool) -> bool {
    if data.len() < 5 || data[0] != 1 {
        return false;
    }
    let bins = u32::from_le_bytes(data[1..5].try_into().unwrap());
    let mut rest = &data[5..];
    let mut seen = BTreeSet::new();
    let mut n = 0;
    for bin in 0..bins {
        let Some((&length, bytes)) = rest.split_first() else {
            return false;
        };
        let Some((pairs, next)) = bytes.split_at_checked(usize::from(length) * 2) else {
            return false;
        };
        for &[x, y] in pairs.as_chunks::<2>().0 {
            if x > 250
                || y > 250
                || (unique
                    && !seen.insert((
                        250 * (bin % 82) + u32::from(x),
                        250 * (bin / 82) + u32::from(y),
                    )))
            {
                return false;
            }
            n += 1;
        }
        rest = next;
    }
    rest.is_empty() && n == count
}

fn locs(data: &[u8], count: usize) -> bool {
    data.len() == 12 + count * 8
        && data[..8] == [1, 0, 0, 0, 0, 0, 128, 63]
        && data[8..12] == (count as u32).to_le_bytes()
        && data[12..]
            .as_chunks::<4>()
            .0
            .iter()
            .all(|v| (-10.0..=10000000.0).contains(&f32::from_le_bytes(*v)))
}

/// Validate a rectangular PerTilePerCycleFileUtil layout, including unused
/// cycles, before opening any writer. Lane 2 may coexist but is never selected.
pub fn basecalls(
    mut files: Files,
    tool: &str,
    structure: Option<&str>,
    indexed: bool,
    first: Option<&str>,
    max_ram: usize,
) -> Result<Vec<u32>, String> {
    let cycles = match structure {
        Some("25T8B25T" | "25S8M25T" | "25S8S25T" | "25T8M25T") => 58,
        Some("25T8B8B25T") => 66,
        Some("125T125T") => 250,
        None if tool == "CollectHiSeqXPfFailMetrics" => {
            if files.keys().any(|k| k.starts_with("BaseCalls/L001/C66.1/")) {
                66
            } else {
                58
            }
        }
        _ => return Err("unsupported read structure".into()),
    };
    let converting = matches!(tool, "IlluminaBasecallsToFastq" | "IlluminaBasecallsToSam");
    let shared = files.remove("s.locs");
    if shared.is_some()
        && !matches!(
            tool,
            "ExtractIlluminaBarcodes" | "CollectHiSeqXPfFailMetrics"
        )
    {
        return Err("unsupported shared positions".into());
    }
    let mut tiles = Vec::new();
    let mut total = 0;
    let mut suffix = None;
    for lane in [1, 2] {
        let prefix = format!("BaseCalls/L00{lane}/");
        let stem = format!("s_{lane}_");
        let numbers: Vec<_> = files
            .keys()
            .filter_map(|k| {
                k.strip_prefix(&prefix)?
                    .strip_prefix(&stem)?
                    .strip_suffix(".filter")?
                    .parse::<u32>()
                    .ok()
            })
            .collect();
        if numbers.len() > 32 || lane == 1 && numbers.is_empty() {
            return Err("unsupported tile set".into());
        }
        for tile in numbers {
            if !(1000..=9999).contains(&tile) {
                return Err("unsupported tile number".into());
            }
            let name = format!("{stem}{tile}");
            let filter = files
                .remove(&format!("{prefix}{name}.filter"))
                .ok_or("missing filter")?;
            let n = filter.len().saturating_sub(12);
            if n == 0
                || n > 4096
                || filter[..8] != [0, 0, 0, 0, 3, 0, 0, 0]
                || filter[8..12] != (n as u32).to_le_bytes()
                || filter[12..].iter().any(|&x| x > 1)
            {
                return Err("bad filter header or count".into());
            }
            if lane == 1 {
                total += n;
                // SortingCollection is per tile. Stay below progress, spill
                // and adapter pruning thresholds even when every read passes.
                if total > 16384 || converting && (total > 500 || n > max_ram) {
                    return Err("unsupported cluster count".into());
                }
                tiles.push(tile);
            }
            let valid = if let Some(data) = &shared {
                locs(data, n)
            } else {
                let data = files
                    .remove(&format!("L00{lane}/{name}.clocs"))
                    .ok_or("missing positions")?;
                clocs(&data, n, converting)
            };
            if !valid {
                return Err("bad positions or count".into());
            }
            let assigned = files.remove(&format!("BaseCalls/{name}_barcode.txt.gz"));
            if let Some(data) = assigned {
                if !assignments(&data, n, if cycles == 66 { 16 } else { 8 }) {
                    return Err("invalid barcode assignments".into());
                }
            } else if indexed && lane == 1 {
                return Err("missing barcode assignments".into());
            }
            for cycle in 1..=cycles {
                let path = format!("{prefix}C{cycle}.1/{name}.bcl");
                let gz = !files.contains_key(&path);
                let data = files
                    .remove(&if gz { format!("{path}.gz") } else { path })
                    .ok_or("missing cycle file")?;
                if suffix.replace(gz).is_some_and(|old| old != gz) {
                    return Err("mixed cycle formats".into());
                }
                if data.len() != 4 + n || data[..4] != (n as u32).to_le_bytes() {
                    return Err("bad cycle count".into());
                }
                if data[4..]
                    .iter()
                    .any(|&b| b != 0 && !(2..=41).contains(&(b >> 2)))
                {
                    return Err("unsupported BCL quality".into());
                }
            }
        }
    }
    // Legacy barcodeData.<lane> is not read unless named explicitly.
    files.remove("BaseCalls/barcodeData.1");
    if !files.is_empty() {
        return Err("unrecognised run file".into());
    }
    if first.is_some_and(|s| !tiles.iter().any(|t| t.to_string() == s)) {
        return Err("missing first tile".into());
    }
    Ok(tiles)
}

/// RunInfo.xml version 4. Accept only literal, ordered, entity-free Read
/// elements in this grammar. Leave all other XML to Picard's DOM parser.
pub fn templates(raw: &[u8]) -> Result<Vec<usize>, String> {
    let bad = "unsupported RunInfo.xml";
    if raw.len() > 16384 || !raw.is_ascii() {
        return Err(bad.into());
    }
    let lines: Vec<_> = std::str::from_utf8(raw)
        .map_err(|_| bad)?
        .lines()
        .map(str::trim)
        .collect();
    let [
        r#"<?xml version="1.0"?>"#,
        r#"<RunInfo xmlns:xsd="http://www.w3.org/2001/XMLSchema" xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance" Version="4">"#,
        run,
        rest @ ..,
        "</Reads>",
        "</Run>",
        "</RunInfo>",
    ] = lines.as_slice()
    else {
        return Err(bad.into());
    };
    let plain = |s: &str| {
        !s.is_empty()
            && s.bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
    };
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    if *run != "<Run>"
        && !run
            .strip_prefix("<Run Id=\"")
            .and_then(|s| s.strip_suffix("\">"))
            .and_then(|s| s.split_once("\" Number=\""))
            .is_some_and(|(id, n)| plain(id) && digits(n))
    {
        return Err(bad.into());
    }
    let reads = match rest {
        ["<Reads>", reads @ ..] => reads,
        [flow, instrument, date, "<Reads>", reads @ ..]
            if [
                (flow, "Flowcell"),
                (instrument, "Instrument"),
                (date, "Date"),
            ]
            .iter()
            .all(|(s, tag)| {
                s.strip_prefix(&format!("<{tag}>"))
                    .and_then(|v| v.strip_suffix(&format!("</{tag}>")))
                    .is_some_and(plain)
            }) =>
        {
            reads
        }
        _ => return Err(bad.into()),
    };
    let mut templates = Vec::new();
    if reads.len() > 4 {
        return Err(bad.into());
    }
    for (i, line) in reads.iter().enumerate() {
        let Some((n, kind)) = line
            .strip_prefix(&format!("<Read Number=\"{}\" NumCycles=\"", i + 1))
            .and_then(|v| v.strip_suffix("\" />"))
            .and_then(|v| v.split_once("\" IsIndexedRead=\""))
        else {
            return Err(bad.into());
        };
        if !digits(n) || !matches!(n.parse::<usize>(), Ok(1..=500)) {
            return Err(bad.into());
        }
        match kind {
            "N" => templates.push(i),
            "Y" => (),
            _ => return Err(bad.into()),
        }
    }
    if !(1..=2).contains(&templates.len()) {
        return Err(bad.into());
    }
    Ok(templates)
}

#[derive(Clone, Copy)]
pub struct TileRecord {
    pub lane: u16,
    pub tile: u16,
    pub code: u16,
    pub value: f32,
}

/// TileMetricsOutReader version TWO has a two-byte header followed by
/// unsigned short lane, tile and code and one little-endian float.
pub fn records(raw: &[u8]) -> Result<Vec<TileRecord>, String> {
    let bad = "invalid InterOp v2 tile metrics";
    let body = raw.strip_prefix(&[2, 10]).ok_or(bad)?;
    let (rows, tail) = body.as_chunks::<10>();
    if rows.is_empty() || rows.len() > 16384 || !tail.is_empty() {
        return Err(bad.into());
    }
    rows.iter()
        .map(|r| {
            let lane = u16::from_le_bytes([r[0], r[1]]);
            let tile = u16::from_le_bytes([r[2], r[3]]);
            let code = u16::from_le_bytes([r[4], r[5]]);
            let value = f32::from_le_bytes([r[6], r[7], r[8], r[9]]);
            if !(1..=8).contains(&lane) || tile == 0 || !value.is_finite() {
                return Err(bad.into());
            }
            Ok(TileRecord {
                lane,
                tile,
                code,
                value,
            })
        })
        .collect()
}

pub const INTEROP: &str = "InterOp/TileMetricsOut.bin";

pub fn lane_files(mut files: Files) -> Result<(), String> {
    templates(&files.remove("RunInfo.xml").ok_or("missing RunInfo.xml")?)?;
    let mut codes = BTreeMap::new();
    for r in records(&files.remove(INTEROP).ok_or("missing tile metrics")?)? {
        let seen = codes.entry((r.lane, r.tile)).or_insert(0u8);
        *seen |= match r.code {
            100 => 1,
            102 => 2,
            _ => 0,
        };
    }
    if codes.len() > 1024 || codes.values().any(|&v| v != 3) {
        return Err("missing cluster or density code or too many tiles".into());
    }
    if files.keys().any(|n| {
        n.contains('/')
            || !n.ends_with(".illumina_lane_metrics") && !n.ends_with(".illumina_phasing_metrics")
    }) {
        return Err("unexpected lane metrics file".into());
    }
    Ok(())
}

pub fn expected(raw: &[u8]) -> Result<Vec<u32>, String> {
    let tiles = records(raw)?
        .into_iter()
        .filter(|r| r.lane == 1)
        .map(|r| u32::from(r.tile))
        .collect::<BTreeSet<_>>();
    if tiles.is_empty() {
        return Err("no expected tiles for lane 1".into());
    }
    Ok(tiles.into_iter().collect())
}
