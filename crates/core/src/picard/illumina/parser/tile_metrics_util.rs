//! Port of `picard/illumina/parser/TileMetricsUtil.java` (owner: T33A).
#![allow(non_snake_case)]
use ruhtsjdk::htsjdk::samtools::util::IOUtil;
use rupicard_jdk::java::{
    lang::throwable::{JResult, JavaException, JdkUnsupported},
    util::hash_map::{ComparableHashMap, HashMap},
};
use std::path::{Path, PathBuf};

pub const INTEROP_SUBDIRECTORY_NAME: &str = "InterOp";
pub const TILE_METRICS_OUT_FILE_NAME: &str = "TileMetricsOut.bin";

#[derive(Debug)]
pub enum MetricFailure {
    Java(JavaException),
    Unsupported(JdkUnsupported),
}
impl From<JavaException> for MetricFailure {
    fn from(e: JavaException) -> Self {
        Self::Java(e)
    }
}
impl From<JdkUnsupported> for MetricFailure {
    fn from(e: JdkUnsupported) -> Self {
        Self::Unsupported(e)
    }
}

fn exception(class: &'static str, text: impl Into<String>) -> JavaException {
    JavaException {
        class,
        message: Some(text.into().into()),
    }
}

// File normalizes consecutive separators but leaves dot components intact.
fn file_path(original: &Path) -> PathBuf {
    let mut s = String::new();
    for c in original.to_string_lossy().chars() {
        if c != '/' || !s.ends_with('/') {
            s.push(c);
        }
    }
    if s.len() > 1 && s.ends_with('/') {
        s.pop();
    }
    s.into()
}

pub fn findTileMetricsFiles(run: Option<&Path>, numCycles: i32) -> JResult<Vec<PathBuf>> {
    let path = run.ok_or_else(|| {
        exception(
            "java.lang.NullPointerException",
            r#"Cannot invoke "java.io.File.toPath()" because "illuminaRunDirectory" is null"#,
        )
    })?;
    let inter_op = file_path(path).join(INTEROP_SUBDIRECTORY_NAME);
    let mut paths = vec![inter_op.join(TILE_METRICS_OUT_FILE_NAME)];
    for n in (1..=numCycles).rev() {
        paths.push(
            inter_op
                .join(format!("C{n}.1"))
                .join(TILE_METRICS_OUT_FILE_NAME),
        );
    }
    paths.retain(|p| p.exists());
    if paths.is_empty() {
        return Err(exception(
            "java.lang.IllegalStateException",
            format!(
                "No {INTEROP_SUBDIRECTORY_NAME} file found in {} or any of its cycle directories.\"",
                inter_op.display()
            ),
        ));
    }
    Ok(paths)
}

fn cycle_digits(name: &str) -> Option<&str> {
    let digits = name.strip_prefix('C')?.strip_suffix(".1")?;
    (!digits.is_empty() && digits.bytes().all(|c| c.is_ascii_digit())).then_some(digits)
}

fn phasing_name(name: &str) -> bool {
    // The dot in Picard's Java pattern is unescaped. It matches one
    // Unicode character except a Java regex line terminator.
    let Some(rest) = name
        .strip_prefix("EmpiricalPhasingMetricsOut")
        .and_then(|s| s.strip_suffix("bin"))
    else {
        return false;
    };
    let mut chars = rest.chars();
    !matches!(
        chars.next(),
        None | Some('\n' | '\r' | '\u{85}' | '\u{2028}' | '\u{2029}')
    ) && chars.next().is_none()
}

pub fn renderPhasingMetricsFilesFromBasecallingDirectory(
    run: Option<&Path>,
) -> Result<HashMap<i32, PathBuf>, MetricFailure> {
    let inter_op = match run {
        None => PathBuf::from(INTEROP_SUBDIRECTORY_NAME),
        Some(p) if p.as_os_str().is_empty() => Path::new("/").join(INTEROP_SUBDIRECTORY_NAME),
        Some(p) => file_path(p).join(INTEROP_SUBDIRECTORY_NAME),
    };
    let cycles = IOUtil::getFilesMatchingRegexp(inter_op, |s| cycle_digits(s).is_some()).ok_or(
        JavaException {
            class: "java.lang.NullPointerException",
            message: None,
        },
    )?;
    // Sparse cycle numbers can share a bucket even when the table is small.
    // Build the Java Integer bins before exposing the finished file lookup.
    let mut result = ComparableHashMap::new();
    for dir in cycles {
        let files = IOUtil::getFilesMatchingRegexp(&dir, phasing_name).ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                r#"Cannot read the array length because "filesMatchingRegexp" is null"#,
            )
        })?;
        if let Some(first) = files.into_iter().next() {
            let name = dir.file_name().unwrap_or_default().to_string_lossy();
            let digits = cycle_digits(&name).ok_or_else(|| {
                exception(
                    "picard.PicardException",
                    format!("Invalid cycle directory name {name}"),
                )
            })?;
            let cycle = digits.parse::<i32>().map_err(|_| {
                exception(
                    "java.lang.NumberFormatException",
                    format!("For input string: \"{digits}\""),
                )
            })?;
            result.put(cycle, first);
        }
    }
    Ok(result.into_lookup_map())
}

use super::readers::tile_metrics_out_reader::IlluminaTileMetrics;

pub fn renderMetricLocationKey(metric: Option<&IlluminaTileMetrics>) -> JResult<String> {
    let m=metric.ok_or_else(||exception(
        "java.lang.NullPointerException",
        r#"Cannot invoke "picard.illumina.parser.readers.TileMetricsOutReader$IlluminaTileMetrics.getLaneNumber()" because "metric" is null"#,
    ))?;
    Ok(format!("{}:{}", m.getLaneNumber(), m.getTileNumber()))
}
/// Port of TileMetricsUtil.computeLinearFit(Float[], Float[], int).
#[allow(non_snake_case)]
pub fn computeLinearFit(
    xValues: Option<&[Option<f32>]>,
    yValues: Option<&[Option<f32>]>,
    sampleCount: i32,
) -> rupicard_jdk::java::lang::throwable::JResult<[f32; 2]> {
    use rupicard_jdk::java::lang::throwable::JavaException;

    fn null(message: &str) -> JavaException {
        JavaException {
            class: "java.lang.NullPointerException",
            message: Some(message.into()),
        }
    }

    // Math.ulp(float) uses one unit in the last place at the input's
    // exponent, including subnormal results and the largest finite input.
    fn ulp(value: f32) -> f32 {
        let exponent = (value.to_bits() >> 23) & 0xff;
        match exponent {
            0xff => value.abs(),
            0 => f32::from_bits(1),
            1..=23 => f32::from_bits(1 << (exponent - 1)),
            _ => f32::from_bits((exponent - 23) << 23),
        }
    }

    let xValues =
        xValues.ok_or_else(|| null(r#"Cannot read the array length because "xValues" is null"#))?;
    let mut sampleCount = sampleCount;
    if sampleCount == 0 || sampleCount > xValues.len() as i32 {
        sampleCount = xValues.len() as i32;
    }
    let bad_length = || JavaException {
        class: "picard.PicardException",
        message: Some("Can not compute linear fit.".into()),
    };
    if xValues.len() <= 1 {
        return Err(bad_length());
    }
    let yValues =
        yValues.ok_or_else(|| null(r#"Cannot read the array length because "yValues" is null"#))?;
    if xValues.len() != yValues.len() {
        return Err(bad_length());
    }

    let mut sumX = 0.0_f32;
    let mut sumY = 0.0_f32;
    let mut sumXX = 0.0_f32;
    let mut sumXY = 0.0_f32;
    let mut slope = 0.0_f32;
    let mut offset = 0.0_f32;
    // A negative count skips the loop. Unbox x before y and keep every
    // multiplication and addition separate, in Java binary32 order.
    for i in 0..sampleCount {
        let i = i as usize;
        let x = xValues[i].ok_or_else(|| {
            null(r#"Cannot invoke "java.lang.Float.floatValue()" because "xValues[i]" is null"#)
        })?;
        sumX += x;
        let y = yValues[i].ok_or_else(|| {
            null(r#"Cannot invoke "java.lang.Float.floatValue()" because "yValues[i]" is null"#)
        })?;
        sumY += y;
        sumXY += x * y;
        sumXX += x * x;
    }

    let denominator = sampleCount as f32 * sumXX - sumX * sumX;
    if denominator > ulp(denominator) {
        slope = (sampleCount as f32 * sumXY - sumX * sumY) / denominator;
        offset = (sumY * sumXX - sumX * sumXY) / denominator;
    }
    Ok([slope, offset])
}

use super::{
    illumina_metrics_code::IlluminaMetricsCode as Code,
    read_structure::ReadStructure,
    read_type::ReadType,
    readers::{
        empirical_phasing_metrics_out_reader::EmpiricalPhasingMetricsOutReader,
        tile_metrics_out_reader::{IlluminaLaneTileCode, TileMetricsOutReader},
    },
    tile::Tile,
    tile_phasing_value::TilePhasingValue,
    tile_template_read::TileTemplateRead,
};
use ruhtsjdk::htsjdk::samtools::{ValidationStringency, util::CollectionUtil};
use rupicard_jdk::java::{lang::object::JavaHash, util::insertion_map::InsertionMap};

type ResultOf<T> = Result<T, MetricFailure>;
type LastMetrics = InsertionMap<IlluminaLaneTileCode, IlluminaTileMetrics>;
type LocationGroups<'a> = InsertionMap<String, Vec<&'a IlluminaTileMetrics>>;
type CodeGroups<'a> = InsertionMap<i32, Vec<&'a IlluminaTileMetrics>>;
type Phasing = Vec<Option<TilePhasingValue>>;
type PhasingByLane = InsertionMap<i32, InsertionMap<i32, Phasing>>;

fn null(message: &str) -> JavaException {
    exception("java.lang.NullPointerException", message)
}

impl JavaHash for IlluminaLaneTileCode {
    fn java_hash(&self) -> i32 {
        self.hashCode()
    }
}

fn sole<'a>(records: &[&'a IlluminaTileMetrics]) -> JResult<&'a IlluminaTileMetrics> {
    if let [record] = records {
        return Ok(record);
    }
    // Unlike identity-based Object strings, these names use the record's
    // own hashCode, which includes the canonical Java float string.
    let names = records.iter().map(|r| {
        format!(
            "picard.illumina.parser.readers.TileMetricsOutReader$IlluminaTileMetrics@{:x}",
            r.hashCode() as u32
        )
    });
    let error = CollectionUtil::getSoleElement(names).expect_err("record count was checked");
    Err(exception("java.lang.IllegalArgumentException", error))
}

fn determineLastValueForLaneTileMetricsCode(
    reader: &mut TileMetricsOutReader,
) -> JResult<LastMetrics> {
    let mut last = InsertionMap::new();
    while reader.hasNext() {
        let record = reader.next()?;
        last.put(*record.getLaneTileCode(), record);
    }
    Ok(last)
}

fn partitionTileMetricsByLocation(metrics: &LastMetrics) -> ResultOf<LocationGroups<'_>> {
    let mut result = InsertionMap::new();
    // Java breaks full-hash ties for these non-comparable keys by JVM
    // identity in tree bins. Use insertion IDs for that tie only. Public
    // tile order can vary across Java calls for such collisions.
    for (_, record) in metrics.ordered_by_insertion_identity()? {
        result
            .get_or_insert_with(renderMetricLocationKey(Some(record))?, Vec::new)
            .push(record);
    }
    Ok(result)
}

fn partitionTileMetricsByCode<'a>(metrics: &[&'a IlluminaTileMetrics]) -> CodeGroups<'a> {
    let mut result = InsertionMap::new();
    for &record in metrics {
        result
            .get_or_insert_with(record.getMetricCode(), Vec::new)
            .push(record);
    }
    result
}

fn getTilePhasingValuesByCode(
    groups: &CodeGroups<'_>,
    structure: Option<&ReadStructure>,
    validation: Option<ValidationStringency>,
) -> JResult<Phasing> {
    let structure = structure.ok_or_else(|| {
        null(r#"Cannot read field "descriptors" because "readStructure" is null"#)
    })?;
    let mut values = Vec::new();
    for (index, descriptor) in structure.descriptors().iter().enumerate() {
        let descriptor=descriptor.as_ref().ok_or_else(||null(r#"Cannot read field "type" because the return value of "java.util.List.get(int)" is null"#))?;
        if descriptor.read_type != Some(ReadType::Template) {
            continue;
        }
        let template = if values.is_empty() {
            TileTemplateRead::FIRST
        } else {
            TileTemplateRead::SECOND
        };
        let phasing = Code::get_phasing_code(index as i32, Some(Code::PHASING_BASE))?;
        let pre = Code::get_phasing_code(index as i32, Some(Code::PREPHASING_BASE))?;
        let (phasing_value, pre_value) = match (groups.get(&phasing), groups.get(&pre)) {
            (Some(p), Some(q)) => (sole(p)?.getMetricValue(), sole(q)?.getMetricValue()),
            (missing_p, missing_q) => {
                let message = format!(
                    "Don't have both phasing and prephasing values for {} read cycle {}.  Phasing code was {phasing} and prephasing code was {pre}.",
                    template.name(),
                    index + 1
                );
                if missing_p.is_some()
                    || missing_q.is_some()
                    || validation == Some(ValidationStringency::STRICT)
                {
                    return Err(exception("picard.PicardException", message));
                }
                if validation == Some(ValidationStringency::LENIENT) {
                    eprintln!("WARNING\tTileMetricsUtil\t{message}");
                }
                (0.0, 0.0)
            }
        };
        values.push(Some(TilePhasingValue::new(
            Some(template),
            phasing_value,
            pre_value,
        )));
    }
    Ok(values)
}

pub fn parseTileMetrics(
    file: Option<&Path>,
    structure: Option<&ReadStructure>,
    validation: Option<ValidationStringency>,
) -> ResultOf<Vec<Tile>> {
    let mut reader = TileMetricsOutReader::new(file)?;
    let metrics = determineLastValueForLaneTileMetricsCode(&mut reader)?;
    let groups = partitionTileMetricsByLocation(&metrics)?;
    let mut tiles = Vec::new();
    let dc = Code::DENSITY_ID.get_metrics_code();
    let cc = Code::CLUSTER_ID.get_metrics_code();
    for (key, records) in groups.ordered(|a, b| Some(a.encode_utf16().cmp(b.encode_utf16())))? {
        let codes = partitionTileMetricsByCode(records);
        let (Some(density), Some(clusters)) = (codes.get(&dc), codes.get(&cc)) else {
            let observed = codes
                .ordered(|a, b| Some(a.cmp(b)))?
                .into_iter()
                .map(|(k, _)| k.to_string())
                .collect::<Vec<_>>()
                .join(", ");
            return Err(exception("picard.PicardException",format!("Expected to find cluster and density record codes ({cc} and {dc}) in records read for tile location {key} (lane:tile), but found only [{observed}].")).into());
        };
        let density = sole(density)?;
        let clusters = sole(clusters)?;
        let values = getTilePhasingValuesByCode(&codes, structure, validation)?;
        tiles.push(Tile::new(
            density.getLaneNumber(),
            density.getTileNumber(),
            density.getMetricValue(),
            clusters.getMetricValue(),
            Some(&values),
        )?);
    }
    Ok(tiles)
}

#[derive(Default)]
struct Weights {
    phasing: Vec<Option<f32>>,
    prephasing: Vec<Option<f32>>,
}

fn getTilePhasingValuesByCycle(
    files: Option<&HashMap<i32, PathBuf>>,
    structure: Option<&ReadStructure>,
) -> ResultOf<PhasingByLane> {
    let structure = structure.ok_or_else(|| {
        null(r#"Cannot read field "readLengths" because "readStructure" is null"#)
    })?;
    let mut output = InsertionMap::new();
    let mut total = 0_i32;
    let mut template = TileTemplateRead::FIRST;
    let descriptors = structure.descriptors();
    for (index, &length) in structure.read_lengths.borrow().iter().enumerate() {
        let descriptor = descriptors
            .get(index)
            .ok_or_else(|| {
                exception(
                    "java.lang.IndexOutOfBoundsException",
                    format!(
                        "Index {index} out of bounds for length {}",
                        descriptors.len()
                    ),
                )
            })?
            .as_ref()
            .ok_or_else(|| null(r#"Cannot read field "type" because "descriptor" is null"#))?;
        if descriptor.read_type != Some(ReadType::Template) {
            total = total.wrapping_add(length);
            continue;
        }
        let mut x = Vec::new();
        // Both weights are appended for every record. Their groups have
        // the same insertion history. The outer key here is the tile.
        let mut weights: InsertionMap<i32, InsertionMap<i32, Weights>> = InsertionMap::new();
        for cycle in 0..length {
            total = total.wrapping_add(1);
            let files=files.ok_or_else(||null(r#"Cannot invoke "java.util.Map.get(Object)" because "phasingMetricFiles" is null"#))?;
            if let Some(path) = files.get(&total)? {
                x.push(Some((cycle + 1) as f32));
                let mut reader = EmpiricalPhasingMetricsOutReader::new(Some(path))?;
                while reader.hasNext() {
                    let record = reader.next()?;
                    let lane = record.laneTileCode.getLaneNumber();
                    let tile = record.laneTileCode.getTileNumber();
                    let group = weights
                        .get_or_insert_with(tile, InsertionMap::new)
                        .get_or_insert_with(lane, Weights::default);
                    group.phasing.push(Some(record.phasingWeight));
                    group.prephasing.push(Some(record.prephasingWeight));
                }
            }
        }
        for (&tile, lanes) in weights.ordered(|a, b| Some(a.cmp(b)))? {
            for (&lane, group) in lanes.ordered(|a, b| Some(a.cmp(b)))? {
                let count = group.phasing.len() as i32;
                let phase = computeLinearFit(Some(&x), Some(&group.phasing), count)?;
                let pre = computeLinearFit(Some(&x), Some(&group.prephasing), count)?;
                let value = TilePhasingValue::new(Some(template), phase[0], pre[0]);
                // The output is deliberately transposed to lane, then tile.
                output
                    .get_or_insert_with(lane, InsertionMap::new)
                    .get_or_insert_with(tile, Vec::new)
                    .push(Some(value));
            }
        }
        template = TileTemplateRead::SECOND;
    }
    Ok(output)
}

fn getTileClusterRecords(
    groups: &LocationGroups<'_>,
    phasing: &PhasingByLane,
    density: f32,
) -> ResultOf<Vec<Tile>> {
    let mut tiles = Vec::new();
    for (_, records) in groups.ordered(|a, b| Some(a.encode_utf16().cmp(b.encode_utf16())))? {
        let record = sole(records)?;
        if record.isClusterRecord() {
            let lane = record.getLaneNumber();
            let tile = record.getTileNumber();
            let lane_values=phasing.get(&lane).ok_or_else(||null(r#"Cannot invoke "java.util.Map.get(Object)" because the return value of "java.util.Map.get(Object)" is null"#))?;
            let values=lane_values.get(&tile).ok_or_else(||null(r#"Cannot invoke "java.util.Collection.size()" because "tilePhasingValues" is null"#))?;
            tiles.push(Tile::new(
                lane,
                tile,
                density,
                record.getMetricValue(),
                Some(values),
            )?);
        }
    }
    Ok(tiles)
}

pub fn parseClusterRecordsFromTileMetrics(
    files: Option<&[Option<PathBuf>]>,
    phasing_files: Option<&HashMap<i32, PathBuf>>,
    structure: Option<&ReadStructure>,
) -> ResultOf<Vec<Tile>> {
    let phasing = getTilePhasingValuesByCycle(phasing_files, structure)?;
    let files=files.ok_or_else(||null(r#"Cannot invoke "java.util.Collection.iterator()" because "tileMetricsOutFiles" is null"#))?;
    for path in files {
        let mut reader = TileMetricsOutReader::new(path.as_deref())?;
        let density = reader.getDensity();
        let metrics = determineLastValueForLaneTileMetricsCode(&mut reader)?;
        let groups = partitionTileMetricsByLocation(&metrics)?;
        let tiles = getTileClusterRecords(&groups, &phasing, density)?;
        if !tiles.is_empty() {
            return Ok(tiles);
        }
    }
    let cwd = std::env::current_dir().unwrap_or_default();
    let paths = files
        .iter()
        .flatten()
        .map(|p| {
            let path = file_path(p);
            if path.as_os_str().is_empty() {
                cwd.display().to_string()
            } else {
                cwd.join(path).display().to_string()
            }
        })
        .collect::<Vec<_>>()
        .join(", ");
    Err(exception(
        "java.lang.RuntimeException",
        format!("None of the following input files contained cluster records: {paths}"),
    )
    .into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sparse_phasing_cycles_keep_integer_tree_order() {
        let mut cycles = ComparableHashMap::new();
        for cycle in (1..=641).step_by(64) {
            cycles.put(cycle, cycle);
        }
        let lookup = cycles.into_lookup_map();
        // Integer keySet iteration in the reference JDK 17 after the same puts.
        assert_eq!(
            lookup.keySet().unwrap().copied().collect::<Vec<_>>(),
            [193, 1, 65, 129, 257, 321, 385, 449, 513, 577, 641]
        );
        assert_eq!(lookup.get(&641).unwrap(), Some(&641));
        assert_eq!(lookup.get(&642).unwrap(), None);
    }

    #[test]
    fn grouping_retains_the_last_measurement_and_first_key() {
        let mut last = LastMetrics::new();
        for (code, value) in [(100, 0.25), (102, 100.0), (100, 0.75)] {
            let m = IlluminaTileMetrics::new(2, 1101, code, value);
            last.put(*m.getLaneTileCode(), m);
        }
        let groups = partitionTileMetricsByLocation(&last).unwrap();
        let codes = partitionTileMetricsByCode(groups.get(&"2:1101".to_owned()).unwrap());
        assert_eq!(
            sole(codes.get(&100).unwrap()).unwrap().getMetricValue(),
            0.75
        );
        assert_eq!(
            sole(codes.get(&102).unwrap()).unwrap().getMetricValue(),
            100.0
        );
    }

    #[test]
    fn tree_bin_ties_keep_each_location_and_code() {
        let mut last = LastMetrics::new();
        for lane in 1..=24 {
            for code in [100, 102] {
                let value = (1000 * lane + code) as f32;
                let m = IlluminaTileMetrics::new(lane, 6000 - 31 * lane, code, value);
                last.put(*m.getLaneTileCode(), m);
            }
        }
        let groups = partitionTileMetricsByLocation(&last).unwrap();
        for lane in 1..=24 {
            let key = format!("{}:{}", lane, 6000 - 31 * lane);
            let metrics = groups.get(&key).unwrap();
            assert_eq!(metrics.len(), 2);
            let codes = partitionTileMetricsByCode(metrics);
            for code in [100, 102] {
                let row = sole(codes.get(&code).unwrap()).unwrap();
                assert_eq!(row.getMetricValue(), (1000 * lane + code) as f32);
            }
        }
    }

    #[test]
    fn template_codes_include_the_barcode_in_the_descriptor_index() {
        let s = ReadStructure::parse(Some("20T6B21T")).unwrap();
        let v: Vec<_> = [200, 201, 204, 205]
            .into_iter()
            .map(|c| IlluminaTileMetrics::new(1, 1, c, c as f32))
            .collect();
        let items: Vec<_> = v.iter().collect();
        let codes = partitionTileMetricsByCode(&items);
        let p = getTilePhasingValuesByCode(&codes, Some(&s), Some(ValidationStringency::STRICT))
            .unwrap();
        let second = p[1].unwrap();
        assert_eq!(
            second.get_tile_template_read(),
            Some(TileTemplateRead::SECOND)
        );
        assert_eq!(second.get_phasing_value(), 204.0);
        assert_eq!(second.get_pre_phasing_value(), 205.0);
        let incomplete = partitionTileMetricsByCode(&items[..3]);
        assert!(
            getTilePhasingValuesByCode(&incomplete, Some(&s), Some(ValidationStringency::SILENT))
                .is_err()
        );
        let missing = partitionTileMetricsByCode(&items[..2]);
        assert_eq!(
            getTilePhasingValuesByCode(&missing, Some(&s), None).unwrap()[1]
                .unwrap()
                .get_phasing_value(),
            0.0
        );
    }

    #[test]
    fn fit_clips_samples_and_respects_zero_denominator() {
        let x = [Some(1.0), Some(2.0), Some(4.0)];
        let y = [Some(-1.0), Some(2.0), Some(8.0)];
        for n in [0, 2, 3, 4] {
            assert_eq!(
                computeLinearFit(Some(&x), Some(&y), n).unwrap(),
                [3.0, -4.0]
            );
        }
        assert_eq!(computeLinearFit(Some(&x), Some(&y), -1).unwrap(), [0.0; 2]);
        assert_eq!(
            computeLinearFit(Some(&[Some(3.0); 3]), Some(&y), 3).unwrap(),
            [0.0; 2]
        );
        assert_eq!(
            computeLinearFit(Some(&x[..1]), None, 1).unwrap_err().class,
            "picard.PicardException"
        );
    }

    #[test]
    fn duplicate_error_uses_the_metric_hash() {
        let m = IlluminaTileMetrics::new(1, 2, 100, 3.0);
        let ex = sole(&[&m, &m]).unwrap_err();
        assert_eq!(ex.class, "java.lang.IllegalArgumentException");
        assert_eq!(
            ex.message.unwrap().to_string(),
            "Expected a single element in [picard.illumina.parser.readers.TileMetricsOutReader$IlluminaTileMetrics@cb8530db, picard.illumina.parser.readers.TileMetricsOutReader$IlluminaTileMetrics@cb8530db], but found 2."
        );
    }
}
