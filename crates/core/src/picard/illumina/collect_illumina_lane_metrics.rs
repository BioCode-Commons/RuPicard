//! Port of `picard/illumina/CollectIlluminaLaneMetrics.java` (owner: T33B).
// Copyright (c) 2014 The Broad Institute. See licenses/picard-LICENSE.txt.
#![allow(non_snake_case)]

use super::{
    illumina_lane_metrics::IlluminaLaneMetrics,
    illumina_phasing_metrics::IlluminaPhasingMetrics,
    parser::{
        read_structure::ReadStructure, readers::tile_metrics_out_reader::TileMetricsOutReader,
        tile::Tile, tile_metrics_util as TileMetricsUtil,
    },
};
use crate::helpers::paths::absolute_path;
use crate::helpers::{exceptions, lifecycle};
use crate::picard::{
    cmdline::command_line_program::NativeResult, metrics::multilevel_metrics::MetricBean,
};
use ruhtsjdk::htsjdk::samtools::{ValidationStringency, metrics::MetricsFile, util::IOUtil};
use rupicard_jdk::java::lang::throwable::JavaException;
use rupicard_jdk::java::util::hash_map::JavaHashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

type LaneTiles = JavaHashMap<i32, Vec<Option<Tile>>>;
#[derive(Default)]
pub struct CollectIlluminaLaneMetrics {
    pub RUN_DIRECTORY: PathBuf,
    pub OUTPUT_DIRECTORY: Option<PathBuf>,
    pub OUTPUT_PREFIX: String,
    pub READ_STRUCTURE: Option<ReadStructure>,
    pub FILE_EXTENSION: Option<String>,
    pub VALIDATION_STRINGENCY: ValidationStringency,
    pub headers: MetricsFile<i32>,
}

impl CollectIlluminaLaneMetrics {
    pub fn doWork(&mut self) -> NativeResult<i32> {
        let mut lanes = MetricsFile::new();
        let mut phasing = MetricsFile::new();
        for header in self.headers.getHeaders() {
            lanes.addHeader(header.clone());
            phasing.addHeader(header.clone());
        }
        if self.READ_STRUCTURE.is_none() {
            let run_info = self.RUN_DIRECTORY.join("RunInfo.xml");
            IOUtil::assertFileIsReadable(&run_info)?;
            self.READ_STRUCTURE = Some(run_structure(&run_info).map_err(|e| JavaException {
                class: "picard.PicardException",
                message: exceptions::of(&*e).getMessage().map(Arc::unwrap_or_clone),
            })?);
        }
        IlluminaLaneMetricsCollector::collectLaneMetrics(
            &self.RUN_DIRECTORY,
            self.OUTPUT_DIRECTORY.as_deref(),
            &self.OUTPUT_PREFIX,
            &mut lanes,
            &mut phasing,
            self.READ_STRUCTURE.as_ref().expect("read structure set"),
            self.FILE_EXTENSION.as_deref().unwrap_or_default(),
            self.VALIDATION_STRINGENCY,
        )?;
        Ok(0)
    }
}

pub struct IlluminaLaneMetricsCollector;
impl IlluminaLaneMetricsCollector {
    const CLASS: &str = "IlluminaLaneMetricsCollector";

    pub fn readLaneTiles(
        run: &Path,
        structure: &ReadStructure,
        validation: ValidationStringency,
        version: i32,
    ) -> NativeResult<LaneTiles> {
        let files = TileMetricsUtil::findTileMetricsFiles(Some(run), structure.total_cycles)?;
        let tiles = if version == 3 {
            let phasing =
                TileMetricsUtil::renderPhasingMetricsFilesFromBasecallingDirectory(Some(run))?;
            let paths = files.into_iter().map(Some).collect::<Vec<_>>();
            TileMetricsUtil::parseClusterRecordsFromTileMetrics(
                Some(&paths),
                Some(&phasing),
                Some(structure),
            )
        } else {
            TileMetricsUtil::parseTileMetrics(Some(&files[0]), Some(structure), Some(validation))
        }?;
        // Collectors.groupingBy
        let mut groups = LaneTiles::new();
        for tile in tiles {
            let lane = tile.get_lane_number();
            if lane > 0 {
                groups
                    .compute_if_absent(lane, |_| Vec::new())
                    .push(Some(tile));
            }
        }
        Ok(groups)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn collectLaneMetrics(
        run: &Path,
        output: Option<&Path>,
        prefix: &str,
        lanes: &mut MetricsFile<i32>,
        phasing: &mut MetricsFile<i32>,
        structure: &ReadStructure,
        extension: &str,
        validation: ValidationStringency,
    ) -> NativeResult<()> {
        let version = Self::determineTileMetricsVersion(run, structure)?;
        let groups = Self::readLaneTiles(run, structure, validation, version)?;
        Self::writeLaneMetrics(&groups, output, prefix, lanes, extension)?;
        Self::writePhasingMetrics(&groups, output, prefix, phasing, extension, version)
    }

    fn determineTileMetricsVersion(run: &Path, structure: &ReadStructure) -> NativeResult<i32> {
        let files = TileMetricsUtil::findTileMetricsFiles(Some(run), structure.total_cycles)?;
        let version = TileMetricsOutReader::new(Some(&files[0]))?.getVersion();
        for path in files {
            let file_version = TileMetricsOutReader::new(Some(&path))?.getVersion();
            if file_version != version {
                lifecycle::log(Self::CLASS).error([format!(
                    "File {} version {file_version} does not match expected version {version}.",
                    absolute_path(&path).display()
                )]);
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("Not all tile metrics files match expected version: {version}"),
                )
                .into());
            }
        }
        Ok(version)
    }

    fn writePhasingMetrics(
        groups: &LaneTiles,
        output: Option<&Path>,
        prefix: &str,
        metrics: &mut MetricsFile<i32>,
        extension: &str,
        version: i32,
    ) -> NativeResult<()> {
        for (&lane, tiles) in groups.iter() {
            for row in IlluminaPhasingMetrics::getPhasingMetricsForTiles(
                i64::from(lane),
                Some(tiles),
                version == 2,
            )? {
                metrics.addMetric(row.to_metric_base());
            }
        }
        Self::writeMetrics(
            metrics,
            output,
            prefix,
            &format!("{}{extension}", IlluminaPhasingMetrics::getExtension()),
        )
    }

    fn writeLaneMetrics(
        groups: &LaneTiles,
        output: Option<&Path>,
        prefix: &str,
        metrics: &mut MetricsFile<i32>,
        extension: &str,
    ) -> NativeResult<()> {
        for (&lane, tiles) in groups.iter() {
            let row = IlluminaLaneMetrics {
                LANE: Some(i64::from(lane)),
                CLUSTER_DENSITY: Some(Self::calculateLaneDensityFromTiles(tiles)?),
            };
            metrics.addMetric(row.to_metric_base());
        }
        Self::writeMetrics(
            metrics,
            output,
            prefix,
            &format!("{}{extension}", IlluminaLaneMetrics::getExtension()),
        )
    }

    fn writeMetrics(
        metrics: &MetricsFile<i32>,
        output: Option<&Path>,
        prefix: &str,
        extension: &str,
    ) -> NativeResult<()> {
        // java.io.File(parent, child) retains the parent even if child starts with '/'.
        let filename = format!("{prefix}.{extension}");
        let file = match output {
            None => IOUtil::filePath(filename),
            Some(parent) => {
                let root = parent.as_os_str().is_empty().then_some(Path::new("/"));
                root.unwrap_or(parent)
                    .join(filename.trim_start_matches('/'))
            }
        };
        lifecycle::log(Self::CLASS).info([format!(
            "Writing {} lane metrics to {} ...",
            metrics.getMetrics().len(),
            file.display()
        )]);
        // On an incompatible row Java reports the declared field type, even
        // when a boxed value is null. Supply that metadata only for mixed
        // rows and preserve the caller's registration and observable state.
        let rows = metrics.getMetrics();
        let schema = rows.first().and_then(|first| {
            let class = first.getClassName();
            if rows.iter().skip(1).all(|row| row.getClassName() == class) {
                return None;
            }
            match class {
                IlluminaLaneMetrics::CLASS => Some(IlluminaLaneMetrics::schema()),
                IlluminaPhasingMetrics::CLASS => Some(IlluminaPhasingMetrics::schema()),
                _ => None,
            }
        });
        let typed = schema.map(|schema| {
            let mut copy = MetricsFile::withSchema(schema);
            for header in metrics.getHeaders() {
                copy.addHeader(header.clone());
            }
            copy.addAllMetrics(rows.iter().cloned());
            for histogram in metrics.getAllHistograms() {
                copy.addHistogram(histogram.clone());
            }
            copy
        });
        typed
            .as_ref()
            .unwrap_or(metrics)
            .writeFile(&file)
            .map_err(|e| exceptions::metrics_file(&file, e))?;
        Ok(())
    }

    fn calculateLaneDensityFromTiles(tiles: &[Option<Tile>]) -> NativeResult<f64> {
        let mut area = 0.;
        let mut clusters = 0.;
        for tile in tiles {
            let tile = tile.as_ref().ok_or("java.lang.NullPointerException")?;
            let density = tile.get_cluster_density();
            if density > 0. {
                // The division in Picard is float, but both accumulators are double.
                area += f64::from(tile.get_cluster_count() / density);
            }
            clusters += f64::from(tile.get_cluster_count());
        }
        Ok(if area > 0. { clusters / area } else { 0. })
    }
}
pub fn validation_policy(value: &str) -> NativeResult<ValidationStringency> {
    Ok(ValidationStringency::valueOf(value)?)
}

fn decode_xml(bytes: &[u8]) -> NativeResult<std::borrow::Cow<'_, str>> {
    use std::borrow::Cow;
    let utf16 = match bytes {
        [0xff, 0xfe, rest @ ..] => Some((true, rest)),
        [0xfe, 0xff, rest @ ..] => Some((false, rest)),
        [b'<', 0, b'?', 0, ..] => Some((true, bytes)),
        [0, b'<', 0, b'?', ..] => Some((false, bytes)),
        _ => None,
    };
    if let Some((little, data)) = utf16 {
        let (units, extra) = data.as_chunks::<2>();
        if !extra.is_empty() {
            return Err("Expected byte 2 of 2-byte UTF-16 sequence.".into());
        }
        let words: Vec<_> = units
            .iter()
            .map(|&p| {
                if little {
                    u16::from_le_bytes(p)
                } else {
                    u16::from_be_bytes(p)
                }
            })
            .collect();
        return Ok(Cow::Owned(String::from_utf16(&words)?));
    }
    let data = bytes.strip_prefix(&[0xef, 0xbb, 0xbf]).unwrap_or(bytes);
    if data.starts_with(b"<?xml ") {
        let end = data.iter().position(|&b| b == b'>').unwrap_or(data.len());
        let declaration = std::str::from_utf8(&data[..end])?;
        if let Some((_, value)) = declaration.split_once("encoding") {
            let value = value.trim_start().trim_start_matches('=').trim_start();
            let encoding = value
                .trim_start_matches(['\'', '"'])
                .split(['\'', '"'])
                .next()
                .unwrap_or_default();
            match encoding.to_ascii_uppercase().as_str() {
                "UTF-8" | "UTF8" => (),
                "ASCII" | "US-ASCII" if data.is_ascii() => (),
                "ISO-8859-1" | "ISO8859_1" => {
                    return Ok(Cow::Owned(data.iter().copied().map(char::from).collect()));
                }
                _ => return Err(encoding.to_owned().into()),
            }
        }
    }
    Ok(Cow::Borrowed(std::str::from_utf8(data)?))
}

fn run_structure(path: &Path) -> NativeResult<ReadStructure> {
    use super::parser::{read_descriptor::ReadDescriptor, read_type::ReadType};
    use rupicard_jdk::java::lang::{integer, j_str::JStr};
    let input = std::fs::read(path)?;
    let text = decode_xml(&input)?;
    let options = roxmltree::ParsingOptions {
        allow_dtd: true,
        ..Default::default()
    };
    let doc = roxmltree::Document::parse_with_options(&text, options)?;
    let message = |e: JavaException| e.message.map(|m| m.to_string_lossy()).unwrap_or_default();
    let mut descriptors = Vec::new();
    // getElementsByTagName matches the literal qualified name, including
    // unprefixed Read elements under a default namespace.
    for node in doc
        .descendants()
        .filter(|n| n.is_element() && n.tag_name().name() == "Read")
    {
        let source = &text[node.range()];
        if source
            .strip_prefix("<Read")
            .is_none_or(|s| s.starts_with(':'))
        {
            continue;
        }
        let attr = |name: &str| {
            node.attribute(name).ok_or(
            r#"Cannot invoke "org.w3c.dom.Node.getNodeValue()" because the return value of "org.w3c.dom.NamedNodeMap.getNamedItem(String)" is null"#)
        };
        let number = integer::parseInt(&JStr::from(attr("Number")?)).map_err(message)?;
        let cycles = integer::parseInt(&JStr::from(attr("NumCycles")?)).map_err(message)?;
        let indexed = attr("IsIndexedRead")?.to_uppercase() == "Y";
        let expected = descriptors.len() + 1;
        if number != expected as i32 {
            return Err(exceptions::error(
                "picard.PicardException",
                format!("Read number in RunInfo.xml was out of order: {expected} != {number}"),
            )
            .into());
        }
        let kind = if indexed {
            ReadType::Barcode
        } else {
            ReadType::Template
        };
        descriptors.push(Some(ReadDescriptor::new(cycles, Some(kind))));
    }
    Ok(ReadStructure::from_descriptors(Some(descriptors.into())).map_err(message)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_wrong_run_info_gives_only_the_message_of_its_error() {
        let folder = std::env::temp_dir().join(format!("run-info-{}", std::process::id()));
        std::fs::create_dir(&folder).unwrap();
        for (number, message) in [
            ("2", "Read number in RunInfo.xml was out of order: 1 != 2"),
            ("x", "For input string: \"x\""),
        ] {
            let read = format!("<Read Number=\"{number}\" NumCycles=\"9\" IsIndexedRead=\"N\"/>");
            std::fs::write(folder.join("RunInfo.xml"), format!("<R>{read}</R>")).unwrap();
            let mut command = CollectIlluminaLaneMetrics {
                RUN_DIRECTORY: folder.clone(),
                OUTPUT_DIRECTORY: None,
                OUTPUT_PREFIX: "x".into(),
                READ_STRUCTURE: None,
                FILE_EXTENSION: None,
                VALIDATION_STRINGENCY: ValidationStringency::STRICT,
                headers: MetricsFile::new(),
            };
            let error = exceptions::of(&*command.doWork().unwrap_err());
            let expected = format!("picard.PicardException: {message}");
            assert_eq!(error.toString().to_string(), expected);
            assert!(error.getCause().is_none());
        }
        std::fs::remove_dir_all(folder).unwrap();
    }
}
