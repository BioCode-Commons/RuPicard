//! Port of `picard/arrays/illumina/IlluminaManifestRecord.java` (owner: T32A).

use super::illumina_manifest::{error, npe};
use crate::{helpers::hts_records::exception, picard::util::abstract_input_parser::Fields};
use rupicard_boundary::channel::{Channel, Fault, Transport};

/// The strand enum from IlluminaManifestRecord. The CSV record parser remains
/// separate from the native BPM reader.
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub enum IlluminaStrand {
    PLUS,
    MINUS,
    TOP,
    BOT,
    NONE,
}

impl IlluminaStrand {
    pub const VALUES: [Self; 5] = [Self::PLUS, Self::MINUS, Self::TOP, Self::BOT, Self::NONE];

    pub const fn name(self) -> &'static str {
        match self {
            Self::PLUS => "PLUS",
            Self::MINUS => "MINUS",
            Self::TOP => "TOP",
            Self::BOT => "BOT",
            Self::NONE => "NONE",
        }
    }

    #[allow(non_snake_case)]
    pub fn valueOf(name: &str) -> Result<Self, String> {
        Self::VALUES.into_iter().find(|v| v.name() == name).ok_or_else(|| {
            format!("java.lang.IllegalArgumentException: No enum constant picard.arrays.illumina.IlluminaManifestRecord.IlluminaStrand.{name}")
        })
    }
}

impl std::fmt::Display for IlluminaStrand {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        formatter.write_str(self.name())
    }
}

pub(in crate::picard::arrays) struct Assay {
    pub row: Fields,
    pub id: String,
    pub name: String,
    pub snp: String,
    pub chrom: String,
    pub pos: i32,
    pub build: String,
    pub strand: String,
    pub source_strand: String,
    pub source: String,
    pub probe: String,
    pub probe_b: String,
    pub reference: String,
    pub bead_set: i32,
    pub source_name: String,
}
impl Assay {
    pub fn parse<T: Transport>(
        ch: &mut Channel<T>,
        columns: &[String],
        row: Fields,
    ) -> Result<Self, Fault> {
        let get = |key: &str| {
            columns
                .iter()
                .rposition(|s| s == key)
                .and_then(|i| row.get(i)?.clone())
                .unwrap_or_default()
        };
        let strand = |ch: &mut Channel<T>, key: &str| {
            let s = get(key);
            match s.as_str() {
                "" => Ok("NONE".to_owned()),
                "TOP" | "BOT" | "PLUS" | "MINUS" | "NONE" => Ok(s),
                _ => Err(exception(
                    ch,
                    "java.lang.IllegalArgumentException",
                    Some(format!(
                        "No enum constant picard.arrays.illumina.IlluminaManifestRecord.IlluminaStrand.{s}"
                    )),
                )),
            }
        };
        let strand_a = strand(ch, "IlmnStrand")?;
        let integer = |ch: &mut Channel<T>, key: &str| {
            get(key).parse::<i32>().map_err(|_|npe(ch,"Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"picard.arrays.illumina.IlluminaManifestRecord.parseIntOrNull(String)\" is null"))
        };
        let pos = integer(ch, "MapInfo")?;
        let source_strand = strand(ch, "SourceStrand")?;
        let bead_set = integer(ch, "BeadSetID")?;
        match get("Intensity_Only").as_str() {
            "" | "0" | "1" => (),
            x => {
                return Err(error(
                    ch,
                    format!("Unrecognized value ('{x}') for 'Intensity_Only'"),
                ));
            }
        };
        Ok(Self {
            id: get("IlmnID"),
            name: get("Name"),
            snp: get("SNP").to_ascii_uppercase(),
            chrom: get("Chr"),
            pos,
            build: get("GenomeBuild"),
            strand: strand_a,
            source_strand,
            source: get("SourceSeq"),
            probe: get("AlleleA_ProbeSeq"),
            probe_b: get("AlleleB_ProbeSeq"),
            reference: get("RefStrand"),
            bead_set,
            source_name: get("Source"),
            row,
        })
    }
    pub fn major(&self) -> &str {
        self.build
            .split('.')
            .next()
            .unwrap_or_default()
            .trim_matches(|c| c <= ' ')
    }
    pub fn indel(&self) -> bool {
        matches!(self.snp.as_str(), "[D/I]" | "[I/D]")
    }
    pub fn ambiguous(&self) -> bool {
        matches!(self.snp.as_str(), "[A/T]" | "[T/A]" | "[C/G]" | "[G/C]")
    }
}
impl std::fmt::Display for Assay {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "IlluminaManifestRecord{{name='{}', snp='{}', chr='{}', position={}}}",
            self.name, self.snp, self.chrom, self.pos
        )
    }
}
