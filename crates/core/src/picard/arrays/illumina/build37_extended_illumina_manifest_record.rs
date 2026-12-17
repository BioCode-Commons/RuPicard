//! Port of `picard/arrays/illumina/Build37ExtendedIlluminaManifestRecord.java` (owner: T32A).

use super::illumina_manifest_record::Assay;

pub(in crate::picard::arrays) struct Extended {
    pub assay: Assay,
    pub chrom: String,
    pub pos: Option<i32>,
    pub reference: String,
    pub a: String,
    pub b: String,
    pub rs: Option<String>,
    pub flag: String,
}
impl Extended {
    pub fn failed(&self) -> bool {
        !matches!(self.flag.as_str(), "PASS" | "DUPE")
    }
}

use super::{illumina_manifest::npe, infinium_data_file::Error};
use crate::helpers::hts_records::exception;
use rupicard_boundary::channel::{Channel, Fault, Transport};
impl Extended {
    pub fn read<T: Transport>(ch: &mut Channel<T>, assay: Assay) -> Result<Self, Fault> {
        let row = &assay.row;
        let n = row.len();
        let flag = row
            .last()
            .and_then(|s| s.clone())
            .ok_or_else(|| npe(ch, "Name is null"))?;
        if !matches!(
            flag.as_str(),
            "PASS"
                | "DUPE"
                | "ILLUMINA_FLAGGED"
                | "LIFTOVER_FAILED"
                | "UNSUPPORTED_GENOME_BUILD"
                | "PROBE_SEQUENCE_MISMATCH"
                | "MISSING_ALLELE_B_PROBESEQ"
                | "SOURCE_SEQUENCE_INVALID"
                | "INDEL_NOT_FOUND"
                | "INDEL_CONFLICT"
                | "PROBE_SEQUENCE_STRAND_INVALID"
                | "SOURCE_SEQUENCE_MISMATCH"
                | "SOURCE_SEQUENCE_STRAND_INVALID"
                | "SEQUENCE_MISMATCH"
                | "INDEL_SEQ_MISMATCH"
                | "INDEL_EXTENSION_ERROR"
        ) {
            return Err(exception(
                ch,
                "java.lang.IllegalArgumentException",
                Some(format!(
                    "No enum constant picard.arrays.illumina.Build37ExtendedIlluminaManifestRecord.Flag.{flag}"
                )),
            ));
        }
        if n < 7 {
            return Err(Error::Bounds(n as i32 - 7, n).fault(ch));
        }
        let get = |i: usize| row[n - i].clone().unwrap_or_default();
        Ok(Self {
            chrom: get(7),
            pos: get(6).parse().ok(),
            reference: get(5),
            a: get(4),
            b: get(3),
            rs: row[n - 2].clone(),
            flag,
            assay,
        })
    }
}
