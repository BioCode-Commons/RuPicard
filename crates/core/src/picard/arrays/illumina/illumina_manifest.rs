//! Port of `picard/arrays/illumina/IlluminaManifest.java` (owner: T32A).

use super::build37_extended_illumina_manifest::EXTENDED;
use crate::{
    helpers::{hts_records::exception, hts_vcf::unmapped},
    picard::util::{
        abstract_input_parser::{Fields, InputParser},
        basic_input_parser::BasicInputParser,
        csv_input_parser::CsvInputParser,
    },
};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{
    bytes,
    runtime::{self, Level, Number},
};
use std::{
    fs::File,
    io::{BufRead, BufReader},
};

const COLUMNS: &[&str] = &[
    "IlmnID",
    "Name",
    "IlmnStrand",
    "SNP",
    "AddressA_ID",
    "AlleleA_ProbeSeq",
    "AddressB_ID",
    "AlleleB_ProbeSeq",
    "GenomeBuild",
    "Chr",
    "MapInfo",
    "Ploidy",
    "Species",
    "Source",
    "SourceVersion",
    "SourceStrand",
    "SourceSeq",
    "TopGenomicSeq",
    "BeadSetID",
    "Exp_Clusters",
    "RefStrand",
    "Intensity_Only",
];

pub(in crate::picard::arrays) fn error<T: Transport>(
    ch: &mut Channel<T>,
    msg: impl Into<String>,
) -> Fault {
    exception(ch, "picard.PicardException", Some(msg.into()))
}
pub(in crate::picard::arrays) fn npe<T: Transport>(ch: &mut Channel<T>, msg: &str) -> Fault {
    exception(ch, "java.lang.NullPointerException", Some(msg.into()))
}
pub(in crate::picard::arrays) fn csv(row: &Fields) -> String {
    row.iter()
        .map(|v| v.as_deref().unwrap_or_default())
        .collect::<Vec<_>>()
        .join(",")
}
pub(in crate::picard::arrays) struct Manifest {
    pub header: Vec<Fields>,
    pub columns: Vec<String>,
    pub loci: i32,
    pub parser: BasicInputParser,
}
fn raw_line<T: Transport>(
    ch: &mut Channel<T>,
    reader: &mut BufReader<File>,
) -> Result<String, Fault> {
    let mut bytes = Vec::new();
    reader.read_until(b'\n', &mut bytes).map_err(unmapped)?;
    if bytes.pop() != Some(b'\n') {
        return Err(error(ch, "Unexpected end of file"));
    }
    Ok(bytes.into_iter().map(char::from).collect())
}
impl Manifest {
    pub fn open<T: Transport>(
        ch: &mut Channel<T>,
        path: &JavaString,
        extended: bool,
    ) -> Result<Self, Fault> {
        bytes::assert_file_is_readable(ch, path)?;
        let name = path.to_string_lossy();
        let open = |ch: &mut Channel<T>| {
            File::open(&name).map_err(|_| bytes::stream_open_error(ch, path, false))
        };
        let mut header = Vec::new();
        let mut loci = 0;
        let mut parser = CsvInputParser::streams(false, vec![Box::new(open(ch)?)])
            .map_err(|e| crate::picard::picard_exception::parser_fault(ch, e))?;
        while parser
            .has_next()
            .map_err(|e| crate::picard::picard_exception::parser_fault(ch, e))?
        {
            let row = parser
                .next_fields()
                .map_err(|e| crate::picard::picard_exception::parser_fault(ch, e))?;
            let tag = row[0]
                .as_deref()
                .ok_or_else(|| {
                    npe(
                        ch,
                        "Cannot invoke \"String.trim()\" because \"row[0]\" is null",
                    )
                })?
                .trim_matches(|c| c <= ' ');
            if matches!(
                tag,
                "Descriptor File Name" | "Assay Format" | "Date Manufactured" | "Loci Count"
            ) && row.len() < 2
            {
                return Err(super::infinium_data_file::Error::Bounds(1, row.len()).fault(ch));
            }
            let end = tag == "Loci Count";
            if end {
                let text = row[1].as_deref().ok_or_else(|| {
                    exception(
                        ch,
                        "java.lang.NumberFormatException",
                        Some("Cannot parse null string".into()),
                    )
                })?;
                let Value::Int(n) =
                    runtime::parse_number(ch, Number::Integer, &JavaString::of(text))?
                else {
                    return Err(unmapped("Loci Count"));
                };
                loci = n;
            }
            header.push(row);
            if end {
                break;
            }
        }
        parser.close();
        // Picard scans the second stream bytewise up to and including the
        // assay header. Keep the buffered remainder for the second parser.
        let mut input = BufReader::new(open(ch)?);
        while !raw_line(ch, &mut input)?.contains("[Assay]") {}
        let line = raw_line(ch, &mut input)?;
        let columns: Vec<_> = runtime::split(
            ch,
            ",",
            0,
            &[JavaString::of(line.trim_matches(|c| c <= ' '))],
        )?[0]
            .iter()
            .map(JavaString::to_string_lossy)
            .collect();
        for col in &columns {
            if !(COLUMNS.contains(&col.as_str()) || extended && EXTENDED.contains(&col.as_str())) {
                return Err(error(
                    ch,
                    format!("Unrecognized Column '{col}' in Manifest file: {name}"),
                ));
            }
        }
        if !columns.iter().any(|s| s == "RefStrand") {
            runtime::log(
                ch,
                "picard.arrays.illumina.IlluminaManifest",
                Level::Warning,
                None,
                &[Value::str(
                    "Illumina Manifest does not contain 'RefStrand' - we will attempt to calculate it",
                )],
            )?;
        }
        let parser = CsvInputParser::streams(false, vec![Box::new(input)])
            .map_err(|e| crate::picard::picard_exception::parser_fault(ch, e))?;
        Ok(Self {
            header,
            columns,
            loci,
            parser,
        })
    }
    pub fn tag(&self, key: &str) -> Option<&str> {
        self.header
            .iter()
            .rev()
            .find(|r| r[0].as_deref() == Some(key))
            .and_then(|r| r.get(1)?.as_deref())
    }
}
