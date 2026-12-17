//! Port of `picard/sam/SamToFastqWithTags.java` (owner: T04).
//! One extra writer, opened after the primary writer and closed after it.
//! The rule admits only literal tag groups whose filenames are already safe
//! after comma replacement. Preflight checks the directory for aliases.

use ruhtsjdk::htsjdk::samtools::SAMRecord;
use ruhtsjdk::htsjdk::samtools::fastq::FastqRecord;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::bytes;

use super::sam_to_fastq;
use crate::helpers::{hts_fastq as fq, hts_records as hts};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;

const CLASS: &str = "picard.sam.SamToFastqWithTags";

#[derive(Clone, Copy, Debug, Default)]
pub struct SamToFastqWithTags;

fn strings<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<Vec<String>, Fault> {
    let Value::List(values) = hts::field(clp, CLASS, key)? else {
        return Err(Fault::Internal(format!("invalid tag group {key}")));
    };
    values
        .into_iter()
        .map(|value| match value {
            Value::Str(s) => s
                .to_string_exact()
                .ok_or_else(|| Fault::Internal(format!("invalid {key} text"))),
            _ => Err(Fault::Internal(format!("invalid {key} item"))),
        })
        .collect()
}

pub(super) struct TagGroup {
    sequence: String,
    quality: Option<String>,
    separator: String,
    quality_separator: String,
}

impl TagGroup {
    pub(super) fn open<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        primary: &str,
        md5: bool,
    ) -> Result<fq::Writer, Fault> {
        let parent = bytes::file_parent(ch, &JavaString::of(primary))?;
        let file = JavaString::of(&format!("{}.fastq", self.sequence.replace(',', "_")));
        let path = bytes::file_child(ch, parent.as_ref(), &file)?;
        fq::Writer::open(ch, &path.to_string(), md5)
    }

    pub(super) fn write<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        out: &mut fq::Writer,
        read: &SAMRecord,
        suffix: &str,
    ) -> Result<(), Fault> {
        let name = read.getReadName().unwrap_or_default();
        let mut join = |group: &str, sep: &str| -> Result<String, Fault> {
            let mut result = String::new();
            for (idx, tag) in group.split(',').enumerate() {
                let value = read.getStringAttribute(tag).map_err(|e| {
                    hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
                })?;
                let Some(value) = value else {
                    return Err(picard_exception(
                        ch,
                        &JavaString::of(&format!(
                            "Record: {name} does have a value for tag: {tag}"
                        )),
                    ));
                };
                if idx > 0 {
                    result.push_str(sep);
                }
                result.push_str(value);
            }
            Ok(result)
        };
        let seq = join(&self.sequence, &self.separator)?;
        let qual = match &self.quality {
            Some(tags) => join(tags, &self.quality_separator)?,
            None => "~".repeat(seq.encode_utf16().count()),
        };
        let header = format!("{name}{suffix}");
        out.write(&FastqRecord::new(
            Some(&header),
            Some(&seq),
            Some(""),
            Some(&qual),
        ));
        Ok(())
    }
}

impl<T: Transport> Program<T> for SamToFastqWithTags {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let mut errors = Vec::new();
        let n = strings(clp, "SEQUENCE_TAG_GROUP")?.len();
        for key in ["QUALITY_TAG_GROUP", "TAG_GROUP_SEPERATOR"] {
            let values = strings(clp, key)?;
            if !values.is_empty() && values.len() != n {
                errors.push(Some(JavaString::of(&format!(
                    "{key} size must be equal to SEQUENCE_TAG_GROUP or not be specified at all."
                ))));
            }
        }
        if errors.is_empty() {
            errors = sam_to_fastq::validation(clp)?;
        }
        Ok((!errors.is_empty()).then_some(errors))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let mut groups = strings(clp, "SEQUENCE_TAG_GROUP")?;
        if groups.len() != 1 {
            return Err(Fault::Internal("expected one sequence tag group".into()));
        }
        let separator = strings(clp, "TAG_GROUP_SEPERATOR")?
            .pop()
            .unwrap_or_default();
        let tags = TagGroup {
            sequence: groups.remove(0),
            quality: strings(clp, "QUALITY_TAG_GROUP")?.pop(),
            quality_separator: "~".repeat(separator.encode_utf16().count()),
            separator,
        };
        sam_to_fastq::run(clp, Some(tags))
    }
}
