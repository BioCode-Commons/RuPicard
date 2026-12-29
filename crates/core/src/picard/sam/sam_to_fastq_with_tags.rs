//! Port of picard/sam/SamToFastqWithTags.java (owner: T04).
#![allow(non_snake_case)]
use super::sam_to_fastq::{Factory, SamToFastq, header, writable};
use crate::helpers::exceptions;
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::{SAMReadGroupRecord, SAMRecord, fastq::FastqRecord, util::IOUtil};
use std::path::Path;
struct Tags<'a> {
    sequence: Vec<&'a str>,
    quality: Option<Vec<&'a str>>,
    separator: &'a str,
    qual_separator: String,
}
pub struct SamToFastqWithTags<'a> {
    sequence: &'a [String],
    quality: &'a [String],
    separators: &'a [String],
    gzip: Option<bool>,
    groups: Vec<Tags<'a>>,
}
impl<'a> SamToFastqWithTags<'a> {
    pub fn new(
        sequence: &'a [String],
        quality: &'a [String],
        separators: &'a [String],
        gzip: Option<bool>,
    ) -> Self {
        Self {
            sequence,
            quality,
            separators,
            gzip,
            groups: vec![],
        }
    }
    pub(super) fn initializeAdditionalWriters(&mut self) {
        self.setupTagSplitValues();
    }
    pub(super) fn handleAdditionalRecords(
        &self,
        current: &SAMRecord,
        writers: Option<&[usize]>,
        pair: Option<(&SAMRecord, &SAMRecord)>,
        factory: &mut Factory,
    ) -> NativeResult<()> {
        if current.getReadPairedFlag() {
            if let Some((a, b)) = pair {
                self.writeTagRecords(a, Some(1), writers, factory)?;
                self.writeTagRecords(b, Some(2), writers, factory)?;
            }
        } else {
            self.writeTagRecords(current, None, writers, factory)?;
        }
        Ok(())
    }
    pub(super) fn generateAdditionalWriters(
        &self,
        cmd: &SamToFastq<'_>,
        groups: &[SAMReadGroupRecord],
        factory: &mut Factory,
    ) -> NativeResult<Vec<Vec<usize>>> {
        self.generateTagWriters(cmd, groups, factory)
    }
    fn generateTagWriters(
        &self,
        cmd: &SamToFastq<'_>,
        groups: &[SAMReadGroupRecord],
        factory: &mut Factory,
    ) -> NativeResult<Vec<Vec<usize>>> {
        if cmd.OUTPUT_PER_RG {
            groups
                .iter()
                .map(|rg| self.makeTagWriters(cmd, Some(rg), factory))
                .collect()
        } else {
            Ok(vec![self.makeTagWriters(cmd, None, factory)?])
        }
    }
    fn makeTagWriters(
        &self,
        cmd: &SamToFastq<'_>,
        rg: Option<&SAMReadGroupRecord>,
        factory: &mut Factory,
    ) -> NativeResult<Vec<usize>> {
        let mut base = String::new();
        if let Some(g) = rg {
            let tag = cmd.RG_TAG.unwrap_or("null");
            let value = if tag.eq_ignore_ascii_case("PU") {
                g.getPlatformUnit()
            } else if tag.eq_ignore_ascii_case("ID") {
                g.getReadGroupId()
            } else {
                return Err(exceptions::error(
                    "picard.PicardException",
                    format!("The selected RG_TAG: {tag} is not present in the bam header."),
                )
                .into());
            };
            base.push_str(value.unwrap_or("null"));
            base.push('_');
        }
        let dir = cmd
            .OUTPUT_DIR
            .map(Path::new)
            .or_else(|| cmd.FASTQ.and_then(|p| Path::new(p).parent()))
            .unwrap_or_else(|| Path::new(""));
        let mut files = Vec::new();
        for name in self.sequence {
            let gzip=self.gzip.ok_or_else(|| exceptions::error("java.lang.NullPointerException", r#"Cannot invoke "java.lang.Boolean.booleanValue()" because "this.COMPRESS_OUTPUTS_PER_TAG_GROUP" is null"#))?;
            let ext = if gzip { ".fastq.gz" } else { ".fastq" };
            let mut file = IOUtil::makeFileNameSafe(&format!("{base}{}", name.replace(',', "_")));
            file.push_str(ext);
            let file = dir.join(file);
            writable(&file)?;
            files.push(file);
        }
        files.iter().map(|path| factory.open(path)).collect()
    }
    fn setupTagSplitValues(&mut self) {
        self.groups.clear();
        for (i, sequence) in self.sequence.iter().enumerate() {
            let separator = self.separators.get(i).map_or("", String::as_str);
            self.groups.push(Tags {
                sequence: split_tags(sequence),
                quality: self.quality.get(i).map(|x| split_tags(x)),
                separator,
                qual_separator: "~".repeat(separator.encode_utf16().count()),
            });
        }
    }
    pub(super) fn single_sequence(&self) -> Option<&str> {
        let [group] = self.groups.as_slice() else {
            return None;
        };
        let [tag] = group.sequence.as_slice() else {
            return None;
        };
        group.quality.is_none().then_some(*tag)
    }
    pub(super) fn writeTagRecords(
        &self,
        read: &SAMRecord,
        mate: Option<i32>,
        writers: Option<&[usize]>,
        factory: &mut Factory,
    ) -> NativeResult<()> {
        if self.sequence.is_empty() {
            return Ok(());
        }
        let h = header(read, mate)?;
        if let Some(tag) = self.single_sequence() {
            let value = Self::assertTagExists(read, tag)?;
            let id = writers.ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing tagWriters")
            })?[0];
            factory.writers[id].fields(h.as_bytes(), value.as_bytes(), None);
            return Ok(());
        }
        for (i, g) in self.groups.iter().enumerate() {
            let sequence = g
                .sequence
                .iter()
                .map(|t| Self::assertTagExists(read, t))
                .collect::<NativeResult<Vec<_>>>()?
                .join(g.separator);
            let quality = if let Some(tags) = &g.quality {
                tags.iter()
                    .map(|t| Self::assertTagExists(read, t))
                    .collect::<NativeResult<Vec<_>>>()?
                    .join(&g.qual_separator)
            } else {
                "~".repeat(sequence.encode_utf16().count())
            };
            let id = writers.ok_or_else(|| {
                exceptions::error("java.lang.NullPointerException", "missing tagWriters")
            })?[i];
            factory.writers[id].write(&FastqRecord::new(
                Some(&h),
                Some(&sequence),
                Some(""),
                Some(&quality),
            ));
        }
        Ok(())
    }
    pub(super) fn assertTagExists<'r>(r: &'r SAMRecord, tag: &str) -> NativeResult<&'r str> {
        if let Some(value) = r.getStringAttribute(tag)? {
            return Ok(value);
        }
        let name = r.tryGetReadName()?.unwrap_or("null");
        Err(
            exceptions::picard_error(format!("Record: {name} does have a value for tag: {tag}"))
                .into(),
        )
    }
    pub fn customCommandLineValidation(&self) -> Option<Vec<String>> {
        let mut errors = Vec::new();
        if !self.quality.is_empty() && self.sequence.len() != self.quality.len() {
            errors.push("QUALITY_TAG_GROUP size must be equal to SEQUENCE_TAG_GROUP or not be specified at all.");
        }
        if !self.separators.is_empty() && self.sequence.len() != self.separators.len() {
            errors.push("TAG_GROUP_SEPERATOR size must be equal to SEQUENCE_TAG_GROUP or not be specified at all.");
        }
        (!errors.is_empty()).then(|| errors.into_iter().map(str::to_owned).collect())
    }
}
fn split_tags(s: &str) -> Vec<&str> {
    let s = s.trim_matches(|c| c <= ' ');
    if s.is_empty() {
        return vec![""];
    }
    let mut parts: Vec<_> = s.split(',').collect();
    while parts.last() == Some(&"") {
        parts.pop();
    }
    parts
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn repeated_and_empty_tags_follow_java_split() {
        assert_eq!(split_tags(" AB,, CD, "), vec!["AB", "", " CD"]);
        assert_eq!(split_tags(" "), vec![""]);
        assert!(split_tags(",").is_empty());
    }
}
