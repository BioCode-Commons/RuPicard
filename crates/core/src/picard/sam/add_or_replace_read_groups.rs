//! Port of `picard/sam/AddOrReplaceReadGroups.java` (owner: T02).

use crate::helpers::{
    hts_records::AlignmentIo,
    lifecycle::log,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::util::Iso8601Date;
use ruhtsjdk::htsjdk::samtools::{SAMReadGroupRecord, SAMTag, SAMTagValue, SamReader, SortOrder};
use std::collections::BTreeMap;

const STRING_TAGS: [&str; 11] = [
    "RGID", "RGLB", "RGPL", "RGPU", "RGSM", "RGCN", "RGDS", "RGKS", "RGFO", "RGPG", "RGPM",
];

#[derive(Default)]
pub struct AddOrReplaceReadGroups;

#[allow(non_snake_case)]
impl AddOrReplaceReadGroups {
    fn checkTagValue(name: &str, value: Option<&str>) -> Option<String> {
        let value = value?;
        if !value.is_empty() && value.bytes().all(|b| (b' '..=b'~').contains(&b)) {
            return None;
        }
        Some(format!(
            "The values of tags in a SAM header must adhere to the regular expression '^[ -~]+$',but the value provided for {name}, '{value}', doesn't."
        ))
    }

    pub fn customCommandLineValidation(tags: &BTreeMap<String, String>) -> Vec<String> {
        STRING_TAGS
            .iter()
            .filter_map(|&name| Self::checkTagValue(name, tags.get(name).map(String::as_str)))
            .collect()
    }

    /// `path` is the local file that `input` names. HTSJDK reads a URL in its own way.
    pub fn doWork(
        input: &str,
        path: &str,
        output: &str,
        tags: &BTreeMap<String, String>,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        let tag = |key: &str| tags.get(key).map(String::as_str);
        let order = tag("SORT_ORDER").map(SortOrder::valueOf).transpose()?;
        let date = tag("RGDT").map(Iso8601Date::new).transpose()?;
        let size = tag("RGPI").map(str::parse::<i32>).transpose()?;
        io.check(path, output)?;
        let mut reader = io.reader_of(input)?;
        let id = tag("RGID").unwrap_or("null");
        let mut group = SAMReadGroupRecord::new(id);
        group.setLibrary(tag("RGLB"));
        group.setPlatform(tag("RGPL"));
        group.setSample(tag("RGSM"));
        group.setPlatformUnit(tag("RGPU"));
        group.setSequencingCenter(tag("RGCN"));
        group.setDescription(tag("RGDS"));
        group.setRunDate(date);
        group.setPredictedMedianInsertSize(size);
        group.setProgramGroup(tag("RGPG"));
        group.setPlatformModel(tag("RGPM"));
        group.setKeySequence(tag("RGKS"));
        group.setFlowOrder(tag("RGFO"));
        log("AddOrReplaceReadGroups").infoLazy(|| {
            format!(
                "Created read-group ID={id} PL={} LB={} SM={}\n",
                tag("RGPL").unwrap_or("null"),
                tag("RGLB").unwrap_or("null"),
                tag("RGSM").unwrap_or("null")
            )
        });
        let original = reader.getFileHeader().ok_or("Missing SAM header")?;
        let mut header = original.tryClone()?;
        header.setReadGroups([group]);
        if let Some(order) = order {
            header.setSortOrder(order);
        }
        let presorted = header.getSortOrder() == original.getSortOrder();
        let mut writer = io.writer(header, presorted, output)?;
        let mut progress =
            progress_logger("AddOrReplaceReadGroups", 1_000_000, "Processed", "records");
        for record in reader.iterator()? {
            let mut read = record?;
            // A null attribute is removed.
            let value = tag("RGID").map(|id| SAMTagValue::String(id.to_owned()));
            read.setAttribute(SAMTag::RG, value)?;
            progress.addAndRecord(read, |r| writer.addAlignment(r))?;
        }
        let _ = reader.close();
        writer.close()?;
        Ok(())
    }
}

#[cfg(test)]
#[test]
fn read_group_validates_printable_ascii_in_picard_order() {
    let tags = BTreeMap::from([
        ("RGID".to_string(), " ~".to_string()),
        ("RGPM".to_string(), "fail\t".to_string()),
        ("RGPL".to_string(), "é".to_string()),
        ("RGLB".to_string(), String::new()),
    ]);
    let errors = AddOrReplaceReadGroups::customCommandLineValidation(&tags);
    assert_eq!(errors.len(), 3);
    for (msg, tag) in errors.iter().zip(["RGLB", "RGPL", "RGPM"]) {
        assert!(msg.contains(tag));
    }
}
