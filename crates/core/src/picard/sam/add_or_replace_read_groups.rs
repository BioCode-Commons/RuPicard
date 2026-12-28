//! Port of `picard/sam/AddOrReplaceReadGroups.java` (owner: T02).

use crate::helpers::hts_records::{self as hts, AlignmentIo};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::{
    SAMReadGroupRecord, SAMTag, SAMTagValue, SamReader, SortOrder, util::Iso8601Date,
};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use std::collections::BTreeMap;

const CLASS: &str = "picard.sam.AddOrReplaceReadGroups";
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
            "The values of tags in a SAM header must adhere to the regular expression '^[ -~]+$', but the value provided for {name}, '{value}', doesn't."
        ))
    }

    pub fn customCommandLineValidation(tags: &BTreeMap<String, String>) -> Vec<String> {
        STRING_TAGS
            .iter()
            .filter_map(|&name| Self::checkTagValue(name, tags.get(name).map(String::as_str)))
            .collect()
    }

    pub fn doWork(
        input: &str,
        output: &str,
        tags: &BTreeMap<String, String>,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        let tag = |key: &str| tags.get(key).map(String::as_str);
        for name in ["RGLB", "RGPL", "RGPU", "RGSM"] {
            if tag(name).is_none() {
                return Err(format!("Missing required {name}").into());
            }
        }
        let errors = Self::customCommandLineValidation(tags);
        if !errors.is_empty() {
            return Err(errors.join("\n").into());
        }
        let order = tag("SORT_ORDER").map(SortOrder::valueOf).transpose()?;
        let date = tag("RGDT").map(Iso8601Date::new).transpose()?;
        let size = tag("RGPI").map(str::parse::<i32>).transpose()?;
        io.check_conversion(input, output)?;
        let mut reader = io.reader(input)?;
        let id = tag("RGID").unwrap_or("1");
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
        let original = reader.getFileHeader().ok_or("Missing SAM header")?;
        let mut header = original.tryClone()?;
        header.setReadGroups([group]);
        if let Some(order) = order {
            header.setSortOrder(order);
        }
        let presorted = header.getSortOrder() == original.getSortOrder();
        let mut writer = io.writer(header, presorted, output)?;
        for record in reader.iterator()? {
            let mut read = record?;
            read.setAttribute(SAMTag::RG, SAMTagValue::String(id.to_owned()))?;
            writer.addAlignment(read)?;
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

fn text<T: Transport>(clp: &mut Clp<'_, T>, key: &str) -> Result<Option<String>, Fault> {
    match hts::field(clp, CLASS, key)? {
        Value::Null => Ok(None),
        Value::Str(s) => s
            .to_string_exact()
            .map(Some)
            .ok_or_else(|| Fault::Internal(format!("invalid {key}"))),
        _ => Err(Fault::Internal(format!("expected String for {key}"))),
    }
}

fn legacy_tags<T: Transport>(clp: &mut Clp<'_, T>) -> Result<BTreeMap<String, String>, Fault> {
    let mut tags = BTreeMap::new();
    for key in STRING_TAGS {
        if let Some(v) = text(clp, key)? {
            tags.insert(key.to_owned(), v);
        }
    }
    Ok(tags)
}
impl<T: Transport> Program<T> for AddOrReplaceReadGroups {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        let errors = Self::customCommandLineValidation(&legacy_tags(clp)?);
        Ok((!errors.is_empty()).then(|| errors.iter().map(|s| Some(JavaString::of(s))).collect()))
    }
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input =
            text(clp, "INPUT")?.ok_or_else(|| Fault::InvalidInput("missing INPUT".into()))?;
        let output = hts::file(clp, CLASS, "OUTPUT")?;
        let mut tags = legacy_tags(clp)?;
        if let Value::Int(n) = hts::field(clp, CLASS, "RGPI")? {
            tags.insert("RGPI".into(), n.to_string());
        }
        if let Value::Enum { name, .. } = hts::field(clp, CLASS, "SORT_ORDER")? {
            tags.insert("SORT_ORDER".into(), name.to_string_lossy());
        }
        let io = AlignmentIo::from_clp(clp)?;
        Self::doWork(&input, &output, &tags, &io)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
    }
}
