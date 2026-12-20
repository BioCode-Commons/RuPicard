//! Port of `picard/sam/FilterSamReads.java` (owner: T03).
use crate::helpers::{
    hts_records as hts, hts_records2 as bam, hts_records3 as records, hts_sort::info,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};
use ruhtsjdk::htsjdk::samtools::{
    SAMTagValue, SamReader, SamReaderFactory, SortOrder, ValidationStringency,
    filter::{AlignedFilter, FilteringSamIterator, ReadNameFilter, SamRecordFilter, TagFilter},
    util::IOUtil,
};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, runtime};
use std::sync::Arc;

const CLASS: &str = "picard.sam.FilterSamReads";

#[derive(Default)]
pub struct FilterSamReads;

fn mode<T: Transport>(clp: &mut Clp<'_, T>) -> Result<String, Fault> {
    match hts::field(clp, CLASS, "FILTER")? {
        Value::Enum { name, .. } => Ok(name.to_string_lossy()),
        _ => Err(Fault::Internal("missing FILTER".into())),
    }
}

impl<T: Transport> Program<T> for FilterSamReads {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        // The launcher has already excluded aliases and JavaScript.
        let mode = mode(clp)?;
        let mut errors = Vec::new();
        for (key, filters) in [
            ("READ_LIST_FILE", ["includeReadList", "excludeReadList"]),
            ("TAG", ["includeTagValues", "excludeTagValues"]),
        ] {
            let field = hts::field(clp, CLASS, key)?;
            let needed = filters.contains(&mode.as_str());
            if needed && field == Value::Null {
                errors.push(Some(JavaString::of(&format!(
                    "{key} must be specified when using FILTER={mode}, but it was null."
                ))));
            } else if !needed && field != Value::Null {
                let value = runtime::to_string(clp.ch, &field)?;
                errors.push(Some(JavaString::of(&format!("{key} may only be specified when using FILTER from {}, FILTER value: {mode}, {key} value: {value}", filters.join(", ")))));
            }
        }
        if mode.ends_with("TagValues")
            && matches!(hts::field(clp, CLASS, "TAG_VALUE")?, Value::List(items) if items.is_empty())
        {
            runtime::log(
                clp.ch,
                CLASS,
                runtime::Level::Warning,
                None,
                &[Value::Str(JavaString::of(
                    "Running FilterSamReads with a Tag Filter but no TAG_VALUE argument provided.  This will recreate the original input file i.e. not filter anything",
                ))],
            )?;
            clp.ch.flush()?;
        }
        Ok((!errors.is_empty()).then_some(errors))
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let input = hts::file(clp, CLASS, "INPUT")?;
        let output = hts::file(clp, CLASS, "OUTPUT")?;
        match filter(clp, &input, &output) {
            Err(Fault::Thrown(error))
                if runtime::token_instanceof(clp.ch, error.id, "java.lang.Exception")? =>
            {
                let ch = &mut *clp.ch;
                let name = bytes::file_name(ch, &JavaString::of(&input))?;
                runtime::log(
                    ch,
                    CLASS,
                    runtime::Level::Error,
                    Some(error.id),
                    &[Value::Str(JavaString::of(&format!(
                        "Failed to filter {name}"
                    )))],
                )?;
                ch.flush()?;
                runtime::token_release(ch, error.id)?;
                // The catch deletes OUTPUT even when the failure preceded writer creation.
                let path = JavaString::of(&output);
                if runtime::file_test(ch, runtime::FileOp::Exists, &path)?
                    && std::fs::remove_file(&output).is_err()
                {
                    let absolute = runtime::file_absolute_path(ch, &path)?;
                    runtime::log(
                        ch,
                        CLASS,
                        runtime::Level::Warning,
                        None,
                        &[Value::Str(JavaString::of(&format!(
                            "Failed to delete possibly incomplete output file:{absolute}"
                        )))],
                    )?;
                    ch.flush()?;
                }
                Ok(1)
            }
            result => result,
        }
    }
}

fn filter<T: Transport>(clp: &mut Clp<'_, T>, input: &str, output: &str) -> Result<i32, Fault> {
    let opts = hts::common(clp)?;
    bytes::assert_file_is_writable(clp.ch, &JavaString::of(output))?;
    let mut reader = hts::pipeline_reader(clp.ch, input, &opts.validation_stringency)?;
    let it = reader.iterator().map_err(|e| hts::read_error(clp.ch, e))?;
    let mode = mode(clp)?;
    let include = mode.starts_with("include");
    let by_pair = mode.ends_with("Aligned");
    let filter: Box<dyn SamRecordFilter> = match mode.as_str() {
        "includeAligned" | "excludeAligned" => Box::new(AlignedFilter::new(include)),
        "includeReadList" | "excludeReadList" => {
            let path = hts::file(clp, CLASS, "READ_LIST_FILE")?;
            Box::new(
                ReadNameFilter::fromFile(path, include).map_err(|e| bam::sam_error(clp.ch, &e))?,
            )
        }
        "includeTagValues" | "excludeTagValues" => {
            let Value::Str(tag) = hts::field(clp, CLASS, "TAG")? else {
                return Err(Fault::Internal("missing TAG".into()));
            };
            let Value::List(values) = hts::field(clp, CLASS, "TAG_VALUE")? else {
                return Err(Fault::Internal("missing TAG_VALUE list".into()));
            };
            let tags = values
                .into_iter()
                .map(|v| match v {
                    Value::Str(s) => Ok(SAMTagValue::String(s.to_string_lossy())),
                    _ => Err(Fault::Internal("invalid TAG_VALUE".into())),
                })
                .collect::<Result<Vec<_>, _>>()?;
            Box::new(TagFilter::fromValuesWithIncludeReads(
                tag.to_string_lossy(),
                tags,
                include,
            ))
        }
        _ => {
            return Err(Fault::Internal(
                "unsupported FILTER reached native code".into(),
            ));
        }
    };
    // FilteringSamIterator primes its first passing record before Picard
    // reads the header again. Errors here leave no new output or writer log.
    let mut passing = FilteringSamIterator::fromReader(it, filter, by_pair)
        .map_err(|e| crate::helpers::hts_pipeline2::filter_error(clp.ch, e))?;
    let mut header = SamReaderFactory::makeDefault()
        .setValidationStringency(
            ValidationStringency::valueOf(&opts.validation_stringency).map_err(Fault::Internal)?,
        )
        .getFileHeader(input)
        .map_err(|e| hts::exception(clp.ch, e.className(), e.getMessage()))?;
    let order = header.getSortOrder();
    if let Value::Enum { name, .. } = hts::field(clp, CLASS, "SORT_ORDER")? {
        header.setSortOrder(SortOrder::valueOf(&name.to_string_lossy()).map_err(Fault::Internal)?);
    }
    let presorted = order == header.getSortOrder();
    let ch = &mut *clp.ch;
    let i = bytes::file_name(ch, &JavaString::of(input))?;
    let o = bytes::file_name(ch, &JavaString::of(output))?;
    info(
        ch,
        CLASS,
        &format!(
            "Filtering [presorted={presorted}] {i} -> OUTPUT={o} [sortorder={}]",
            header.getSortOrder().name()
        ),
    )?;
    let header = Arc::new(header);
    let mut writer = hts::writer_with_header(ch, header.clone(), output, &opts)?;
    let copied = (|| {
        let mut sorted = records::output_sorter(ch, header, &opts, presorted)?;
        let mut progress = hts::Progress::new(ch)?;
        writer.pipeline(ch, output, &opts, |ch, writer| {
            for record in passing.by_ref() {
                let rec = record.map_err(|e| crate::helpers::hts_pipeline2::filter_error(ch, e))?;
                records::add(ch, writer, output, &mut sorted, rec.clone())?;
                progress.sync_before_record(ch, writer, output)?;
                progress.record(ch, CLASS, "Written", &rec)?;
            }
            passing.close();
            records::drain(ch, writer, output, sorted)?;
            Ok(())
        })?;
        writer.close(ch, output)?;
        Ok(progress.count)
    })();
    let count = match copied {
        Ok(n) => n,
        Err(f) => {
            writer.abandon(ch)?;
            return Err(f);
        }
    };
    let n = runtime::decimal_format(ch, "#,###", count as f64)?;
    info(ch, CLASS, &format!("{n} SAMRecords written to {o}"))?;
    IOUtil::assertFileIsReadable(output)
        .map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage().into())))?;
    Ok(0)
}
