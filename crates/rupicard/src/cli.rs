//! Standalone commands. This entry point must never dispatch to the JVM.
use crate::{ARG_SCHEMA, argschema::ArgSchema, preflight, registry::TOOLS};
use rupicard_core::helpers::hts_records::AlignmentIo;
use rupicard_core::picard::sam::add_comments_to_bam::AddCommentsToBam;
use rupicard_core::picard::sam::calculate_read_group_checksum::CalculateReadGroupChecksum;
use rupicard_core::picard::sam::{
    add_oa_tag::AddOATag,
    add_or_replace_read_groups::AddOrReplaceReadGroups,
    clean_sam::CleanSam,
    fix_mate_information::FixMateInformation,
    gather_bam_files::GatherBamFiles,
    reorder_sam::ReorderSam,
    replace_sam_header::ReplaceSamHeader,
    revert_original_base_qualities_and_add_mate_cigar::RevertOriginalBaseQualitiesAndAddMateCigar,
    sam_format_converter::SamFormatConverter,
    set_nm_and_uq_tags::SetNmAndUqTags,
    set_nm_md_and_uq_tags::SetNmMdAndUqTags,
    sort_sam::{SortOrder, SortSam},
    split_sam_by_library::SplitSamByLibrary,
    split_sam_by_number_of_reads::{SplitOptions, SplitSamByNumberOfReads},
    view_sam::{Selection, ViewSam},
};
use rupicard_core::picard::util::{
    interval_list::interval_list_scatter_mode::IntervalListScatterMode,
    interval_list_tools::{Action, IntervalListTools},
    scatter_intervals_by_ns::ScatterIntervalsByNs,
};
use rupicard_core::picard::{
    cmdline::{
        command_line_program::{NativeResult, configure_native, local_path},
        command_line_syntax_translater::report_syntax,
    },
    reference::{extract_sequences::ExtractSequences, normalize_fasta::NormalizeFasta},
    sam::{
        bam_index_stats::BamIndexStats,
        build_bam_index::BuildBamIndex,
        check_terminator_block::{CheckError, CheckTerminatorBlock},
    },
};
use rupicard_core::picard::{
    sam::create_sequence_dictionary::CreateSequenceDictionary,
    util::{bed_to_interval_list::BedToIntervalList, interval_list_to_bed::IntervalListToBed},
};
use std::{collections::BTreeMap, path::Path};

use rupicard_core::picard::cmdline::picard_command_line::PicardCommandLine;

use crate::argschema::ArgDef;
use std::{collections::HashSet, fs};

#[derive(Default)]
struct Options {
    values: BTreeMap<String, Vec<String>>,
    // Program records retain the path spellings and unexpanded list arguments.
    supplied: BTreeMap<String, Vec<String>>,
    options_files: Vec<String>,
    legacy: bool,
}

struct Argument<'a> {
    field: &'a ArgDef,
    raw: String,
    from_file: bool,
}
fn lookup<'a>(fields: &[&'a ArgDef], name: &str, legacy: bool) -> Option<&'a ArgDef> {
    let matches = |alias: &str| {
        if legacy {
            name.eq_ignore_ascii_case(alias)
        } else {
            name == alias
        }
    };
    fields.iter().copied().find(|f| {
        (!legacy || !f.special) && (matches(&f.long) || f.aliases.iter().any(|a| matches(a)))
    })
}

// The legacy parser expands the file exactly where its option appears. Unknown
// fields in a shared options file are allowed, and explicit values override it.
fn legacy_arguments<'a>(
    fields: &[&'a ArgDef],
    tokens: &[String],
    files: &mut Vec<String>,
) -> NativeResult<Vec<Argument<'a>>> {
    let mut stack = vec![(
        None,
        tokens
            .iter()
            .cloned()
            .collect::<std::collections::VecDeque<_>>(),
    )];
    let mut active = HashSet::new();
    let mut result = Vec::new();
    while let Some((file, lines)) = stack.last_mut() {
        let Some(token) = lines.pop_front() else {
            if let Some(path) = file.take() {
                active.remove(&path);
            }
            stack.pop();
            continue;
        };
        let from_file = file.is_some();
        if from_file && (token.starts_with('#') || token.trim().is_empty()) {
            continue;
        }
        let (name, raw) = token
            .split_once('=')
            .ok_or_else(|| format!("Expected NAME=value, got {token:?}"))?;
        let raw = if raw.is_empty() && !from_file {
            lines.pop_front().unwrap_or_default()
        } else {
            raw.to_owned()
        };
        if name.eq_ignore_ascii_case("OPTIONS_FILE") {
            let path = fs::canonicalize(&raw)
                .map_err(|e| format!("I/O error loading OPTIONS_FILE={raw}: {e}"))?;
            if !active.insert(path.clone()) {
                return Err(format!("Recursive OPTIONS_FILE {raw}").into());
            }
            let nested = fs::read_to_string(&path)?
                .lines()
                .map(str::to_owned)
                .collect::<std::collections::VecDeque<_>>();
            files.push(raw);
            stack.push((Some(path), nested));
            continue;
        }
        let Some(field) = lookup(fields, name, true) else {
            if from_file {
                continue;
            }
            return Err(format!("Unrecognized option: {name}").into());
        };
        result.push(Argument {
            field,
            raw,
            from_file,
        });
    }
    Ok(result)
}
fn modern_arguments<'a>(fields: &[&'a ArgDef], args: &[String]) -> NativeResult<Vec<Argument<'a>>> {
    let mut tokens = args.to_vec();
    let mut loaded = HashSet::new();
    loop {
        let mut values = Vec::new();
        let mut positional = Vec::new();
        let mut rest = tokens.iter().peekable();
        while let Some(token) = rest.next() {
            let Some(name) = token.strip_prefix("--").or_else(|| token.strip_prefix('-')) else {
                positional.push(token);
                continue;
            };
            if name.contains('=') {
                return Err(
                    format!("Can't parse option name containing an embedded '=' ({name})").into(),
                );
            }
            let field = lookup(fields, name, false)
                .ok_or_else(|| format!("{token} is not a recognized option"))?;
            // A required value may itself look like an option, including --help.
            let raw = if field.flag
                && !rest.peek().is_some_and(|v| {
                    v.eq_ignore_ascii_case("true") || v.eq_ignore_ascii_case("false")
                }) {
                String::from("true")
            } else {
                rest.next()
                    .ok_or_else(|| format!("Missing value for {name}"))?
                    .clone()
            };
            values.push(Argument {
                field,
                raw,
                from_file: false,
            });
        }
        // Handle special flags before validating required arguments and before
        // opening any argument, input or output files.
        for flag in ["help", "version"] {
            let mut found = values.iter().filter(|a| a.field.long == flag);
            if let Some(arg) = found.next() {
                if found.next().is_some() {
                    return Err(format!("Duplicate {flag} option").into());
                }
                if arg.raw.eq_ignore_ascii_case("true") {
                    return Ok(values
                        .into_iter()
                        .filter(|v| {
                            v.field.long == flag || (flag == "help" && v.field.long == "showHidden")
                        })
                        .collect());
                }
            }
        }
        let mut prefix = Vec::new();
        for item in values.iter().filter(|a| a.field.long == "arguments_file") {
            if !loaded.insert(item.raw.clone()) {
                continue;
            }
            let file = fs::read_to_string(&item.raw)
                .map_err(|e| format!("I/O error loading arguments file:{}: {e}", item.raw))?;
            for line in file.lines().filter(|s| !s.starts_with('#')) {
                prefix.extend(line.split_ascii_whitespace().map(str::to_owned));
            }
        }
        if prefix.is_empty() {
            if !positional.is_empty() {
                return Err(format!("Unexpected positional arguments {positional:?}").into());
            }
            return Ok(values);
        }
        prefix.append(&mut tokens);
        tokens = prefix;
    }
}
impl Options {
    fn parse(schema: &ArgSchema, tool: &str, args: &[String]) -> NativeResult<Self> {
        let fields = schema.tool(tool);
        let legacy =
            args.iter().all(|t| !t.starts_with('-')) && args.iter().any(|t| t.contains('='));
        let mut parsed = Self {
            legacy,
            ..Self::default()
        };
        let arguments = if legacy {
            legacy_arguments(&fields, args, &mut parsed.options_files)?
        } else {
            modern_arguments(&fields, args)?
        };
        let mut explicit = HashSet::new();
        for Argument {
            field,
            raw,
            from_file,
        } in arguments
        {
            let key = &field.long;
            if !field.collection {
                if explicit.contains(key) {
                    return Err(format!("{key} may only be specified once").into());
                }
                if !from_file {
                    explicit.insert(key);
                }
                parsed.values.remove(key);
                parsed.supplied.remove(key);
            }
            if raw == "null" {
                if field.collection {
                    if !legacy && key == "INPUT" {
                        return Err("Non-null value required for INPUT".into());
                    }
                    parsed.values.remove(key);
                    parsed.supplied.insert(key.clone(), Vec::new());
                } else if field.has_default {
                    return Err(format!("Non-null value required for {key}").into());
                } else if legacy {
                    parsed.supplied.insert(key.clone(), vec![raw]);
                }
                continue;
            }
            let raw = if field.java_type == "java.lang.Integer" {
                raw.parse::<i32>()
                    .map_err(|e| format!("Invalid integer for {key}: {e}"))?
                    .to_string()
            } else if field.flag {
                raw.eq_ignore_ascii_case("true").to_string()
            } else {
                raw
            };
            let expand = !legacy
                && field.collection
                && !field.special
                && (raw.ends_with(".list") || raw.ends_with(".args"));
            if expand {
                let file =
                    fs::read_to_string(&raw).map_err(|e| format!("Cannot read list {raw}: {e}"))?;
                for line in file
                    .lines()
                    .map(str::trim)
                    .filter(|s| !s.is_empty() && !s.starts_with('#'))
                {
                    parsed.push_value(field, line)?;
                }
            } else {
                parsed.push_value(field, &raw)?;
            }
            parsed.supplied.entry(key.clone()).or_default().push(raw);
        }
        Ok(parsed)
    }
    fn push_value(&mut self, field: &ArgDef, raw: &str) -> NativeResult<()> {
        let value = if raw.is_empty() && field.java_type.ends_with("HtsPath") {
            String::from(".")
        } else if raw.starts_with("file:") && crate::argschema::is_path_type(&field.java_type) {
            local_path(raw)?
                .to_str()
                .ok_or("Non-UTF8 file name")?
                .to_owned()
        } else {
            raw.to_owned()
        };
        self.values
            .entry(field.long.clone())
            .or_default()
            .push(value);
        Ok(())
    }
    fn all(&self, key: &str) -> &[String] {
        self.values.get(key).map_or(&[], Vec::as_slice)
    }
    // Barclay prints explicitly supplied values first in declaration order.
    // The legacy parser groups collections and separates defaults by four spaces.
    fn interval_command_line(&self, schema: &ArgSchema, legacy: bool) -> NativeResult<String> {
        let mut supplied = vec![String::from("IntervalListTools")];
        supplied.extend(
            self.options_files
                .iter()
                .map(|f| format!("OPTIONS_FILE={f}")),
        );
        let mut defaults = Vec::new();
        for d in schema.tool("IntervalListTools") {
            let key = d.long.as_str();
            if let Some(values) = self.supplied.get(key) {
                let mut rendered = Vec::with_capacity(values.len());
                for value in values {
                    rendered.push(match d.java_type.as_str() {
                        "java.lang.Boolean" => value.to_ascii_lowercase(),
                        "java.lang.Integer" => value.parse::<i32>()?.to_string(),
                        _ => value.clone(),
                    });
                }
                if legacy {
                    let text = if d.collection {
                        format!("[{}]", rendered.join(", "))
                    } else {
                        rendered.remove(0)
                    };
                    supplied.push(format!("{key}={text}"));
                } else {
                    if rendered.is_empty() {
                        supplied.push(String::new());
                    }
                    for v in rendered {
                        supplied.push(format!("--{key} {v}"));
                    }
                }
            } else {
                let value = match key {
                    "PADDING" | "BREAK_BANDS_AT_MULTIPLES_OF" => "0",
                    "SCATTER_COUNT" => "1",
                    "SORT" => "true",
                    "ACTION" => "CONCAT",
                    "SUBDIVISION_MODE" => "INTERVAL_SUBDIVISION",
                    "OUTPUT_VALUE" => "NONE",
                    "VERBOSITY" => "INFO",
                    "VALIDATION_STRINGENCY" => "STRICT",
                    "COMPRESSION_LEVEL" => "5",
                    "MAX_RECORDS_IN_RAM" => "500000",
                    "help" | "version" | "showHidden" if legacy => continue,
                    _ if d.flag => "false",
                    _ => continue,
                };
                defaults.push(if legacy {
                    format!("{key}={value}")
                } else {
                    format!("--{key} {value}")
                });
            }
        }
        Ok([supplied.join(" "), defaults.join(" ")].join(if legacy { "    " } else { " " }))
    }
    fn opt(&self, key: &str) -> Option<&str> {
        self.values.get(key)?.first().map(String::as_str)
    }
    fn req(&self, key: &str) -> NativeResult<&str> {
        self.opt(key)
            .ok_or_else(|| format!("Missing required {key}").into())
    }
    fn flag(&self, key: &str, default: bool) -> bool {
        self.opt(key)
            .map_or(default, |s| s.eq_ignore_ascii_case("true"))
    }
    fn int(&self, key: &str, default: i32) -> NativeResult<i32> {
        Ok(self
            .opt(key)
            .map(str::parse)
            .transpose()?
            .unwrap_or(default))
    }
}

fn run_check(path: &str) -> NativeResult<i32> {
    preflight::check_input(
        Path::new(path),
        std::env::current_dir().ok().as_deref(),
        false,
    )
    .map_err(|e| format!("Cannot read input {path:?}: {e}"))?;
    let (status, code) = CheckTerminatorBlock::doWork(path).map_err(|err| match err {
        CheckError::Unreadable { message, .. } => message,
        CheckError::Read(e) => format!("Exception reading terminator block of file: {path}: {e}"),
    })?;
    eprintln!("{status}");
    Ok(code)
}
fn execute(tool: &str, args: &[String]) -> NativeResult<i32> {
    let schema = ArgSchema::parse(ARG_SCHEMA)?;
    report_syntax(tool, args);
    let opts = Options::parse(&schema, tool, args)?;
    // These requests finish in argument parsing, before the program creates any files.
    if opts.flag("help", false) {
        eprintln!("USAGE: {tool} [arguments]\n");
        if let Some(props) = rupicard_core::helpers::h_discover::PROGRAMS
            .iter()
            .find(|entry| entry.name == tool)
            .and_then(|entry| entry.properties)
        {
            eprintln!("{}\n", props.summary);
        }
        eprintln!("Version:3.5.0");
        for d in schema.tool(tool) {
            // The argument is accepted on the command line but annotated @Hidden.
            if tool == "BedToIntervalList"
                && d.long == "DROP_MISSING_CONTIGS"
                && !opts.flag("showHidden", false)
            {
                continue;
            }
            let mut name = format!("--{}", d.long);
            for alias in &d.aliases {
                name.push_str(&format!(", -{alias}"));
            }
            let kind = d
                .java_type
                .rsplit(['.', '$'])
                .next()
                .unwrap_or(&d.java_type);
            let repeat = if d.collection { " (repeatable)" } else { "" };
            eprintln!("{name} <{kind}>{repeat}");
        }
        return Ok(1);
    }
    if opts.flag("version", false) {
        eprintln!("Version:3.5.0");
        return Ok(1);
    }
    // CommandLineProgram.instanceMain constructs a StringHeader before starting any tool.
    if args.iter().any(|arg| arg.contains('\n')) {
        return Err("Supplied String contains illegal character '\n'.".into());
    }
    if !matches!(
        opts.opt("VERBOSITY").unwrap_or("INFO"),
        "DEBUG" | "INFO" | "WARNING" | "ERROR"
    ) {
        return Err("Invalid VERBOSITY".into());
    }
    let policy = opts.opt("VALIDATION_STRINGENCY").unwrap_or("STRICT");
    configure_native(policy, opts.int("COMPRESSION_LEVEL", 5)?)?;
    if tool == "ExtractSequences" && ExtractSequences::requiresReference() {
        opts.req("REFERENCE_SEQUENCE")?;
    }
    match tool {
        "CheckTerminatorBlock" => return run_check(opts.req("INPUT")?),
        "NormalizeFasta" => NormalizeFasta::doWork(
            opts.req("INPUT")?,
            opts.req("OUTPUT")?,
            opts.flag("TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE", false),
            opts.int("LINE_LENGTH", 100)?,
        )?,
        "ExtractSequences" => ExtractSequences::doWork(
            opts.req("INTERVAL_LIST")?,
            opts.req("OUTPUT")?,
            opts.req("REFERENCE_SEQUENCE")?,
            opts.int("LINE_LENGTH", 80)?,
        )?,
        "BuildBamIndex" => BuildBamIndex::doWork(
            opts.req("INPUT")?,
            opts.opt("OUTPUT"),
            opts.opt("REFERENCE_SEQUENCE"),
            policy,
        )?,
        "ScatterIntervalsByNs" => ScatterIntervalsByNs::doWork(
            opts.req("REFERENCE")?,
            opts.req("OUTPUT")?,
            opts.opt("OUTPUT_TYPE").unwrap_or("BOTH"),
            opts.int("MAX_TO_MERGE", 1)?,
        )?,
        "IntervalListTools" => {
            let job = IntervalListTools {
                input: opts.all("INPUT"),
                second_input: opts.all("SECOND_INPUT"),
                output: opts.opt("OUTPUT"),
                count_output: opts.opt("COUNT_OUTPUT"),
                padding: opts.int("PADDING", 0)?,
                unique: opts.flag("UNIQUE", false),
                dont_merge_abutting: opts.flag("DONT_MERGE_ABUTTING", false),
                sort: opts.flag("SORT", true),
                action: Action::parse(opts.opt("ACTION").unwrap_or("CONCAT"))?,
                comments: opts.all("COMMENT"),
                scatter_count: opts.int("SCATTER_COUNT", 1)?,
                scatter_content: opts.opt("SCATTER_CONTENT").map(str::parse).transpose()?,
                include_filtered: opts.flag("INCLUDE_FILTERED", false),
                band: opts.int("BREAK_BANDS_AT_MULTIPLES_OF", 0)?,
                mode: IntervalListScatterMode::parse(
                    opts.opt("SUBDIVISION_MODE")
                        .unwrap_or("INTERVAL_SUBDIVISION"),
                )?,
                invert: opts.flag("INVERT", false),
                output_value: opts.opt("OUTPUT_VALUE").unwrap_or("NONE"),
                command_line: opts.interval_command_line(&schema, opts.legacy)?,
            };
            job.doWork()?;
        }
        "BedToIntervalList" => BedToIntervalList::doWork(
            opts.req("INPUT")?,
            opts.req("OUTPUT")?,
            opts.req("SEQUENCE_DICTIONARY")?,
            opts.flag("SORT", true),
            opts.flag("UNIQUE", false),
            opts.flag("DROP_MISSING_CONTIGS", false),
            opts.flag("KEEP_LENGTH_ZERO_INTERVALS", false),
        )?,
        "IntervalListToBed" => IntervalListToBed::doWork(
            opts.req("INPUT")?,
            opts.req("OUTPUT")?,
            opts.flag("SORT", true),
            opts.int("SCORE", 500)?,
            &opts
                .values
                .get("TMP_DIR")
                .into_iter()
                .flatten()
                .map(std::path::PathBuf::from)
                .collect::<Vec<_>>(),
        )?,
        "CreateSequenceDictionary" => {
            let mut job = CreateSequenceDictionary::new();
            job.input = opts.req("REFERENCE")?.to_owned();
            job.output = opts.opt("OUTPUT").map(str::to_owned);
            job.uri = opts.opt("URI").map(str::to_owned);
            job.assembly = opts.opt("GENOME_ASSEMBLY").map(str::to_owned);
            job.species = opts.opt("SPECIES").map(str::to_owned);
            job.alt_names = opts.opt("ALT_NAMES").map(str::to_owned);
            job.limit = opts.int("NUM_SEQUENCES", i32::MAX)?;
            job.truncate = opts.flag("TRUNCATE_NAMES_AT_WHITESPACE", true);
            job.md5 = opts.flag("CREATE_MD5_FILE", false);
            job.doWork()?;
        }
        "CalculateReadGroupChecksum" => CalculateReadGroupChecksum::doWork(
            opts.req("INPUT")?,
            opts.opt("OUTPUT"),
            opts.opt("REFERENCE_SEQUENCE"),
        )?,
        "AddCommentsToBam" => AddCommentsToBam::doWork(
            opts.req("INPUT")?,
            opts.req("OUTPUT")?,
            opts.values.get("COMMENT").ok_or("Missing COMMENT")?,
            opts.opt("REFERENCE_SEQUENCE"),
            policy,
            opts.flag("CREATE_MD5_FILE", false),
            opts.flag("CREATE_INDEX", false),
        )?,
        "FixMateInformation"
        | "RevertOriginalBaseQualitiesAndAddMateCigar"
        | "ReorderSam"
        | "GatherBamFiles"
        | "ReplaceSamHeader"
        | "SplitSamByLibrary"
        | "SplitSamByNumberOfReads"
        | "AddOATag"
        | "SetNmMdAndUqTags"
        | "SetNmAndUqTags"
        | "ViewSam"
        | "AddOrReplaceReadGroups"
        | "CleanSam"
        | "SortSam"
        | "SamFormatConverter" => {
            let input = opts.req("INPUT")?;

            let tmp_dirs = opts.values.get("TMP_DIR").into_iter().flatten();
            for dir in tmp_dirs.clone() {
                let _ = std::fs::create_dir_all(dir);
            }
            let io = AlignmentIo {
                reference: opts.opt("REFERENCE_SEQUENCE").map(Into::into),
                policy: policy.to_owned(),
                index: opts.flag("CREATE_INDEX", false),
                md5: opts.flag("CREATE_MD5_FILE", false),
                compression: opts.int("COMPRESSION_LEVEL", 5)?,
                max_records: Some(opts.int("MAX_RECORDS_IN_RAM", 500000)?),
                tmp: tmp_dirs.last().map(Into::into),
            };
            if tool == "FixMateInformation" {
                let job = FixMateInformation {
                    assume_sorted: opts.flag("ASSUME_SORTED", false),
                    add_mate_cigar: opts.flag("ADD_MATE_CIGAR", true),
                    ignore_missing_mates: opts.flag("IGNORE_MISSING_MATES", true),
                };
                job.doWork(
                    &opts.values["INPUT"],
                    opts.opt("OUTPUT"),
                    opts.opt("SORT_ORDER"),
                    &io,
                )?;
                return Ok(0);
            }
            if tool == "RevertOriginalBaseQualitiesAndAddMateCigar" {
                let mut job = RevertOriginalBaseQualitiesAndAddMateCigar::new(
                    io,
                    opts.opt("CREATE_INDEX")
                        .map(|_| opts.flag("CREATE_INDEX", true)),
                    opts.opt("CREATE_MD5_FILE")
                        .map(|_| opts.flag("CREATE_MD5_FILE", true)),
                );
                job.restore = opts.flag("RESTORE_ORIGINAL_QUALITIES", true);
                job.limit = opts.int("MAX_RECORDS_TO_EXAMINE", 10000)?;
                job.log = matches!(opts.opt("VERBOSITY").unwrap_or("INFO"), "INFO" | "DEBUG");
                job.doWork(input, opts.req("OUTPUT")?, opts.opt("SORT_ORDER"))?;
                return Ok(0);
            }
            if tool == "SplitSamByLibrary" {
                return SplitSamByLibrary::doWork(input, opts.opt("OUTPUT").unwrap_or("."), &io);
            }
            if tool == "ViewSam" {
                let selection = Selection {
                    header_only: opts.flag("HEADER_ONLY", false),
                    records_only: opts.flag("RECORDS_ONLY", false),
                    unmapped: Selection::status(
                        opts.opt("ALIGNMENT_STATUS").unwrap_or("All"),
                        "Aligned",
                        "Unaligned",
                    )?,
                    failed: Selection::status(
                        opts.opt("PF_STATUS").unwrap_or("All"),
                        "PF",
                        "NonPF",
                    )?,
                    intervals: opts.opt("INTERVAL_LIST"),
                };
                ViewSam::doWork(input, &selection, &io)?;
                return Ok(0);
            }
            let output = opts.req("OUTPUT")?;
            match tool {
                "ReorderSam" => ReorderSam {
                    allow_incomplete_dict_concordance: opts
                        .flag("ALLOW_INCOMPLETE_DICT_CONCORDANCE", false),
                    allow_contig_length_discordance: opts
                        .flag("ALLOW_CONTIG_LENGTH_DISCORDANCE", false),
                    log_dictionaries: matches!(
                        opts.opt("VERBOSITY").unwrap_or("INFO"),
                        "DEBUG" | "INFO"
                    ),
                }
                .doWork(input, opts.req("SEQUENCE_DICTIONARY")?, output, &io)?,
                "GatherBamFiles" => GatherBamFiles::doWork(&opts.values["INPUT"], output, &io)?,
                "ReplaceSamHeader" => {
                    ReplaceSamHeader::doWork(input, opts.req("HEADER")?, output, &io)?
                }
                "SplitSamByNumberOfReads" => {
                    if opts.opt("SPLIT_TO_N_READS").is_some()
                        && opts.opt("SPLIT_TO_N_FILES").is_some()
                    {
                        return Err(
                            "SPLIT_TO_N_READS and SPLIT_TO_N_FILES cannot be used together".into(),
                        );
                    }
                    let split = SplitOptions {
                        files: opts.int("SPLIT_TO_N_FILES", 0)?,
                        reads: opts.int("SPLIT_TO_N_READS", 0)?,
                        total: opts
                            .opt("TOTAL_READS_IN_INPUT")
                            .map(str::parse)
                            .transpose()?
                            .unwrap_or(0),
                        prefix: opts.opt("OUT_PREFIX").unwrap_or("shard"),
                    };
                    SplitSamByNumberOfReads::doWork(input, output, split, &io)?;
                }
                "AddOATag" => AddOATag::doWork(input, output, opts.opt("INTERVAL_LIST"), &io)?,
                "SetNmMdAndUqTags" | "SetNmAndUqTags" => {
                    if SetNmMdAndUqTags::requiresReference() && io.reference.is_none() {
                        return Err("REFERENCE_SEQUENCE is required".into());
                    }
                    let fix = if tool == "SetNmAndUqTags" {
                        SetNmAndUqTags::doWork
                    } else {
                        SetNmMdAndUqTags::doWork
                    };
                    fix(
                        input,
                        output,
                        &io,
                        opts.flag("IS_BISULFITE_SEQUENCE", false),
                        opts.flag("SET_ONLY_UQ", false),
                    )?;
                }
                "AddOrReplaceReadGroups" => {
                    let tags = opts
                        .values
                        .iter()
                        .filter(|(k, _)| k.starts_with("RG") || k.as_str() == "SORT_ORDER")
                        .filter_map(|(k, v)| v.first().map(|s| (k.clone(), s.clone())))
                        .collect();
                    AddOrReplaceReadGroups::doWork(input, output, &tags, &io)?;
                }
                "CleanSam" => CleanSam::doWork(input, output, &io)?,
                "SortSam" => {
                    SortSam::doWork(input, output, SortOrder::new(opts.req("SORT_ORDER")?)?, &io)?
                }
                _ => SamFormatConverter::doWork(input, output, &io)?,
            }
        }
        "BamIndexStats" => BamIndexStats::doWork(opts.req("INPUT")?)?,
        _ => return Err(format!("Unsupported standalone command {tool}").into()),
    }
    Ok(0)
}
/// Runs the native binary and returns the process exit code.
pub fn run(args: impl Iterator<Item = String>) -> i32 {
    let args: Vec<String> = args.collect();
    if matches!(args.as_slice(),[flag] if flag=="--list-tools") {
        for tool in TOOLS {
            println!("{}\t{}", tool.name, tool.route.as_str());
        }
        return 0;
    }
    PicardCommandLine::main(&args, |name, rest| {
        let tool = crate::tool::find(TOOLS, name)
            .ok_or_else(|| format!("Missing registry entry for {name}"))?;
        if tool.route != crate::tool::Route::Native {
            eprintln!("{name}: standalone Rust implementation is pending");
            return Ok(69);
        }
        execute(name, rest).map_err(|err| format!("{name}: {err}").into())
    })
    .unwrap_or_else(|e| {
        eprintln!("{e}");
        1
    })
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn registry_matches_program_properties() {
        use rupicard_core::helpers::h_discover::PROGRAMS;
        assert_eq!(PROGRAMS.len(), TOOLS.len());
        for p in PROGRAMS {
            let tool = crate::tool::find(TOOLS, p.name).unwrap();
            assert_eq!(tool.group, p.properties.unwrap().group);
            if tool.route == crate::tool::Route::Native {
                let result = execute(tool.name, &[]).unwrap_err();
                assert!(
                    !result
                        .to_string()
                        .contains("Unsupported standalone command"),
                    "{}",
                    tool.name
                );
            }
        }
    }
    fn options(tool: &str, args: &[&str]) -> NativeResult<Options> {
        Options::parse(
            &ArgSchema::parse(ARG_SCHEMA)?,
            tool,
            &args.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
        )
    }
    #[test]
    fn same_input() {
        for args in [
            &["I=a=b"][..],
            &["--INPUT", "a=b"],
            &["-I", "a=b"],
            &["input=a=b"],
        ] {
            assert_eq!(
                options("NormalizeFasta", args)
                    .unwrap()
                    .req("INPUT")
                    .unwrap(),
                "a=b"
            );
        }
    }
    #[test]
    fn scalar_alias_conflicts() {
        assert!(options("BuildBamIndex", &["-I", "a", "--INPUT", "b"]).is_err());
        assert!(options("ExtractSequences", &["I=a"]).is_err());
    }
    #[test]
    fn no_newline_in_command_header() {
        let args = [
            "-I",
            "absent.bam",
            "-O",
            "output.bam",
            "-C",
            "first\nsecond",
        ]
        .map(str::to_owned);
        let err = execute("AddCommentsToBam", &args).unwrap_err().to_string();
        assert_eq!(err, "Supplied String contains illegal character '\n'.");
    }
    #[test]
    fn flags_do_not_intercept_values() {
        let hidden = options("BedToIntervalList", &["--showHidden", "--help"]).unwrap();
        assert!(hidden.flag("showHidden", false) && hidden.flag("help", false));
        let command = "IntervalListTools";
        let values = options(
            command,
            &["-I", "reads", "--COMMENT", "--version", "--help", "false"],
        )
        .unwrap();
        assert_eq!(values.opt("COMMENT"), Some("--version"));
        assert!(!values.flag("help", true));
        assert!(!values.flag("version", false));
        assert!(
            options(command, &["--version", "--arguments_file", "absent"])
                .unwrap()
                .flag("version", false)
        );
        assert!(
            options(command, &["--help", "n"])
                .unwrap()
                .flag("help", false)
        );
        assert!(options(command, &["--INPUT=reads"]).is_err());
        assert!(options(command, &["-I", "reads", "O=out"]).is_err());
        assert!(options(command, &["I=reads", "-O", "out"]).is_err());
        assert!(options(command, &["VERSION=true"]).is_err());
        assert!(options(command, &["--UNIQUE", "no"]).is_err());
        assert!(
            !options(command, &["UNIQUE=no"])
                .unwrap()
                .flag("UNIQUE", true)
        );
    }
    #[test]
    fn null_resets_collections_and_empty_comments_are_values() {
        let tool = "IntervalListTools";
        for args in [
            &["I=x", "COMMENT=a", "COMMENT=null", "COMMENT=b"][..],
            &[
                "-I",
                "x",
                "--COMMENT",
                "a",
                "--COMMENT",
                "null",
                "--COMMENT",
                "b",
            ],
        ] {
            let parsed = options(tool, args).unwrap();
            assert_eq!(parsed.all("COMMENT"), ["b"]);
        }
        assert_eq!(
            options(tool, &["I=x", "COMMENT="]).unwrap().all("COMMENT"),
            [""]
        );
        assert!(options(tool, &["-I", "a", "-I", "null", "-I", "b"]).is_err());
        assert!(options(tool, &["PADDING=2147483648"]).is_err());
    }
    #[test]
    fn argument_files_and_list_names() {
        use std::fs;
        let root = std::env::temp_dir().join(format!(
            "rupicard-arg-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        fs::create_dir(&root).unwrap();
        let listing = root.join("in.list");
        let modern = root.join("params.txt");
        let old = root.join("legacy.txt");
        fs::write(&listing, "# names\n first \nsecond with spaces\n").unwrap();
        fs::write(
            &modern,
            format!(
                "--arguments_file {}\n-I {}\n--COMMENT first\n-O output\n",
                modern.display(),
                listing.display()
            ),
        )
        .unwrap();
        fs::write(&old, "I=input\nOTHER=value\nO=original\n").unwrap();
        let tool = "IntervalListTools";
        let shown = modern.to_str().unwrap();
        let parsed = options(tool, &["--arguments_file", shown, "--COMMENT", "last"]).unwrap();
        assert_eq!(parsed.all("INPUT"), ["first", "second with spaces"]);
        assert_eq!(parsed.all("COMMENT"), ["first", "last"]);
        let header = parsed
            .interval_command_line(&ArgSchema::parse(ARG_SCHEMA).unwrap(), false)
            .unwrap();
        assert!(header.contains(listing.to_str().unwrap()));
        assert!(!header.contains("second with spaces"));
        assert!(options(tool, &["--arguments_file", shown, "-O", "another"]).is_err());
        let legacy = format!("OPTIONS_FILE={}", old.display());
        assert_eq!(
            options(tool, &[&legacy, "O=another"])
                .unwrap()
                .opt("OUTPUT"),
            Some("another")
        );
        assert!(options(tool, &["O=another", &legacy]).is_err());
        fs::remove_dir_all(root).unwrap();
    }
    #[test]
    fn negative_value_and_flag() {
        let o = options(
            "NormalizeFasta",
            &[
                "--TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE",
                "--LINE_LENGTH",
                "-8",
            ],
        )
        .unwrap();
        assert!(o.flag("TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE", false));
        assert_eq!(o.int("LINE_LENGTH", 100).unwrap(), -8);
    }
}
