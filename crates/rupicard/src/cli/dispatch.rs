//! Entry point: selects a command, parses its arguments and runs it.

use crate::cli::command::{Command, Values};
use crate::cli::nulls;
use crate::cli::tools;
use crate::registry::TOOLS;
use rupicard_barclay::command_line_parsers::CommandLineParser;
use rupicard_core::helpers::arguments::Arguments;
use rupicard_core::helpers::h_discover::PROGRAMS;
use rupicard_core::helpers::{
    exceptions::unchecked,
    jvm_heap,
    lifecycle::{err_println, system_out},
    strings::decode_utf8,
    threads,
    uncaught::describe,
    work_memory,
};
use rupicard_core::picard::cmdline::command_line_program::{
    CommandLineProgram, NativeProgram, NativeResult, ParserSession, SharedFiles,
};
use rupicard_core::picard::cmdline::picard_command_line::PicardCommandLine;
use std::{ffi::OsString, io::Write};

struct CliProgram {
    tool: &'static str,
    /// An error of binding is Java's exception at the first use of the argument.
    command: NativeResult<Box<dyn Command>>,
    arguments: Option<Values>,
}

impl CliProgram {
    fn new(tool: &'static str) -> Self {
        Self {
            tool,
            command: Err("Command is not bound".into()),
            arguments: None,
        }
    }

    fn values(&self, parser: &dyn CommandLineParser) -> Values {
        Box::leak(Box::new(
            Arguments::new(parser).with_null_errors(nulls::exceptions(self.tool)),
        ))
    }
}

#[allow(non_snake_case)]
impl NativeProgram for CliProgram {
    fn bind(
        &mut self,
        parser: &dyn CommandLineParser,
        _state: &CommandLineProgram,
    ) -> NativeResult<()> {
        threads::request_from_options(parser);
        let values = self.values(parser);
        self.command = bind(self.tool, values);
        self.arguments = Some(values);
        Ok(())
    }
    fn customCommandLineValidation(
        &mut self,
        _state: &CommandLineProgram,
    ) -> NativeResult<Option<Vec<String>>> {
        match &mut self.command {
            Ok(command) => command.customCommandLineValidation(),
            Err(_) => Ok(None),
        }
    }
    fn doWork(&mut self, state: &CommandLineProgram) -> NativeResult<i32> {
        let arguments = self.arguments.ok_or("Command is not bound")?;
        arguments.start_work()?;
        let shared = SharedFiles::new(arguments.file_names());
        let command = std::mem::replace(&mut self.command, Err("Command has already run".into()))?;
        let result = command.doWork(state);
        shared.warn_if_written();
        result
    }
}

fn execute(tool: &str, args: &[String]) -> NativeResult<i32> {
    let class = PROGRAMS.iter().find(|program| program.name == tool);
    let class = class.ok_or_else(|| format!("Missing class of {tool}"))?;
    let tool = class.name;
    let mut program = CliProgram::new(tool);
    let name = format!("{}.{tool}", class.package);
    let mut state = CommandLineProgram::new(name, &program, ParserSession::environment());
    state.instanceMain(&mut program, args)
}

/// Binds a command in the module of its Java package.
fn bind(tool: &'static str, a: Values) -> NativeResult<Box<dyn Command>> {
    let entry = crate::tool::find(TOOLS, tool);
    let path = entry.map_or("", |entry| entry.java_path);
    let bind = match path.split('/').next().unwrap_or_default() {
        "analysis" => tools::analysis::bind,
        "annotation" => tools::annotation::bind,
        "arrays" => tools::arrays::bind,
        "fastq" => tools::fastq::bind,
        "fingerprint" => tools::fingerprint::bind,
        "illumina" => tools::illumina::bind,
        "reference" => tools::reference::bind,
        "sam" if path.starts_with("sam/markduplicates/") => tools::markduplicates::bind,
        "sam" => tools::sam::bind,
        "util" => tools::util::bind,
        "vcf" => tools::vcf::bind,
        _ => return Err(format!("Missing registry entry for {tool}").into()),
    };
    bind(tool, a)
}

/// An argument as Java's launcher passes it to `main` under a UTF-8 locale: malformed bytes become
/// U+FFFD, also in the names of files.
fn decode_argument(argument: OsString) -> String {
    argument
        .into_string()
        .unwrap_or_else(|raw| decode_utf8(raw.as_encoded_bytes()).into_owned())
}

/// Runs the native binary with the arguments of the process and returns its exit code.
pub fn run_os(args: impl Iterator<Item = OsString>) -> i32 {
    run(args.map(decode_argument))
}

/// Runs the native binary and returns the process exit code.
pub fn run(args: impl Iterator<Item = String>) -> i32 {
    let args: Vec<String> = args.collect();
    if matches!(args.as_slice(),[flag] if flag=="--list-tools") {
        for tool in TOOLS {
            let _ = writeln!(system_out(), "{}", tool.name);
        }
        return 0;
    }
    let checked = jvm_heap::check()
        .and_then(|()| work_memory::check())
        .and_then(|()| threads::start());
    if let Err(message) = checked {
        err_println!("{message}");
        return 1;
    }
    jvm_heap::limit_stated_sizes();
    PicardCommandLine::main(&args, execute).unwrap_or_else(|e| {
        // `doWork` declares no `IOException`, so Picard wraps it before, nearly always in this class.
        let e = unchecked("htsjdk.samtools.util.RuntimeIOException", e);
        err_println!("Exception in thread \"main\" {}", describe(&*e));
        1
    })
}

/// Stop before TMP_DIR setup and capture the diagnostic from either parser.
#[cfg(test)]
pub(super) fn parse(tool: &'static str, args: &[&str]) -> Result<Values, String> {
    let program = CliProgram::new(tool);
    let mut state = CommandLineProgram::new(tool, &program, ParserSession::default());
    let args = args.iter().copied().map(String::from).collect::<Vec<_>>();
    let parser = state.getCommandLineParserForArgs(&args).unwrap();
    let mut said = Vec::new();
    match parser.parseArguments(&mut said, &args) {
        Ok(true) => Ok(program.values(parser)),
        Ok(false) => Err(String::from_utf8(said).unwrap()),
        Err(e) => Err(e.getMessage().unwrap().to_string_lossy().to_string()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::commands::HISEQ_COMMAND;
    use std::{
        fs,
        path::{Path, PathBuf},
        sync::{Mutex, PoisonError},
    };

    /// A command sets the default VALIDATION_STRINGENCY of the process, as in Java, so the tests
    /// run one command at a time.
    fn run(tool: &str, args: &[String]) -> NativeResult<i32> {
        static ONE: Mutex<()> = Mutex::new(());
        let _one = ONE.lock().unwrap_or_else(PoisonError::into_inner);
        execute(tool, args)
    }
    #[test]
    fn argument_decoding_matches_java_utf8_replacements() {
        use std::os::unix::ffi::OsStringExt;
        let decode = |s: &[u8]| decode_argument(OsString::from_vec(s.to_vec()));
        assert_eq!(decode(b"caf\xe9"), "caf\u{fffd}");
        assert_eq!(decode(b"z\xed\xa0\x80y"), "z\u{fffd}y");
        assert_eq!(decode("café".as_bytes()), "café");
        assert_eq!(decode(b"\xe0\x80\x80"), "\u{fffd}\u{fffd}\u{fffd}");
    }
    #[test]
    fn every_command_has_a_class_and_arguments() {
        assert_eq!(PROGRAMS.len(), TOOLS.len());
        for program in PROGRAMS {
            let tool = crate::tool::find(TOOLS, program.name).unwrap();
            assert_eq!(tool.group, program.properties.unwrap().group);
            // The usage is printed, and nothing runs.
            assert_eq!(run(tool.name, &["--help".to_owned()]).unwrap(), 1);
        }
    }
    /// Every command starts with its required arguments, which name files that do not exist. A
    /// missing arm or argument name would panic or be reported as unsupported.
    #[test]
    fn every_command_reaches_its_work() {
        use rupicard_barclay::command_line_parsers::{FieldClass, FieldValue};
        use rupicard_core::helpers::args_schema::caller_arguments;
        let root = std::env::temp_dir().join(format!("rupicard-dispatch-{}", std::process::id()));
        for program in PROGRAMS {
            let caller = caller_arguments(program.name).unwrap();
            let mut args = vec!["--QUIET".to_owned(), "true".to_owned()];
            let mut taken: Vec<String> = Vec::new();
            for (argument, field) in &caller.arguments {
                let empty = match &field.value {
                    FieldValue::Scalar(value) => value.is_none(),
                    FieldValue::Collection(_) => field.elements().is_none_or(|c| c.size() == 0),
                };
                let excluded = argument
                    .mutex
                    .iter()
                    .any(|name| taken.contains(&name.to_string()));
                if argument.optional || !empty || excluded {
                    continue;
                }
                let name = field.name.to_string();
                let value = match &field.class {
                    FieldClass::Integer | FieldClass::Long => "1".to_owned(),
                    FieldClass::Float | FieldClass::Double => "0.5".to_owned(),
                    FieldClass::Boolean => "true".to_owned(),
                    FieldClass::Enum(class) => class.constants[0].name.to_string(),
                    FieldClass::Other(class, _) if class == "ReadStructure" => "4T".to_owned(),
                    _ => root.join(&name).display().to_string(),
                };
                args.extend([format!("--{name}"), value]);
                taken.extend([name, argument.shortName.to_string()]);
            }
            match program.name {
                "CompareSAMs" => {
                    args.extend(["a", "b"].map(|f| root.join(f).display().to_string()))
                }
                // It would wait for the standard input.
                "FifoBuffer" => args.extend(["--BUFFER_SIZE", "-1"].map(str::to_owned)),
                _ => {}
            }
            // A command may report a missing file itself and return its status.
            if let Err(error) = run(program.name, &args) {
                let text = error.to_string();
                assert!(!text.contains("Unsupported"), "{}: {text}", program.name);
            }
        }
        let _ = std::fs::remove_dir_all(root);
    }
    /// Observed with Picard: the header of the metrics file is made before the command starts.
    #[test]
    fn no_newline_in_command_header() {
        let args = [
            "-I",
            "absent.bam",
            "-O",
            "output.bam",
            "-C",
            "first\nsecond",
        ];
        let error = run("AddCommentsToBam", &args.map(str::to_owned)).unwrap_err();
        assert_eq!(
            error.to_string(),
            "java.lang.IllegalArgumentException: Supplied String contains illegal character '\n'."
        );
    }
    /// Runs a command with arguments that are separated by single spaces, in which `@/` is `dir`.
    fn status(tool: &str, args: &str, dir: &Path) -> Result<i32, String> {
        let args = format!("--QUIET true --VALIDATION_STRINGENCY SILENT {args}");
        let args = args.replace("@/", &format!("{}/", dir.display()));
        let args: Vec<_> = args.split_whitespace().map(str::to_owned).collect();
        run(tool, &args).map_err(|e| describe(&*e))
    }
    /// A new directory with a file `in.sam` of one record, a reference and a variant.
    fn small_files(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("rupicard-{name}-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        let head = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:60\n";
        let sam = "@RG\tID:g\tSM:s\tLB:l\tPL:ILLUMINA\n\
            r\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:g\n";
        let vcf = "##fileformat=VCFv4.2\n##contig=<ID=c,length=60>\n\
            ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
            ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">\n\
            #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n\
            c\t2\t.\tC\tG\t99\tPASS\t.\tGT:GQ\t0/1:99\n";
        for (file, text) in [
            ("in.sam", format!("{head}{sam}")),
            ("ref.fa", format!(">c\n{}\n", "ACGT".repeat(15))),
            ("ref.fa.fai", "c\t60\t3\t60\t61\n".to_owned()),
            ("ref.dict", head.to_owned()),
            ("in.vcf", vcf.to_owned()),
        ] {
            fs::write(dir.join(file), text).unwrap();
        }
        dir
    }
    fn refused() -> Result<i32, String> {
        let class = "java.lang.IllegalArgumentException";
        Err(format!(
            "{class}: Input and output cannot be the same file."
        ))
    }
    /// Observed with Picard. SILENT accepts the record, and the command fails when it decodes it.
    /// `bases_and_qualities_beyond_the_end_of_a_record_fail` has the commands that need R.
    #[test]
    fn a_record_with_wrong_lengths_ends_the_command() {
        let dir = small_files("damaged-record");
        let single = fs::read_to_string(dir.join("in.sam")).unwrap();
        let (head, _) = single.split_once("r\t0").unwrap();
        let pair = "r\t99\tc\t1\t60\t4M\t=\t1\t4\tACGT\tIIII\tRG:Z:g\n\
            r\t147\tc\t1\t60\t4M\t=\t1\t-4\tACGT\tIIII\tRG:Z:g\n";
        fs::write(dir.join("pair.sam"), format!("{head}{pair}")).unwrap();
        // The block is not compressed, so the records stand in the file as they are.
        for (tool, args) in [
            (
                "SamFormatConverter",
                "-I @/in.sam -O @/one.bam --COMPRESSION_LEVEL 0",
            ),
            (
                "SamFormatConverter",
                "-I @/pair.sam -O @/two.bam --COMPRESSION_LEVEL 0",
            ),
            ("BuildBamIndex", "-I @/one.bam -O @/bad.bam.bai"),
            (
                "VcfFormatConverter",
                "-I @/in.vcf -O @/v.vcf --REQUIRE_INDEX false --CREATE_INDEX true",
            ),
        ] {
            assert_eq!(status(tool, args, &dir), Ok(0), "{tool}");
        }
        let [one, two] = ["one.bam", "two.bam"].map(|file| {
            let bytes = fs::read(dir.join(file)).unwrap();
            let name = bytes.windows(3).position(|w| w == b"r\0\x40").unwrap();
            (bytes, name)
        });
        // The number of bytes before the name, and the value there.
        let bases = |n: i32| (16, n.to_le_bytes().to_vec());
        let (more, fewer) = (bases(5000), bases(-5));
        let operators = (20, vec![40, 0]);
        let (no_name, name_length) = ((24, vec![0]), (24, vec![1]));
        let negative = "java.lang.NegativeArraySizeException: -5";
        let index = "java.lang.IndexOutOfBoundsException";
        let array = "java.lang.ArrayIndexOutOfBoundsException";
        let base = &format!("{array}: Index 17 out of bounds for length 17");
        let quality =
            &format!("{array}: arraycopy: last source index 7506 out of bounds for byte[17]");
        let text = "java.lang.StringIndexOutOfBoundsException: offset 0, count -1, length 17";
        let tag = "htsjdk.samtools.SAMFormatException: Unrecognized tag type: G";
        let wgs = "-O @/m -R @/ref.fa --COUNT_UNPAIRED true";
        let fast = &format!("{wgs} --USE_FAST_ALGORITHM true");
        let tags = "-O @/o.bam -R @/ref.fa";
        let variant = "-O @/m -V @/v.vcf";
        let errors = &format!("{variant} -R @/ref.fa");
        let overlaps = &format!("{errors} --ERROR_METRICS null --ERROR_METRICS OVERLAPPING_ERROR");
        let bfq = "--ANALYSIS_DIR @/ --OUTPUT_FILE_PREFIX o --PAIRED_RUN true";
        let plain = "-O @/m --USE_ORIGINAL_QUALITIES false";
        for (tool, args, (good, name), (before, value), expected) in [
            ("CollectWgsMetrics", wgs, &one, &fewer, negative),
            ("CollectWgsMetrics", fast, &one, &more, quality),
            ("SetNmMdAndUqTags", tags, &one, &more, base),
            ("SetNmMdAndUqTags", tags, &one, &fewer, negative),
            ("AddOATag", "-O @/o.bam", &one, &name_length, tag),
            ("BuildBamIndex", "-O @/o.bai", &one, &operators, index),
            ("CollectSamErrorMetrics", errors, &one, &operators, index),
            ("CollectSamErrorMetrics", overlaps, &two, &no_name, text),
            (
                "CollectIndependentReplicateMetrics",
                variant,
                &one,
                &operators,
                index,
            ),
            (
                "CollectQualityYieldMetricsSNVQ",
                "-O @/m",
                &one,
                &more,
                quality,
            ),
            ("CollectQualityYieldMetrics", plain, &one, &more, quality),
            ("EstimateLibraryComplexity", "-O @/m", &two, &more, base),
            ("BamToBfq", bfq, &two, &no_name, text),
        ] {
            let mut bytes = good.clone();
            bytes[name - before..][..value.len()].copy_from_slice(value);
            fs::write(dir.join("bad.bam"), bytes).unwrap();
            let failure = status(tool, &format!("-I @/bad.bam {args}"), &dir);
            assert_eq!(failure, Err(expected.to_owned()), "{tool} {args}");
        }
        fs::remove_dir_all(dir).unwrap();
    }
    /// Observed with Picard.
    #[test]
    fn a_flow_based_read_without_its_matrix_ends_the_command() {
        let dir = small_files("flow-matrix");
        let sam = fs::read_to_string(dir.join("in.sam")).unwrap();
        let sam = sam.replace("PL:ILLUMINA", "PL:ULTIMA\tFO:TGCA\tmc:12");
        fs::write(dir.join("in.sam"), sam).unwrap();
        let missing = "picard.PicardException: read missing flow matrix attribute: tp";
        assert_eq!(
            status("CollectQualityYieldMetricsFlow", "-I @/in.sam -O @/m", &dir),
            Err(missing.to_owned())
        );
        fs::remove_dir_all(dir).unwrap();
    }
    /// Observed with Picard. Characters are counted when the name of the temporary file is cut, but
    /// the file system counts bytes. The input is then renamed to its name with `.old`.
    #[test]
    fn fix_mate_information_with_long_names() {
        let dir = small_files("long-names");
        let failure = format!(
            "htsjdk.samtools.util.RuntimeIOException: Could not create tmp file in {}",
            dir.display()
        );
        for (name, result) in [
            ("l".repeat(247), Ok(0)),
            ("l".repeat(248), Ok(1)),
            ("l".repeat(251), Ok(1)),
            ("é".repeat(105), Ok(0)),
            ("é".repeat(110), Err(&failure)),
            ("l".to_owned() + &"é".repeat(125), Err(&failure)),
        ] {
            let file = format!("{name}.sam");
            fs::copy(dir.join("in.sam"), dir.join(&file)).unwrap();
            let status = status("FixMateInformation", &format!("-I @/{file}"), &dir);
            assert_eq!(status.as_ref(), result.as_ref().map_err(|e| *e), "{file}");
            fs::remove_file(dir.join(file)).unwrap();
        }
        // No temporary file is left.
        assert_eq!(fs::read_dir(&dir).unwrap().count(), 5);
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn an_index_cannot_replace_an_input_that_is_still_read() {
        let dir = small_files("index-input");
        let input = dir.join("in.sam");
        let before = fs::read(&input).unwrap();
        fs::hard_link(&input, dir.join("out.bai")).unwrap();
        for (tool, option) in [
            ("MergeSamFiles", ""),
            ("MergeSamFiles", "--USE_THREADING true"),
            ("GatherBamFiles", ""),
        ] {
            let args = format!("-I @/in.sam -O @/out.bam --CREATE_INDEX true {option}");
            assert_eq!(status(tool, &args, &dir), refused(), "{tool} {option}");
            assert_eq!(fs::read(&input).unwrap(), before);
            assert!(!dir.join("out.bam").exists());
        }
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn an_output_cannot_replace_a_later_file_of_a_run_of_fastqs() {
        let dir = small_files("sequential");
        let data = "@r\nACGT\n+\nIIII\n";
        for name in ["a_001.fq", "a_002.fq", "b_001.fq", "b_002.fq"] {
            fs::write(dir.join(name), data).unwrap();
        }
        let run = "-F1 @/a_001.fq -F2 @/b_001.fq --USE_SEQUENTIAL_FASTQS true -SM s";
        for name in ["a_002.fq", "b_002.fq"] {
            let link = dir.join("out.bam");
            std::os::unix::fs::symlink(name, &link).unwrap();
            for output in [name, "out.bam"] {
                let args = format!("{run} -O @/{output}");
                assert_eq!(status("FastqToSam", &args, &dir), refused(), "{output}");
                assert_eq!(fs::read_to_string(dir.join(name)).unwrap(), data);
            }
            fs::remove_file(link).unwrap();
        }
        let args = format!("{run} -O @/out.sam");
        assert_eq!(status("FastqToSam", &args, &dir), Ok(0));
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn hiseq_checks_required_fields_before_temporary_directory_setup() {
        let tmp = std::env::temp_dir().join(format!("unused-hiseq-{}", std::process::id()));
        let path = tmp.to_str().unwrap();
        let legacy = format!("TMP_DIR={path}");
        for (args, expected) in [
            (
                ["B=absent", "O=out", &legacy, "N_CYCLES=-1"],
                "ERROR: Option 'LANE' is required.",
            ),
            (
                ["--OUTPUT", "out", "--TMP_DIR", path],
                "Argument BASECALLS_DIR was missing: Argument 'BASECALLS_DIR' is required",
            ),
        ] {
            let error = parse(HISEQ_COMMAND, &args).err().unwrap();
            assert_eq!(error.lines().next(), Some(expected));
            assert_eq!(run(HISEQ_COMMAND, &args.map(String::from)).unwrap(), 1);
            assert!(!tmp.exists());
        }
    }

    #[test]
    fn hiseq_validation_precedes_header_and_compression_setup() {
        let args = [
            "B=bad\npath",
            "O=out",
            "L=1",
            "P=2",
            "N_CYCLES=-1",
            "COMPRESSION_LEVEL=10",
        ];
        let values = parse(HISEQ_COMMAND, &args).unwrap();
        let mut command = bind(HISEQ_COMMAND, values).unwrap();
        assert_eq!(
            command.customCommandLineValidation().unwrap().unwrap(),
            [
                "Number of Cycles to look at must be greater than 0",
                "PROB_EXPLICIT_READS must be a probability, i.e., 0 <= PROB_EXPLICIT_READS <= 1",
            ]
        );
        // Reaching either StringHeader or the compression setter throws instead.
        assert_eq!(run(HISEQ_COMMAND, &args.map(String::from)).unwrap(), 1);
    }

    /// Observed with Picard. The older parser accepts a missing enum value and a missing list whose
    /// field has an initial value.
    #[test]
    fn required_options_follow_picard_parser_selection() {
        let refused = |tool, args: &[&str], name: &str| {
            let said = parse(tool, args).err().unwrap();
            let first = said.trim_start().lines().next().unwrap_or_default();
            assert!(first.contains(name), "{tool} {args:?}: {said}");
        };
        for (tool, name) in [
            ("AccumulateVariantCallingMetrics", "INPUT"),
            ("MakeVcfSampleNameMap", "INPUT"),
            ("VcfToAdpc", "VCF"),
        ] {
            refused(tool, &["-O", "out"], name);
            assert!(parse(tool, &["--help"]).is_err());
        }
        for tool in ["AccumulateVariantCallingMetrics", "MakeVcfSampleNameMap"] {
            refused(tool, &["O=out"], "INPUT");
        }
        refused("ViewSam", &["-I", "input"], "ALIGNMENT_STATUS");
        let one = ["--INPUT", "input", "--ALIGNMENT_STATUS", "All"];
        refused("ViewSam", &one, "PF_STATUS");
        assert!(parse("ViewSam", &["I=input"]).is_ok());
        assert!(parse("VcfToAdpc", &["O=out", "SF=samples", "NMF=count"]).is_ok());
    }

    /// Observed with Picard. USE_JDK_INFLATER only leaves out the choice of the other inflater, so an
    /// earlier command of the process decides. The JDK's inflater accepts a block whose length is one
    /// more than its data.
    #[test]
    fn an_inflater_stays_for_the_later_commands_of_a_process() {
        let dir = small_files("inflater");
        let one = "SamFormatConverter -I @/in.sam -O @/good.bam --COMPRESSION_LEVEL 0";
        let (tool, args) = one.split_once(' ').unwrap();
        assert_eq!(status(tool, args, &dir), Ok(0));
        let mut bytes = fs::read(dir.join("good.bam")).unwrap();
        // The length stands before the empty block at the end.
        let length = bytes.len() - 28 - 4;
        bytes[length] += 1;
        fs::write(dir.join("bad.bam"), bytes).unwrap();
        let view = |jdk| {
            let options =
                format!("--ALIGNMENT_STATUS All --PF_STATUS All --USE_JDK_INFLATER {jdk}");
            status("ViewSam", &format!("-I @/bad.bam {options}"), &dir)
        };
        let error = view(false).unwrap_err();
        assert_eq!(view(true), Err(error));
        fs::remove_dir_all(dir).unwrap();
    }

    /// Observed with Picard. The index only has to exist for SortGff.
    #[test]
    fn an_index_beside_a_file_of_features_counts_without_a_query() {
        let dir = small_files("feature-index");
        let gff = "##gff-version 3\nc\ts\tgene\t1\t1\t.\t+\t.\tID=r\n";
        fs::write(dir.join("a.gff3"), gff).unwrap();
        assert_eq!(status("SortGff", "-I @/a.gff3 -O @/x.gff3.gz", &dir), Ok(0));
        fs::copy(dir.join("in.sam"), dir.join("x.bed.gz")).unwrap();
        for (tool, file, options, expected) in [
            (
                "SortGff",
                "x.gff3.gz",
                "",
                "htsjdk.tribble.TribbleException: Tabix indexed files only work with ASCII codecs, but received non-Ascii codec Gff3Codec, for input source: ",
            ),
            (
                "BedToIntervalList",
                "x.bed.gz",
                "-SD @/ref.dict",
                "htsjdk.tribble.TribbleException$MalformedFeatureFile: Unable to create BasicFeatureReader using feature file , for input source: ",
            ),
        ] {
            fs::write(dir.join(format!("{file}.tbi")), "no index").unwrap();
            let before = fs::read(dir.join(file)).unwrap();
            let args = format!("-I @/{file} -O @/{file} {options}");
            let error = status(tool, &args, &dir).unwrap_err();
            let expected = format!("{expected}{}", dir.join(file).display());
            assert_eq!(error.lines().next(), Some(&*expected));
            assert_eq!(fs::read(dir.join(file)).unwrap(), before);
        }
        fs::remove_dir_all(dir).unwrap();
    }
}
