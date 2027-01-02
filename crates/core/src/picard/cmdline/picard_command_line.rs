//! Picard's top-level command discovery, usage and command selection.
use super::{command_line_defaults::CommandLineDefaults, command_line_program::NativeResult};
use crate::helpers::h_discover::{Feature, PROGRAMS, ProgramClass, Properties};
use ruhtsjdk::htsjdk::samtools::util::StringUtil;
pub use rupicard_barclay::argparser::command_line_argument_parser::is_whitespace as argument_whitespace;
use std::{
    cmp::Ordering,
    collections::BTreeMap,
    io::{self, Write},
};

pub struct PicardCommandLine {
    defaults: CommandLineDefaults,
}
struct SimpleNameComparator;
impl SimpleNameComparator {
    fn compare(left: &ProgramClass, right: &ProgramClass) -> Ordering {
        left.name.cmp(right.name)
    }
}
const COMMAND_LINE_NAME: &str = "PicardCommandLine";
const HELP_SIMILARITY_FLOOR: i32 = 7;
const MINIMUM_SUBSTRING_LENGTH: usize = 5;
#[allow(non_snake_case)]
impl PicardCommandLine {
    fn initializeColor<'a>(&self, color: &'a str) -> &'a str {
        if self.defaults.color_status() {
            color
        } else {
            ""
        }
    }
    pub fn getPackageList() -> Vec<&'static str> {
        vec!["picard"]
    }
    pub fn main(
        args: &[String],
        run: impl FnOnce(&str, &[String]) -> NativeResult<i32>,
    ) -> NativeResult<i32> {
        Self {
            defaults: CommandLineDefaults::default(),
        }
        .instanceMainWithPackages(args, &Self::getPackageList(), COMMAND_LINE_NAME, run)
    }
    /// The native launcher accepts JVM-style properties before application arguments.
    pub fn launch(
        args: &[String],
        run: impl FnOnce(&str, &[String]) -> NativeResult<i32>,
    ) -> NativeResult<i32> {
        let (defaults, application) = CommandLineDefaults::from_arguments(args);
        if application.len() == args.len() {
            return Self::main(args, run);
        }
        Self { defaults }.instanceMain(application, run)
    }
    pub fn instanceMain(
        &self,
        args: &[String],
        run: impl FnOnce(&str, &[String]) -> NativeResult<i32>,
    ) -> NativeResult<i32> {
        self.instanceMainWithPackages(args, &Self::getPackageList(), COMMAND_LINE_NAME, run)
    }
    pub fn instanceMainWithPackages(
        &self,
        args: &[String],
        packages: &[&str],
        command: &str,
        run: impl FnOnce(&str, &[String]) -> NativeResult<i32>,
    ) -> NativeResult<i32> {
        let Some(program) = self.extractCommandLineProgram(args, packages, command)? else {
            return Ok(1);
        };
        run(program.name, &args[1..])
    }
    fn extractCommandLineProgram(
        &self,
        args: &[String],
        packages: &[&str],
        command: &str,
    ) -> NativeResult<Option<ProgramClass>> {
        let classes = discover(PROGRAMS, packages)?;
        match args.first().map(String::as_str) {
            None | Some("-h") => self.printUsage(&classes, command)?,
            Some("--list-commands") => self.printCommandList(&classes)?,
            Some(name) => {
                if let Some(program) = classes.iter().find(|p| p.name == name) {
                    return Ok(Some(*program));
                }
                self.printUsage(&classes, command)?;
                Self::printUnknown(&classes, name, &mut io::stderr().lock())?;
            }
        }
        Ok(None)
    }
    pub fn processAllCommandLinePrograms(
        programs: &[ProgramClass],
        packages: &[&str],
        mut visit: impl FnMut(&ProgramClass, Option<Properties>) -> NativeResult<()>,
    ) -> NativeResult<()> {
        for entry in programs {
            if packages.iter().any(|pkg| {
                entry.package == *pkg
                    || entry
                        .package
                        .strip_prefix(pkg)
                        .is_some_and(|s| s.starts_with('.'))
            }) {
                visit(entry, Self::getProgramProperty(entry))?;
            }
        }
        Ok(())
    }
    pub fn getProgramProperty(program: &ProgramClass) -> Option<Properties> {
        program.properties
    }
    fn printCommandList(&self, classes: &[ProgramClass]) -> NativeResult<()> {
        self.printUsageWithOptions(classes, "", true, true)
    }
    fn printUsage(&self, classes: &[ProgramClass], name: &str) -> NativeResult<()> {
        self.printUsageWithOptions(classes, name, false, false)
    }
    fn printUsageWithOptions(
        &self,
        classes: &[ProgramClass],
        name: &str,
        list_only: bool,
        to_stdout: bool,
    ) -> NativeResult<()> {
        use std::fmt::Write as _;
        let [reset, red, green, cyan, white, bold] = [
            "\x1b[0m",
            "\x1b[31m",
            "\x1b[32m",
            "\x1b[36m",
            "\x1b[37m",
            "\x1b[1m\x1b[31m",
        ]
        .map(|s| self.initializeColor(s));
        let line = "-".repeat(86);
        let mut text = String::new();
        if !list_only {
            write!(
                text,
                "{bold}USAGE: {name} {green}<program name>{bold} [-h]\n\n{reset}{bold}Available Programs:\n{reset}"
            )?;
        }
        let mut groups = BTreeMap::<&str, Vec<ProgramClass>>::new();
        for p in classes {
            let props = Self::getProgramProperty(p)
                .ok_or_else(|| format!("Missing CommandLineProgramProperties for {}", p.name))?;
            groups.entry(props.group).or_default().push(*p);
        }
        for (group, mut entries) in groups {
            if !list_only {
                let description = entries[0].properties.expect("validated group").description;
                writeln!(
                    text,
                    "{white}{line}\n{reset}{red}{:<48} {description:<45}{reset}",
                    format!("{group}:")
                )?;
            }
            entries.sort_by(SimpleNameComparator::compare);
            for entry in entries {
                if list_only {
                    writeln!(text, "{}", entry.name)?;
                    continue;
                }
                let props = entry.properties.expect("validated program");
                let width = if entry.name.len() >= 45 {
                    entry.name.len() + 4
                } else {
                    45
                };
                writeln!(
                    text,
                    "{green}    {:<width$}{red}{}{cyan}{}{reset}",
                    entry.name,
                    Self::getToolSummaryPrefix(&entry),
                    props.summary
                )?;
            }
            if !list_only {
                text.push('\n')
            }
        }
        if !list_only {
            write!(text, "{white}{line}\n\n{reset}")?;
        }
        if to_stdout {
            io::stdout().lock().write_all(text.as_bytes())?;
        } else {
            io::stderr().lock().write_all(text.as_bytes())?;
        }
        Ok(())
    }
    fn getToolSummaryPrefix(class: &ProgramClass) -> &'static str {
        match class.properties.map(|p| p.feature) {
            Some(Feature::Experimental) => "**EXPERIMENTAL - USE AT YOUR OWN RISK** ",
            Some(Feature::Beta) => "**BETA - WORK IN PROGRESS** ",
            _ => "",
        }
    }
    pub fn printUnknown(
        classes: &[ProgramClass],
        command: &str,
        out: &mut impl Write,
    ) -> NativeResult<()> {
        let mut best = i32::MAX;
        let mut matches = Vec::new();
        for class in classes {
            let name = class.name;
            if name == command {
                return Err(format!("Command matches: {command}").into());
            }
            let d = if name.starts_with(command)
                || (command.encode_utf16().count() >= MINIMUM_SUBSTRING_LENGTH
                    && name.contains(command))
            {
                0
            } else {
                StringUtil::levenshteinDistance(command, name, 0, 2, 1, 4)?
            };
            if d < best {
                best = d;
                matches.clear()
            }
            if d == best {
                matches.push(name);
            }
        }
        writeln!(
            out,
            "'{command}' is not a valid command. See PicardCommandLine -h for more information."
        )?;
        if best < HELP_SIMILARITY_FLOOR && !(best == 0 && matches.len() == classes.len()) {
            writeln!(
                out,
                "Did you mean {}?",
                if matches.len() < 2 {
                    "this"
                } else {
                    "one of these"
                }
            )?;
            for name in matches {
                writeln!(out, "        {name}")?;
            }
        }
        Ok(())
    }
}
fn discover(programs: &[ProgramClass], packages: &[&str]) -> NativeResult<Vec<ProgramClass>> {
    let mut found = BTreeMap::new();
    let mut missing = Vec::new();
    PicardCommandLine::processAllCommandLinePrograms(programs, packages, |class, props| {
        match props {
            None => missing.push(class.name),
            Some(p) if !p.omit && found.insert(class.name, *class).is_some() => {
                return Err(format!("Simple class name collision: {}", class.name).into());
            }
            _ => {}
        }
        Ok(())
    })?;
    if !missing.is_empty() {
        return Err(format!("The following classes are missing the required CommandLineProgramProperties annotation: {}",missing.join(", ")).into());
    }
    Ok(found.into_values().collect())
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn map_collision_and_missing_annotations() {
        let p = PROGRAMS[0];
        let packages = PicardCommandLine::getPackageList();
        assert_eq!(discover(PROGRAMS, &packages).unwrap().len(), 121);
        assert!(
            discover(&[p, p], &packages)
                .unwrap_err()
                .to_string()
                .contains("collision")
        );
        assert!(
            discover(
                &[ProgramClass {
                    properties: None,
                    ..p
                }],
                &packages
            )
            .unwrap_err()
            .to_string()
            .contains("missing")
        );
        assert!(discover(PROGRAMS, &["picardx"]).unwrap().is_empty());
        let mut q = p;
        q.properties.as_mut().unwrap().omit = true;
        assert_eq!(discover(&[p, q], &packages).unwrap().len(), 1);
    }
    #[test]
    fn suggest_and_dispatch() -> NativeResult<()> {
        let mut msg = Vec::new();
        PicardCommandLine::printUnknown(PROGRAMS, "VeiwSam", &mut msg)?;
        assert!(String::from_utf8(msg)?.contains("        ViewSam\n"));
        assert_eq!(
            PicardCommandLine::main(&["ViewSam".into(), "I=test".into()], |name, args| {
                assert_eq!(name, "ViewSam");
                assert_eq!(args, ["I=test"]);
                Ok(8)
            })?,
            8
        );
        Ok(())
    }
}
