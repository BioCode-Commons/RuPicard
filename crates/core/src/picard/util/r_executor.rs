/*
 * The MIT License
 *
 * Copyright (c) 2009 The Broad Institute
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
 * THE SOFTWARE.
 */

//! Port of picard/util/RExecutor.java (owner: S0C).
//!
//! The ten stock scripts are packaged below. Additional classpath bytes
//! and system properties belong to the embedding application. Environment
//! variables and Rscript are resolved from the calling process.

use ruhtsjdk::htsjdk::samtools::{
    SAMException,
    util::{IOUtil, Log, ProcessExecutor, ProcessFailure, StringUtil},
};
use rupicard_jdk::java::{
    io::file::absolute,
    lang::{j_str::JStr, throwable::ThrowableRef},
};
use std::{
    collections::HashMap,
    error::Error,
    fs::{File, OpenOptions},
    io::{self, Read, Write},
    os::unix::fs::OpenOptionsExt,
    path::{Path, PathBuf},
    sync::Arc,
};

pub const CLASS: &str = "picard.util.RExecutor";
pub const GATK_LITE_DOCKER_ENV_VAR: &str = "IN_GATKLITE_DOCKER";
const R_EXE: &str = "Rscript";
const IO_EXCEPTION: &str = "java.io.IOException";
const NULL_POINTER: &str = "java.lang.NullPointerException";
type Outcome<T> = Result<T, ThrowableRef>;

pub struct RExecutor {
    pub temp_dir: PathBuf,
    /// Explicit classpath overlay. Keys are passed through verbatim.
    pub resources: HashMap<JStr, Vec<u8>>,
    /// System properties are distinct from environment variables in Picard.
    pub system_properties: HashMap<JStr, JStr>,
    /// Picard exposes the environment/property key as a mutable static.
    pub env_var: Option<JStr>,
}
// CommandLineProgram selects the last TMP_DIR before the R installation
// check. Direct API calls keep the caller's temporary directory. Scope the
// override to the current launch without changing process-wide environment.
thread_local! {
    static COMMAND_TEMP: std::cell::RefCell<Option<PathBuf>> = const { std::cell::RefCell::new(None) };
}

#[must_use]
pub struct ScriptDirectory {
    previous: Option<PathBuf>,
    thread_bound: std::marker::PhantomData<std::rc::Rc<()>>,
}

impl ScriptDirectory {
    pub fn for_command(directories: &[String]) -> Self {
        let prepare = |path: PathBuf| {
            // Picard defers failed directory creation to the actual file write.
            let _ = std::fs::create_dir_all(&path);
            std::path::absolute(&path).unwrap_or(path)
        };
        let path = if directories.is_empty() {
            prepare(IOUtil::getDefaultTmpDir())
        } else {
            let mut last = PathBuf::new();
            for value in directories {
                last = prepare(PathBuf::from(value));
            }
            last
        };
        Self {
            previous: COMMAND_TEMP.replace(Some(path)),
            thread_bound: std::marker::PhantomData,
        }
    }
}

impl Drop for ScriptDirectory {
    fn drop(&mut self) {
        COMMAND_TEMP.set(self.previous.take());
    }
}

impl Default for RExecutor {
    fn default() -> Self {
        Self {
            temp_dir: COMMAND_TEMP
                .with_borrow(Clone::clone)
                .unwrap_or_else(std::env::temp_dir),
            resources: HashMap::new(),
            system_properties: HashMap::new(),
            env_var: Some(JStr::from(GATK_LITE_DOCKER_ENV_VAR)),
        }
    }
}

fn raised(class: &'static str, message: impl Into<JStr>) -> ThrowableRef {
    ThrowableRef::message(class, Some(Arc::new(message.into())))
}
fn caused(class: &'static str, message: impl Into<JStr>, cause: ThrowableRef) -> ThrowableRef {
    ThrowableRef::with_cause(class, Some(Arc::new(message.into())), Some(cause))
}
fn native_text(text: &JStr) -> String {
    // String.getBytes(UTF_8) substitutes '?' for each unpaired surrogate.
    char::decode_utf16(text.as_units().iter().copied())
        .map(|c| c.unwrap_or('?'))
        .collect()
}
fn io_reason(error: &io::Error) -> String {
    let text = error.to_string();
    text.split_once(" (os error ")
        .map_or(text.clone(), |(reason, _)| reason.to_owned())
}
fn script_temp(dir: &Path) -> io::Result<(PathBuf, File)> {
    let mut random = File::open("/dev/urandom")?;
    loop {
        let mut bytes = [0; 8];
        random.read_exact(&mut bytes)?;
        let id = u64::from_ne_bytes(bytes);
        let path = dir.join(format!("script{id}.R"));
        let created = OpenOptions::new()
            .write(true)
            .create_new(true)
            .mode(0o600)
            .open(&path);
        match created {
            Ok(f) => return Ok((path, f)),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
}
fn command_failure(command: &[JStr]) -> JStr {
    // ProcessBuilder encodes argv to native bytes. The wrapper message still
    // contains the original Java UTF-16, including any unpaired surrogates.
    let mut units = "Unexpected exception executing ["
        .encode_utf16()
        .collect::<Vec<_>>();
    for (n, part) in command.iter().enumerate() {
        if n != 0 {
            units.push(u16::from(b' '))
        }
        units.extend_from_slice(part.as_units());
    }
    units.push(u16::from(b']'));
    JStr::from_units(units)
}
fn process_error(error: SAMException, command: &[JStr]) -> ThrowableRef {
    let class = error.getClassName();
    let msg = error.getMessage().unwrap_or_default();
    let Some(failure) = error
        .getCause()
        .and_then(|e| e.downcast_ref::<ProcessFailure>())
    else {
        return raised(class, msg);
    };
    let reason = failure.getMessage();
    let failure = if let Some(os) = failure
        .source()
        .and_then(|e| e.downcast_ref::<io::Error>())
        .and_then(io::Error::raw_os_error)
    {
        // ProcessBuilder retains the native launch failure as a second IOException.
        let detail = format!(
            "error={os}, {}",
            io_reason(&io::Error::from_raw_os_error(os))
        );
        caused(
            failure.className(),
            format!("Cannot run program \"{R_EXE}\": {detail}"),
            raised(IO_EXCEPTION, detail),
        )
    } else {
        raised(failure.className(), reason)
    };
    caused(class, command_failure(command), failure)
}
fn run(command: &[JStr]) -> Outcome<i32> {
    let argv = command.iter().map(native_text).collect::<Vec<_>>();
    Log::getInstance(CLASS).info([format!(
        "Executing R script via command: {}",
        argv.join(" ")
    )]);
    ProcessExecutor::executeParts(&argv).map_err(|e| process_error(e, command))
}
fn parse_boolean(value: &str) -> bool {
    value.eq_ignore_ascii_case("true")
}
#[allow(non_snake_case)]
impl RExecutor {
    pub fn executeFromClasspath(
        &self,
        name: Option<&JStr>,
        arguments: Option<&[Option<JStr>]>,
    ) -> Outcome<i32> {
        let script = self.writeScriptFile(name)?;
        let code = self.executeFromFile(Some(&script), arguments)?;
        // An exception above leaves the temporary file. A nonzero exit does not.
        IOUtil::deleteFiles([&script]);
        Ok(code)
    }
    pub fn executeFromFile(
        &self,
        script: Option<&Path>,
        arguments: Option<&[Option<JStr>]>,
    ) -> Outcome<i32> {
        let args = arguments.ok_or_else(|| {
            raised(
                NULL_POINTER,
                "Cannot read the array length because \"arguments\" is null",
            )
        })?;
        let script = script.ok_or_else(|| {
            raised(
                NULL_POINTER,
                "Cannot invoke \"java.io.File.getAbsolutePath()\" because \"scriptFile\" is null",
            )
        })?;
        let mut command = Vec::with_capacity(args.len() + 2);
        command.push(JStr::from(R_EXE));
        command.push(JStr::from(
            absolute(script).map_err(|e| raised(IO_EXCEPTION, io_reason(&e)))?,
        ));
        for arg in args {
            let text = arg.as_ref().ok_or_else(|| {
                raised(
                    NULL_POINTER,
                    "Cannot invoke \"Object.toString()\" because \"obj\" is null",
                )
            })?;
            command.push(text.clone())
        }
        run(&command)
    }
    pub fn writeScriptFile(&self, name: Option<&JStr>) -> Outcome<PathBuf> {
        let name = name.ok_or_else(|| ThrowableRef::message(NULL_POINTER, None))?;
        let resource = self
            .resources
            .get(name)
            .map(Vec::as_slice)
            .or_else(|| stock_script(&name.to_string_lossy()))
            .ok_or_else(|| {
                raised(
                    "java.lang.IllegalArgumentException",
                    JStr::from("Script [")
                        .plus(name)
                        .plus("] not found in classpath"),
                )
            })?;
        let (file, mut output) = script_temp(&self.temp_dir).map_err(|e| {
            caused(
                "picard.PicardException",
                JStr::from("Unexpected exception creating R script file [")
                    .plus(name)
                    .plus("]"),
                raised(IO_EXCEPTION, io_reason(&e)),
            )
        })?;
        output.write_all(resource).map_err(|e| {
            caused(
                "htsjdk.samtools.SAMException",
                "Exception copying stream",
                raised(IO_EXCEPTION, io_reason(&e)),
            )
        })?;
        Ok(file)
    }
    pub fn runningInGatkLiteDocker(&self) -> Outcome<bool> {
        let key = self.env_var.as_ref().ok_or_else(|| {
            raised(
                NULL_POINTER,
                "Cannot invoke \"String.getBytes()\" because \"<parameter1>\" is null",
            )
        })?;
        if key.isEmpty() {
            return Err(raised(
                "java.lang.IllegalArgumentException",
                "key can't be empty",
            ));
        }
        let variable = std::env::var_os(native_text(key)).map(|s| s.to_string_lossy().into_owned());
        if !StringUtil::isBlank(variable.as_deref()) {
            return Ok(variable.as_deref().is_some_and(parse_boolean));
        }
        Ok(self
            .system_properties
            .get(key)
            .is_some_and(|v| parse_boolean(&v.to_string_lossy())))
    }
}

// Compatibility signatures used by the pending chart and command-line
// callers. Their transport still requires throwable tokens. Resource lookup,
// temporary files, invocation and deletion in Process run in Rust.
use crate::picard::picard_exception::{picard_exception_from, throwable};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::wire::JavaString;
use rupicard_spi::runtime;

fn transport_error<T: Transport>(ch: &mut Channel<T>, e: &ThrowableRef) -> Fault {
    let cause = if let Some(inner) = e.getCause() {
        match transport_error(ch, &inner) {
            Fault::Thrown(t) => Some(t),
            other => return other,
        }
    } else {
        None
    };
    let msg = e.getMessage().map(|s| JavaString(s.as_units().to_vec()));
    throwable(ch, e.class(), msg.as_ref(), cause.as_ref())
}
pub trait RService<T: Transport> {
    fn resource_to_temp_file(
        &mut self,
        ch: &mut Channel<T>,
        resource: &str,
    ) -> Result<Option<JavaString>, Fault>;
    fn execute(&mut self, ch: &mut Channel<T>, command: &[JavaString]) -> Result<i32, Fault>;
    fn delete_file(&mut self, ch: &mut Channel<T>, path: &JavaString) -> Result<(), Fault>;
}
pub fn execute_from_classpath<T: Transport, S: RService<T>>(
    ch: &mut Channel<T>,
    service: &mut S,
    script_name: &str,
    arguments: &[JavaString],
) -> Result<i32, Fault> {
    let script = match service.resource_to_temp_file(ch, script_name) {
        Ok(Some(path)) => path,
        Ok(None) => {
            return Err(throwable(
                ch,
                "java.lang.IllegalArgumentException",
                Some(&JavaString::of(&format!(
                    "Script [{script_name}] not found in classpath"
                ))),
                None,
            ));
        }
        Err(Fault::Thrown(t)) if runtime::token_instanceof(ch, t.id, IO_EXCEPTION)? => {
            let m = format!("Unexpected exception creating R script file [{script_name}]");
            return Err(picard_exception_from(ch, &JavaString::of(&m), &t));
        }
        Err(f) => return Err(f),
    };
    let code = execute_from_file(ch, service, &script, arguments)?;
    service.delete_file(ch, &script)?;
    Ok(code)
}
pub fn execute_from_file<T: Transport, S: RService<T>>(
    ch: &mut Channel<T>,
    service: &mut S,
    script: &JavaString,
    arguments: &[JavaString],
) -> Result<i32, Fault> {
    let path = absolute(Path::new(&script.to_string_lossy()))
        .map_err(|e| transport_error(ch, &raised(IO_EXCEPTION, io_reason(&e))))?;
    let mut command = vec![JavaString::of(R_EXE), JavaString::of(&path)];
    command.extend_from_slice(arguments);
    service.execute(ch, &command)
}
pub fn running_in_gatk_lite_docker<T: Transport>(ch: &mut Channel<T>) -> Result<bool, Fault> {
    // Preserve pending callers' own environment and system-property namespace.
    let variable = runtime::env(ch, GATK_LITE_DOCKER_ENV_VAR)?.map(|s| s.to_string_lossy());
    if !StringUtil::isBlank(variable.as_deref()) {
        return Ok(variable.as_deref().is_some_and(parse_boolean));
    }
    Ok(runtime::property(ch, GATK_LITE_DOCKER_ENV_VAR)?
        .is_some_and(|s| parse_boolean(&s.to_string_lossy())))
}
pub(crate) struct Process;
impl<T: Transport> RService<T> for Process {
    fn resource_to_temp_file(
        &mut self,
        ch: &mut Channel<T>,
        resource: &str,
    ) -> Result<Option<JavaString>, Fault> {
        if stock_script(resource).is_none() {
            return Ok(None);
        }
        RExecutor::default()
            .writeScriptFile(Some(&JStr::from(resource)))
            .map(|file| Some(JavaString::of(&file.to_string_lossy())))
            .map_err(|e| transport_error(ch, &e))
    }
    fn execute(&mut self, ch: &mut Channel<T>, command: &[JavaString]) -> Result<i32, Fault> {
        let values = command
            .iter()
            .map(|x| JStr::from_slice(x.units()))
            .collect::<Vec<_>>();
        run(&values).map_err(|e| transport_error(ch, &e))
    }
    fn delete_file(&mut self, _: &mut Channel<T>, path: &JavaString) -> Result<(), Fault> {
        IOUtil::deleteFiles([path.to_string_lossy()]);
        Ok(())
    }
}

// Picard 3.5.0, src/main/resources. See licenses/picard-LICENSE.txt.
// Each entry is the original UTF-8 text. The digest covers every byte,
// including trailing spaces and the final line terminator.
fn stock_script(name: &str) -> Option<&'static [u8]> {
    let script = match name {
        // SHA-256 21aa07cb69dbfe2d9abb0c2ccca41378789f46e9787aaeda844b44aa5191baac
        "picard/analysis/baseDistributionByCycle.R" => {
            r###"# Script to generate a chart of the base distribution by cycle
# @author Nils Homer

# Parse the arguments
args <- commandArgs(trailing=T);
metricsFile  <- args[1];
outputFile   <- args[2];
bamFile  <- args[3];
subtitle <- ifelse(length(args) < 4, "", args[4]);


# Figure out where the metrics and the histogram are in the file and parse them out
startFinder <- scan(metricsFile, what="character", sep="\n", quiet=TRUE, blank.lines.skip=FALSE);

firstBlankLine=0;

for (i in 1:length(startFinder)) {
        if (startFinder[i] == "") {
                if (firstBlankLine==0) {
                        firstBlankLine=i+1;
                } else {
                        secondBlankLine=i+1;
                        break;
                }
        }
}

metrics <- read.table(metricsFile, header=T, sep="\t", skip=firstBlankLine);

# Then plot the histogram as a PDF
pdf(outputFile);

plot(x=c(1, 20+nrow(metrics)),
     y=c(0, max(metrics[,3:7])),
     main=paste("Base Distribution by Cycle\nin file ",bamFile," ",ifelse(subtitle == "","",paste("(",subtitle,")",sep="")),sep=""),
     xlab="Cycle",
     ylab="Base Percentage",
     type="n");

colors = c("red", "orange", "blue", "purple", "black");

for (i in 1:5) {
    lines(x=1:nrow(metrics),
        y=metrics[,2+i],
        col=colors[i],
        type="l",
        lty=1);
}

legend("bottomright", lwd=1, legend=c("PCT_A", "PCT_C", "PCT_G", "PCT_T", "PCT_N"), col=colors);

dev.off();
"###
        }
        // SHA-256 659ff31fe6897a4b270e358bcfeaedc24c2d842a79874aaf66f4578020abbb22
        "picard/analysis/checkRInstallation.R" => {
            r###"# This script is run at the beginning of any tool that uses an Rscript as a check to see if R is installed.
#@author Sophie Crennan

print("Checking if R is installed")"###
        }
        // SHA-256 b402b979fd4e12b6504b3767efa16ca07c0f77afab2b48619fbfa594d14ecaef
        "picard/analysis/gcBias.R" => {
            r###"# Script to generate a chart to display GC bias based upon read starts observed
# in windows along the genome.
#
# @author Tim Fennell
# @author Kylee Bergin
# edited to make multiple charts for multilevel collection

# Parse the arguments
args <- commandArgs(trailing=T)
metricsFile  <- args[1]
summaryMetricsFile <- args[2]
outputFile   <- args[3]
windowSize   <- args[4]

# Figure out where the metrics and the histogram are in the file and parse them out
startFinder <- scan(metricsFile, what="character", sep="\n", quiet=TRUE, blank.lines.skip=FALSE)
startFinder2 <- scan(summaryMetricsFile, what="character", sep="\n", quiet=TRUE, blank.lines.skip=FALSE)
firstBlankLine=0
firstBlankLine2=0
secondBlankLine2=0

for (i in 1:length(startFinder)) {
        if (startFinder[i] == "") {
                if (firstBlankLine==0) {
                        firstBlankLine=i+1
                } else {
                        secondBlankLine=i+1
                        break
                }
        }
}

for (j in 1:length(startFinder2)) {
        if (startFinder2[j] == "") {
                if (firstBlankLine==0) {
                        firstBlankLine2=j+1
                } else {
                        secondBlankLine2=j+1
                        break
                }
        }
}
pdf(outputFile, onefile=TRUE);

summaryMetrics <- read.table(summaryMetricsFile, header=T, sep="\t", skip=firstBlankLine2);
num.plots <- nrow(summaryMetrics);
my.plots <- vector(num.plots, mode='list');

for (k in 1:(num.plots)){
    if (k==1){
        metrics <- read.table(metricsFile, header=T, sep="\t", skip=(firstBlankLine), nrows=101);
        heads = colnames(metrics);
    }else{
        metrics <-read.table(metricsFile, header=F, sep="\t", skip=(firstBlankLine+((k-1)*101+1)), nrows=101);
        colnames(metrics) <- heads;
    }
    heads = colnames(metrics);
    # Some constants that are used below
    Y_AXIS_LIM = 2;
    MAX_QUALITY_SCORE = 40;
    COLORS = c("royalblue", "#FFAAAA", "palegreen3");

    # Adjust to give more margin on the right hand side
    par(mar = c(5, 4, 4, 4));

    accLevel = summaryMetrics[k,"ACCUMULATION_LEVEL"];
    if(accLevel=="All Reads"){datasetName <- "All Reads";}
    else{
    	if(accLevel == "Sample"){datasetName <- summaryMetrics[k, "SAMPLE"]}
    	if(accLevel == "Library"){datasetName <- summaryMetrics[k, "LIBRARY"]}
    	else(datasetName <- summaryMetrics[k, "READ_GROUP"])}
    duplicatesMarker <- ifelse(summaryMetrics[k, "READS_USED"] == "ALL", "", " (duplicates excluded) ");
    subtitle = cat("Total clusters: ",summaryMetrics[k,"TOTAL_CLUSTERS"],", Aligned reads: ",summaryMetrics[k, "ALIGNED_READS"]);
    # Do the main plot of the normalized coverage by GC
    plot(type="p", x=metrics$GC, y=metrics$NORMALIZED_COVERAGE,
        xlab=paste(c("GC% of", windowSize, "base windows"), sep=" ", collapse=" "),
        ylab="Fraction of normalized coverage",
        xlim=c(0,100),
        ylim=c(0, Y_AXIS_LIM),
        col=COLORS[1],
        main=paste(accLevel, "Level:", datasetName, duplicatesMarker, "GC Bias Plot", "\n", subtitle)
        );

    # Add lines at the 50% GC and coverage=1
    abline(h=1, v=50, col="lightgrey");

    # Plot count of windows as a separate series near the bottom
    window_ratio = 0.5 / max(metrics$WINDOWS);
    scaled_windows = metrics$WINDOWS * window_ratio;
    lines(metrics$GC, scaled_windows, type="h", col=COLORS[2], lwd=3);

    # Plot the quality series
    lines(metrics$GC, metrics$MEAN_BASE_QUALITY * Y_AXIS_LIM / MAX_QUALITY_SCORE, type="l", col=COLORS[3]);
    axis(4,
        at=c(0, Y_AXIS_LIM/4, Y_AXIS_LIM/4*2, Y_AXIS_LIM/4*3, Y_AXIS_LIM),
        labels=c(0, MAX_QUALITY_SCORE/4, MAX_QUALITY_SCORE/4*2, MAX_QUALITY_SCORE/4*3, MAX_QUALITY_SCORE)
        );
    mtext("Mean base quality", side=4, line=2.5);

    # And finally add a legend
   	legend("topleft", pch=c(1,15, 45), legend=c("Normalized Coverage", "Windows at GC%", "Base Quality at GC%"), col=COLORS)
   	p=recordPlot()
   	my.plots[[k]] <- p
}

for (my.plot in my.plots){
    replayPlot(my.plot)
}

graphics.off();"###
        }
        // SHA-256 1e68753468f0af24ebbfb09061f13fc2907ecb2c0995f6cee9df76b977237139
        "picard/analysis/insertSizeHistogram.R" => concat!(
            r###"## script to generate histogram of insert sizes from metrics file
## expecting 3 arguments:
## first is the metrics file with the histogram info
## second is the output file
## third is a name for the plot

args <- commandArgs(trailing=TRUE)
metricsFile <- args[1]
pdfFile <- args[2]
bamName <- args[3]
histoWidth <- ifelse(length(args) < 4, 0, as.numeric(args[4]))

startFinder <- scan(metricsFile, what="character", sep="\n", quiet=TRUE, blank.lines.skip=FALSE)

firstBlankLine=0

for (i in 1:length(startFinder)) {
  if (startFinder[i] == "") {
    if (firstBlankLine==0) {
      firstBlankLine=i+1
    } else {
      secondBlankLine=i+1
      break
    }
  }
}

getCumulative <- function(y, yrange) {
  return ((yrange / sum(y[,1])) * rev(cumsum(rev(y[,1]))))
}

histogram <- read.table(metricsFile, header=TRUE, sep="\t", skip=secondBlankLine, comment.char="", quote='', check.names=FALSE)

## The histogram has a fr_count/rf_count/tandem_count for each metric "level"
## This code parses out the distinct levels so we can output one graph per level
headers <- sapply(sub(".fr_count","",names(histogram),fixed=TRUE), "[[" ,1)
headers <- sapply(sub(".rf_count","",headers,fixed=TRUE), "[[" ,1)
headers <- sapply(sub(".tandem_count","",headers,fixed=TRUE), "[[" ,1)

## Duplicate header names could cause this to barf.  But it really shouldn't when we have "All_reads.fr_count" and"###,
            " ",
            r###"
## "All_reads.rf_count" for example.  Not sure why this would fail, but I care.
if (any(duplicated(headers))) {
  levels = unique(headers[2:length(headers)]);
} else {
  levels <- c()
  for (i in 2:length(headers)) {
    if (!(headers[i] %in% levels)) {
      levels[length(levels)+1] <- headers[i]
    }
  }
}

pdf(pdfFile)

for (i in 1:length(levels)) {
  ## Reconstitutes the histogram column headers for this level
  fr <- paste(levels[i], "fr_count", sep=".")
  rf <- paste(levels[i], "rf_count", sep=".")
  tandem <- paste(levels[i], "tandem_count", sep=".")

  frrange = ifelse(fr %in% names(histogram), max(histogram[fr]), 0)
  rfrange = ifelse(rf %in% names(histogram), max(histogram[rf]), 0)
  tandemrange = ifelse(tandem %in% names(histogram), max(histogram[tandem]), 0)

  yrange <- max(frrange, rfrange, tandemrange)
  xrange <- ifelse(histoWidth > 0, histoWidth, max(histogram$insert_size))

  par(mar=c(5,4,4,4));
  plot(x=NULL, y=NULL,
       type="n",
       main=paste("Insert Size Histogram for", levels[i], "\nin file", bamName),
       xlab="Insert Size",
       ylab="Count",
       xlim=range(0, xrange),
       ylim=range(0, yrange))
  axis(side=4, at=seq(from=0, to=1, by=0.1)*yrange, labels=seq(from=0, to=1, by=0.10));
  mtext(side=4, line=2, text="cumulative fraction of reads > insert size");

  colors <- c()
  labels <- c()

  if (fr %in% names(histogram) ) {
    lines(histogram$insert_size, as.matrix(histogram[fr]),  type="h", col="red")
    lines(histogram$insert_size, getCumulative(histogram[fr], frrange), col="darkred", lty=2)
    colors <- c(colors, "red")
    labels <- c(labels, "FR")
  }
  if (rf %in% names(histogram)) {
    lines(histogram$insert_size, as.matrix(histogram[rf]),  type="h", col="blue")
    lines(histogram$insert_size, getCumulative(histogram[rf], rfrange), col="darkblue", lty=2)
    colors <- c(colors, "blue")
    labels <- c(labels, "RF")
   }
  if (tandem %in% names(histogram)) {
    lines(histogram$insert_size, as.matrix(histogram[tandem]),  type="h", col="orange")
    lines(histogram$insert_size, getCumulative(histogram[tandem], tandemrange), col="darkorange", lty=2)
    colors <- c(colors, "orange")
    labels <- c(labels, "TANDEM")
  }

  ## Create the legend
  legend("topright", labels, fill=colors, col=colors, cex=0.7)
}

dev.off()
"###
        ),
        // SHA-256 2d54ffac907e933313253d35c90036339d3577f81ada0b6fd90071da37d76528
        "picard/analysis/meanQualityByCycle.R" => {
            r###"# Script to generate a chart of mean quality by cycle from a BAM file
# @author Tim Fennell

# Parse the arguments
args <- commandArgs(trailing=T)
metricsFile  <- args[1]
outputFile   <- args[2]
bamFile  <- args[3]
subtitle <- ifelse(length(args) < 4, "", args[4])


# Figure out where the metrics and the histogram are in the file and parse them out
startFinder <- scan(metricsFile, what="character", sep="\n", quiet=TRUE, blank.lines.skip=FALSE)

firstBlankLine=0

for (i in 1:length(startFinder))
{
        if (startFinder[i] == "") {
                if (firstBlankLine==0) {
                        firstBlankLine=i+1
                } else {
                        secondBlankLine=i+1
                        break
                }
        }
}

metrics <- read.table(metricsFile, header=T, nrows=1, sep="\t", skip=firstBlankLine)
histogram <- read.table(metricsFile, header=T, sep="\t", skip=secondBlankLine)

# Then plot the histogram as a PDF
pdf(outputFile)

plot(histogram$CYCLE,
     histogram$MEAN_QUALITY,
     type="n",
     main=paste("Quality by Cycle\nin file ",bamFile," ",ifelse(subtitle == "","",paste("(",subtitle,")",sep="")),sep=""),
     xlab="Cycle",
     ylab="Mean Quality",
     ylim=range(0,50))

qColor  <- "darkblue"
oqColor <- rgb(1, 0.25, 0.25, 0.75)

# Plot OQ first so that it's "behind" the regular qualities
if (!is.null(histogram$MEAN_ORIGINAL_QUALITY)) {
    lines(histogram$CYCLE, histogram$MEAN_ORIGINAL_QUALITY, type="l", col=oqColor, lty=1);
}

# Then plot the regular qualities
lines(histogram$CYCLE, histogram$MEAN_QUALITY, type="h", col=qColor, lty=1);

# And add a legend
legend("topleft", pch=c(15,15), legend=c("Mean Quality", "Mean Original Quality"), col=c(qColor, oqColor))


dev.off()

"###
        }
        // SHA-256 1c4d841764807c7a000eec072c5d05fc2eeaa779fe2405fb0efdbf323db27f37
        "picard/analysis/qualityScoreDistribution.R" => {
            r###"# Script to generate a chart of quality score distribution in a file
# @author Tim Fennell

# Parse the arguments
args <- commandArgs(trailing=T)
metricsFile  <- args[1]
outputFile   <- args[2]
bamFile  <- args[3]
subtitle <- ifelse(length(args) < 4, "", args[4])

# Figure out where the metrics and the histogram are in the file and parse them out
startFinder <- scan(metricsFile, what="character", sep="\n", quiet=TRUE, blank.lines.skip=FALSE)

firstBlankLine=0

for (i in 1:length(startFinder))
{
        if (startFinder[i] == "") {
                if (firstBlankLine==0) {
                        firstBlankLine=i+1
                } else {
                        secondBlankLine=i+1
                        break
                }
        }
}

metrics <- read.table(metricsFile, header=T, nrows=1, sep="\t", skip=firstBlankLine)
histogram <- read.table(metricsFile, header=T, sep="\t", skip=secondBlankLine)

# Then plot the histogram as a PDF
pdf(outputFile)

plot(histogram$QUALITY,
     histogram$COUNT_OF_Q,
     type="n",
     main=paste("Quality Score Distribution\nin file ",bamFile," ",ifelse(subtitle == "","",paste("(",subtitle,")",sep="")),sep=""),
     xlab="Quality Score",
     ylab="Observations")

qColor  <- "blue"
oqColor <- "lightcyan2"
width <- 5

# Plot OQ first so that it's "behind" the regular qualities
if (!is.null(histogram$COUNT_OF_OQ)) {
    lines(histogram$QUALITY+0.25, histogram$COUNT_OF_OQ, type="h", col=oqColor, lty=1, lwd=width, lend="square");
}

# Then plot the regular qualities
lines(histogram$QUALITY, histogram$COUNT_OF_Q, type="h", col=qColor, lty=1, lwd=width, lend="square");

# And add a legend
legend("topleft", pch=c(15,15), legend=c("Quality Scores", "Original Quality Scores"), col=c(qColor, oqColor))

dev.off()

"###
        }
        // SHA-256 8807107b306fa9a283064d371c1c92ec628c338e1dbe701a8f9e9eb28b40d321
        "picard/analysis/readLengthDistribution.R" => concat!(
            r###"# Script to generate a chart of quality score distribution in a file
# @author Yossi Farjoun

# Parse the arguments
args <- commandArgs(trailing=T)
metricsFile  <- args[1]
outputFile   <- args[2]
bamFile  <- args[3]
subtitle <- ifelse(length(args) < 4, "", args[4])

# Figure out where the metrics and the histogram are in the file and parse them out
startFinder <- scan(metricsFile, what="character", sep="\n", quiet=TRUE, blank.lines.skip=FALSE)

firstBlankLine=0

for (i in 1:length(startFinder))
{
        if (startFinder[i] == "") {
                if (firstBlankLine==0) {
                        firstBlankLine=i+1
                } else {
                        secondBlankLine=i+1
                        break
                }
        }
}

metrics <- read.table(metricsFile, header=T, nrows=1, sep="\t", skip=firstBlankLine)
histogram <- read.table(metricsFile, header=T, sep="\t", skip=secondBlankLine)



# get maximal value in histogram"###,
            " ",
            r###"
M=max(histogram$READ_LENGTH)

#introduce rows for the missing ones
histogram=merge(histogram,data.frame(y=seq(0,M)),by.x = "READ_LENGTH",by.y="y",all.y = T)

#melt the histogram
melted=reshape(histogram,idvar="READ_LENGTH", varying = list(2:ncol(histogram)),direction = "long", timevar = "variable", v.names="value",  times=names(histogram)[2:ncol(histogram)],new.row.names = NULL)
rownames(melted) <- c()
#complete the missing values to zero
melted[!complete.cases(melted),"value"]=0

#remove the trailing "_LENGTH_COUNT" from the name of the variable
melted$variable=gsub("_LENGTH_COUNT","",melted$variable)

# Then plot as a PDF
pdf(outputFile)

title=paste("Read Length Distribution\nin file ",bamFile," ",ifelse(subtitle == "","",paste("(",subtitle,")",sep="")),sep="")

histograms=factor(unique(melted$variable))
plot(melted$READ_LENGTH,
     melted$value,
     type="n",
     xlab="Read-Length",
     ylab="Count",
     main=title)

cols=rainbow(length(histograms))
for (v in histograms){
    lines(melted$READ_LENGTH[melted$variable==v],melted$value[melted$variable==v],type='l',col=cols[match(v,histograms)],lwd=3)
}
legend("topleft", legend=histograms, col=cols,lwd = 3)

dev.off()

"###
        ),
        // SHA-256 da285d92897f280e18718cf07cde995178300caafe287b0bab7fe81cf254de1d
        "picard/analysis/rnaSeqCoverage.R" => {
            r###"# Script to generate a normalized coverage vs. position along transcript plot.
#
# @author Tim Fennell

# Parse the arguments
args <- commandArgs(trailing = TRUE)
metricsFile  <- args[1]
outputFile   <- args[2]
bamName  <- args[3]
subtitle <- ifelse(length(args) < 4, "", args[4])

# Figure out where the metrics and the histogram are in the file and parse them out
startFinder <- scan(metricsFile, what="character", sep="\n", quiet=TRUE, blank.lines.skip=FALSE)

firstBlankLine=0

for (i in 1:length(startFinder)) {
        if (startFinder[i] == "") {
                if (firstBlankLine==0) {
                        firstBlankLine=i+1
                } else {
                        secondBlankLine=i+1
                        break
                }
        }
}

data <- read.table(metricsFile, header=T, sep="\t", skip=secondBlankLine, check.names=FALSE)

# The histogram has a normalized_position and normalized_coverage column for each metric "level"
# This code parses out the distinct levels so we can output one graph per level
headers <- sapply(sub(".normalized_coverage","",names(data),fixed=TRUE), "[[" ,1)

## Duplicated header names cause this to barf. KT & Yossi report that this is going to be extremely difficult to
## resolve and it's unlikely that anyone cares anyways. Trap this situation and avoid the PDF so it won't cause
## the workflow to fail
if (any(duplicated(headers))) {
  print(paste("Not creating insert size PDF as there are duplicated header names:", headers[which(duplicated(headers))]))
} else {
    pdf(outputFile)
    levels <- c()
    for (i in 2:length(headers)) {
        if (!(headers[i] %in% levels)) {
            levels[length(levels)+1] <- headers[i]
        }
    }

    # Some constants that are used below
    COLORS = c("royalblue", "#FFAAAA", "palegreen3");

    # For each level, plot of the normalized coverage by GC
    for (i in 1:length(levels)) {

        # Reconstitutes the histogram column header for this level
        nc <- paste(levels[i], "normalized_coverage", sep=".")

        plot(x=data$normalized_position, y=as.matrix(data[nc]),
            type="o",
            xlab="Normalized Distance Along Transcript",
            ylab="Normalized Coverage",
            xlim=c(0, 100),
            ylim=range(0, max(data[nc])),
            col="royalblue",
            main=paste("RNA-Seq Coverage vs. Transcript Position\n", levels[i], " ", ifelse(subtitle=="", "", paste("(", subtitle, ")", sep="")), "\nin file ", bamName,sep=""))

        # Add a horizontal line at coverage=1
        abline(h=1, col="lightgrey");
    }
    dev.off();
}"###
        }
        // SHA-256 aab62c767fde3d11bc9acbadc225e63b4dda4f4cea0f2ae27ee5d50c5f398549
        "picard/analysis/rrbsQc.R" => concat!(
            r###"##
## The MIT License
##
## Copyright (c) 2013 The Broad Institute
##
## Permission is hereby granted, free of charge, to any person obtaining a copy
## of this software and associated documentation files (the "Software"), to deal
## in the Software without restriction, including without limitation the rights
## to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
## copies of the Software, and to permit persons to whom the Software is
## furnished to do so, subject to the following conditions:
##
## The above copyright notice and this permission notice shall be included in
## all copies or substantial portions of the Software.
##
## THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
## IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
## FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
## AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
## LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
## OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
## THE SOFTWARE.
##

args = commandArgs(trailingOnly=TRUE)
opt = list(details.fn=args[1], summary.fn=args[2], output.fn=args[3])

read_metrics_file = function(metrics.fn) {
  contents = read.delim(metrics.fn, comment.char="#", stringsAsFactors=FALSE)
  return(contents)
}

equals_or_is_na = function(x1, x2) {
  if (is.na(x1)) {
    return(is.na(x2))
  } else {
    return(x1 == x2)
  }
}

details = read_metrics_file(opt$details.fn)
summary = read_metrics_file(opt$summary.fn)

pdf(opt$output.fn)
par(mfrow=c(2,2), oma=c(0,0,2,0))

for (i in seq_len(nrow(summary))) {
  cur_summary = summary[i, ]
  cur_sample = cur_summary[1, "SAMPLE"]
  cur_library = cur_summary[1, "LIBRARY"]
  cur_read_group = cur_summary[1, "READ_GROUP"]
  cur_details = details[which((equals_or_is_na(cur_library, details[, "LIBRARY"]) &
    (equals_or_is_na(cur_sample, details[, "SAMPLE"])) &
    (equals_or_is_na(cur_read_group, details[, "READ_GROUP"])))), ]
"###,
            "  ",
            r###"
"###,
            "  ",
            r###"
  ## Plot conversion rates
  cpg.converted = sum(cur_details$CONVERTED_SITES)
  cpg.seen = sum(cur_details$TOTAL_SITES)
  cpg.conversion = cpg.converted / cpg.seen
  total.conversion = (cpg.converted + cur_summary$NON_CPG_CONVERTED_BASES) / (cpg.seen + cur_summary$NON_CPG_BASES)

  barplot(c("non-CpG"=cur_summary$PCT_NON_CPG_BASES_CONVERTED, "Combined"=total.conversion, "CpG"=cpg.conversion),
          ylim=c(0.95, 1), ylab="% Conversion", xlab="Distribution", main="Bisulfite Conversion Rate",
          col="blue", xpd=FALSE)
  abline(h=0.995, col="grey")
"###,
            "  ",
            r###"
  ## Plot histogram of CpG counts by conversion rate
  hist(cur_details$PCT_CONVERTED, 10, xlab="Conversion Rate Of CpGs", ylab="# CpGs",
       main="CpG Conversion Rate Distribution", col="blue")
"###,
            "  ",
            r###"
  ## Plot pie chart showing distribution of CpG coverage
  coverage_breaks = c(0, 1, 5, 10, 25, 50, 100, Inf)
  coverage_cut = cut(cur_details$TOTAL_SITES, coverage_breaks)
  cpg_coverage = split(cur_details$TOTAL_SITES, coverage_cut)
  coverages = sapply(cpg_coverage, length)[2:7]
  names(coverages) = paste(">=", c(1, 5, 10, 25, 50, 100), sep="")
  ## If we have 0s all across the pie chart will be effectively meaningless but put in a 100% >= 0 field instead
  ## to avoid an error on pie(). Normally it'd just be a pain to see these, but ...
  if (all(coverages == 0)) {
    coverages = c("No Coverage"=1)
  }
  color_ramp = colorRampPalette(c("white", "#538ED5", "blue"), bias=1, space="Lab")
  colors = color_ramp(length(coverages))[2:length(coverages)]
  pie(coverages, main="Distribution Of CpGs By Coverage", col=colors, clockwise=TRUE)
"###,
            "  ",
            r###"
  discards = log10(c("Mismatches"=cur_summary$READS_IGNORED_MISMATCHES, "Size"=cur_summary$READS_IGNORED_SHORT))
  ## Protect against -Inf in the case where we had 0 discards
  discards = ifelse(is.finite(discards), discards, 0)
  barplot(discards, ylab="Number Discarded (log10)", xlab="Reason",
          main="Reads Discarded", col="blue", ylim=c(0, ceiling(max(discards))))

  header_txt = character()
  if (!is.na(cur_sample) && cur_sample != "") {
    header_txt = paste(header_txt, " SAMPLE=", cur_sample, sep="")
  }
  if (!is.na(cur_library) && cur_library != "") {
    header_txt = paste(header_txt, " LIBRARY=", cur_library, sep="")
  }
  if (!is.na(cur_read_group) && cur_read_group != "") {
    header_txt = paste(header_txt, " READ GROUP=", cur_read_group, sep="")
  }
  if (length(header_txt) > 0) {
    mtext(header_txt, outer=TRUE, line=1)
  }
}

dev.off()
"###,
            "  ",
            r###"
"###
        ),
        // SHA-256 0807bb181bcf8847f4af04db11a5c3e728bdc61be745a8fd8a44aa08037ace90
        "picard/analysis/wgsHistogram.R" => {
            r###"##
# Copyright (c) 2016-2017, Nils Homer
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
# this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
# this list of conditions and the following disclaimer in the documentation
# and/or other materials provided with the distribution.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.
##

# Script to generate a chart for the fraction of bases at a given mean fold coverage.
# @author Nils Homer

# Parse the arguments
args <- commandArgs(trailing=T)
metricsFile  <- args[1]
outputFile   <- args[2]
bamFile  <- ifelse(length(args) < 3, NA, args[3])
subtitle <- ifelse(length(args) < 4, "", args[4])

# Figure out where the metrics and the histogram are in the file and parse them out
startFinder <- scan(metricsFile, what="character", sep="\n", quiet=TRUE, blank.lines.skip=FALSE)

firstBlankLine=0

for (i in 1:length(startFinder))
{
        if (startFinder[i] == "") {
                if (firstBlankLine==0) {
                        firstBlankLine=i+1
                } else {
                        secondBlankLine=i+1
                        break
                }
        }
}

metrics <- read.table(metricsFile, header=T, nrows=2, sep="\t", skip=firstBlankLine)
histogram <- read.table(metricsFile, header=T, sep="\t", skip=secondBlankLine)

coverages = rbind(histogram$coverage, histogram$coverage)
counts = rbind(histogram$count_WHOLE_GENOME, histogram$count_NON_ZERO_REGIONS)
labels = c("Whole Genome", "Non-Zero Regions")
colors = c("blue", "green")

ymins = c();
ymaxs = c();
percentOfMeans = c()
percentCovereds = c();

for (i in 1:2) {
	coverage = coverages[i,];
	count = counts[i,];

	coverage = coverage[!is.na(count)];
	count = count[!is.na(count)];

	meanCoverage = as.numeric(metrics$MEAN_COVERAGE[i]);
	percentOfMean <- coverage / meanCoverage; # x-axis
	percentCovered <- rep(0, length(count)); # y-axis

	# must do a cumulative sum of percentCovered
	totalCount = sum(as.numeric(count));
	for (j in 1:length(percentCovered)) {
		percentCovered[j] = sum(as.numeric(count[j:length(percentCovered)])) / totalCount;
	}

	ymin = percentCovered[round(meanCoverage+1)]
	ymax = min(100,max(percentCovered));

	ymins = append(ymins, ymin);
	ymaxs = append(ymaxs, ymax);
	percentOfMeans = append(percentOfMeans, list(percentOfMean));
	percentCovereds = append(percentCovereds, list(percentCovered));
}

ymin = min(0, min(ymins, na.rm=T));
ymax = max(ymaxs, na.rm=T);

# Then plot the histogram as a PDF
pdf(outputFile);

plot(x=c(0, 1.0),
		y=c(ymin, ymax),
		xlim=c(0, 1.0),
		ylim=c(ymin, ymax),
		type="n",
		main=paste("WGS Base Coverage Plot", ifelse(is.na(bamFile),"",paste("\nin file",bamFile))," ",ifelse(subtitle == "","",paste("(",subtitle,")",sep="")),sep=""),
		xlab="Fold Coverage of Mean",
		ylab="% of Bases Covered");

for (i in 1:2) {
	label = labels[i];
	color = colors[i]
	percentOfMean = percentOfMeans[[i]];
	percentCovered = percentCovereds[[i]];

	lines(percentOfMean, percentCovered, col=color, lwd=5);
}

legend(x="topright", legend=labels, lwd=5, col=colors);

dev.off()

"###
        }
        _ => return None,
    };
    Some(script.as_bytes())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn blank_environment_defers_to_the_property() {
        let mut r = RExecutor::default();
        let key = JStr::from("RUPICARD_EMPTY_KEY_FOR_EXECUTOR_TEST");
        r.env_var = Some(key.clone());
        r.system_properties.insert(key.clone(), JStr::from("TrUe"));
        assert!(r.runningInGatkLiteDocker().unwrap());
        r.system_properties.insert(key, JStr::from(" true "));
        assert!(!r.runningInGatkLiteDocker().unwrap());
        assert!(!StringUtil::isBlank(Some("\u{00a0}")));
        assert!(StringUtil::isBlank(Some("\u{001d}\u{3000}")));
    }
    #[test]
    fn failed_command_keeps_the_original_units() {
        let key = JStr::from_slice(&[0xd800]);
        assert_eq!(native_text(&key), "?");
        let message = command_failure(&[JStr::from(R_EXE), key]);
        assert_eq!(message.as_units()[message.as_units().len() - 2], 0xd800);
    }
    #[test]
    fn argument_array_is_checked_before_the_file() {
        let e = RExecutor::default()
            .executeFromFile(None, None)
            .unwrap_err();
        assert_eq!(e.class(), NULL_POINTER);
        assert!(
            e.getMessage()
                .unwrap()
                .to_string_lossy()
                .contains("arguments")
        );
    }
    #[test]
    fn unknown_script_rejected_before_temp_creation() {
        let r = RExecutor::default();
        assert_eq!(
            r.writeScriptFile(Some(&JStr::from("missing")))
                .unwrap_err()
                .class(),
            "java.lang.IllegalArgumentException"
        );
        assert!(r.writeScriptFile(None).unwrap_err().getMessage().is_none());
    }
    #[test]
    fn builtin_names_are_exact() {
        assert_eq!(
            stock_script("picard/analysis/checkRInstallation.R")
                .unwrap()
                .len(),
            168
        );
        assert!(stock_script("/picard/analysis/checkRInstallation.R").is_none());
    }
    #[test]
    fn last_directory_is_scoped_and_isolated() {
        let root = std::env::temp_dir().join(format!("rupicard-rdir-{}", std::process::id()));
        std::fs::create_dir(&root).unwrap();
        let first = root.join("one");
        let second = root.join("two");
        let old = RExecutor::default().temp_dir;
        {
            let _outer = ScriptDirectory::for_command(&[
                first.display().to_string(),
                second.display().to_string(),
            ]);
            assert!(first.is_dir() && second.is_dir());
            assert_eq!(RExecutor::default().temp_dir, second);
            assert_eq!(
                std::thread::spawn(|| RExecutor::default().temp_dir)
                    .join()
                    .unwrap(),
                old
            );
            {
                let _inner = ScriptDirectory::for_command(&[first.display().to_string()]);
                assert_eq!(RExecutor::default().temp_dir, first);
            }
            assert_eq!(RExecutor::default().temp_dir, second);
        }
        assert_eq!(RExecutor::default().temp_dir, old);
        std::fs::remove_dir(first).unwrap();
        std::fs::remove_dir(second).unwrap();
        std::fs::remove_dir(root).unwrap();
    }
}
