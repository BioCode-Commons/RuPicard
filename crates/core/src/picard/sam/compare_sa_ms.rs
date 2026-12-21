//! Port of picard/sam/CompareSAMs.java (owner: T22).
#![allow(non_snake_case)]

use super::util::{
    sam_comparison::SamComparison,
    sam_comparison_argument_collection::SAMComparisonArgumentCollection,
};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SamReader, SamReaderError, SamReaderFactory, SamReaderFactoryError,
    metrics::{Header, MetricsFile},
};
use rupicard_jdk::java::{
    io::file::{absolute, file_name},
    lang::{j_str::JStr, throwable::ThrowableRef},
};
use std::{
    io::{self, Write},
    path::{Path, PathBuf},
    sync::Arc,
};

type Checked<T> = Result<T, ThrowableRef>;
const NPE: &str = "java.lang.NullPointerException";
const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";

fn fail(class: &'static str, msg: impl Into<JStr>) -> ThrowableRef {
    ThrowableRef::message(class, Some(Arc::new(msg.into())))
}
fn caused(class: &'static str, msg: &str, cause: ThrowableRef) -> ThrowableRef {
    ThrowableRef::with_cause(class, Some(Arc::new(JStr::from(msg))), Some(cause))
}
fn full(file: &Path) -> Checked<String> {
    absolute(file).map_err(|e| fail("java.io.IOException", e.to_string()))
}
fn reference_error(path: Option<&Path>, e: SamReaderFactoryError) -> ThrowableRef {
    // The Rust factory wraps unsupported extensions in SAMException and
    // preserves the native IO error for an unreadable FASTA.
    if let SamReaderFactoryError::Reader(SamReaderError::Indexing(cause)) = &e {
        if let Some(message) = cause.getMessage()
            && message.starts_with("File is not a supported reference file type: ")
        {
            return fail("java.lang.IllegalArgumentException", message);
        }
        if let Some(path) = path
            && let Some(io) = cause.getCause().and_then(|v| v.downcast_ref::<io::Error>())
            && let Some(name) = path.to_str()
        {
            let class = match io.kind() {
                io::ErrorKind::NotFound => Some("java.nio.file.NoSuchFileException"),
                io::ErrorKind::PermissionDenied => Some("java.nio.file.AccessDeniedException"),
                _ => None,
            };
            if let Some(class) = class {
                return caused(
                    "htsjdk.samtools.SAMException",
                    &format!("Error opening file: {name}"),
                    fail(class, name),
                );
            }
        }
    }
    ThrowableRef::message(
        e.className(),
        e.getMessage().map(|s| Arc::new(JStr::from(s))),
    )
}
fn opening(path: &Path, e: SamReaderFactoryError) -> ThrowableRef {
    // The JDK FileInputStream constructor reports these failures as
    // FileNotFoundException even when the file is a directory.
    if let SamReaderFactoryError::Reader(SamReaderError::Io(io)) = &e
        && matches!(
            io.kind(),
            io::ErrorKind::NotFound
                | io::ErrorKind::PermissionDenied
                | io::ErrorKind::IsADirectory
                | io::ErrorKind::NotADirectory
        )
    {
        let message = io.to_string();
        let reason = message.split(" (os error ").next().unwrap_or(&message);
        let msg = format!("{} ({reason})", path.display());
        let cause = fail("java.io.FileNotFoundException", msg.as_str());
        return caused(
            RUNTIME_IO,
            &format!("java.io.FileNotFoundException: {msg}"),
            cause,
        );
    }
    ThrowableRef::message(
        e.className(),
        e.getMessage().map(|s| Arc::new(JStr::from(s))),
    )
}

pub struct CompareSAMs {
    pub SAM_FILES: Option<Vec<Option<PathBuf>>>,
    pub OUTPUT: Option<PathBuf>,
    pub samComparisonArgumentCollection: Option<SAMComparisonArgumentCollection>,
    pub REFERENCE_SEQUENCE: Option<PathBuf>,
    pub headers: MetricsFile<i32>,
}
impl Default for CompareSAMs {
    fn default() -> Self {
        Self {
            SAM_FILES: None,
            OUTPUT: None,
            samComparisonArgumentCollection: Some(SAMComparisonArgumentCollection::default()),
            REFERENCE_SEQUENCE: None,
            headers: MetricsFile::new(),
        }
    }
}
impl CompareSAMs {
    pub fn file(raw: &str) -> PathBuf {
        PathBuf::from(file_name(raw))
    }
    pub fn doWork(&self) -> Checked<i32> {
        self.with_output(&mut io::stdout().lock())
    }
    fn with_output(&self, out: &mut impl Write) -> Checked<i32> {
        let mut factory = SamReaderFactory::makeDefault();
        factory
            .referenceSequenceNullable(self.REFERENCE_SEQUENCE.as_deref())
            .map_err(|e| reference_error(self.REFERENCE_SEQUENCE.as_deref(), e))?;
        let work = self.with_reader(&factory, 0, |left, a| {
            self.with_reader(&factory, 1, |right, b| {
                let comparison = SamComparison::try_with_output(
                    Some(left),
                    Some(right),
                    Some(JStr::from(full(a)?)),
                    Some(JStr::from(full(b)?)),
                    self.samComparisonArgumentCollection.as_ref(),
                    out,
                )?;
                if let Some(path) = self.OUTPUT.as_deref() {
                    let headers = self
                        .headers
                        .getHeaders()
                        .iter()
                        .map(|h| h.toString().map(JStr::from))
                        .collect::<Vec<_>>();
                    comparison.writeReportWithHeaders(Some(path), Some(&headers))?;
                }
                // PrintStream records errors without throwing them to the caller.
                let _ = writeln!(
                    out,
                    "SAM files {}.",
                    if comparison.areEqual() {
                        "match"
                    } else {
                        "differ"
                    }
                );
                let _ = out.flush();
                Ok(i32::from(!comparison.areEqual()))
            })
        });
        match work {
            Err(e) if e.class() == "java.io.IOException" => {
                Err(caused(RUNTIME_IO, "Error opening file", e))
            }
            other => other,
        }
    }
    // Nested closures open and close both resources in Java order. A
    // failure opening the second file still closes the first reader.
    fn with_reader(
        &self,
        factory: &SamReaderFactory,
        index: usize,
        work: impl FnOnce(&mut FactorySamReader<'static>, &Path) -> Checked<i32>,
    ) -> Checked<i32> {
        let files = self.SAM_FILES.as_deref().ok_or_else(|| {
            fail(
                NPE,
                r#"Cannot invoke "java.util.List.get(int)" because "this.SAM_FILES" is null"#,
            )
        })?;
        let path = files
            .get(index)
            .ok_or_else(|| {
                fail(
                    "java.lang.IndexOutOfBoundsException",
                    format!("Index {index} out of bounds for length {}", files.len()),
                )
            })?
            .as_deref()
            .ok_or_else(|| {
                fail(
                    NPE,
                    r#"Cannot invoke "java.nio.file.Path.getFileName()" because "samPath" is null"#,
                )
            })?;
        let mut reader = factory.open(path).map_err(|e| opening(path, e))?;
        let result = work(&mut reader, path);
        let closed = reader.close().map_err(|e| match e {
            SamReaderError::Io(io) => fail("java.io.IOException", io.to_string()),
            _ => ThrowableRef::message(
                e.className(),
                e.getMessage().map(|s| Arc::new(JStr::from(s))),
            ),
        });
        let code = result?;
        closed?;
        Ok(code)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn direct_argument_errors() {
        let mut cmd = CompareSAMs::default();
        assert_eq!(
            cmd.samComparisonArgumentCollection
                .unwrap()
                .LOW_MQ_THRESHOLD,
            3
        );
        assert_eq!(cmd.doWork().unwrap_err().class(), NPE);
        cmd.SAM_FILES = Some(Vec::new());
        assert_eq!(
            cmd.doWork().unwrap_err().class(),
            "java.lang.IndexOutOfBoundsException"
        );
        cmd.SAM_FILES = Some(vec![None]);
        assert_eq!(cmd.doWork().unwrap_err().class(), NPE);
        assert_eq!(CompareSAMs::file("a//b/"), PathBuf::from("a/b"));
    }
    #[test]
    fn opens_both_then_writes_before_printing() {
        let root = std::env::temp_dir().join(format!("compare-sams-unit-{}", std::process::id()));
        std::fs::create_dir(&root).unwrap();
        let input = root.join("a.sam");
        std::fs::write(
            &input,
            b"@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:a\tLN:50\nr1\t0\ta\t1\t25\t1M\t*\t0\t0\tT\tI\n",
        )
        .unwrap();
        let mut cmd = CompareSAMs {
            SAM_FILES: Some(vec![Some(input.clone())]),
            ..Default::default()
        };
        let mut out = Vec::new();
        assert_eq!(
            cmd.with_output(&mut out).unwrap_err().class(),
            "java.lang.IndexOutOfBoundsException"
        );
        cmd.SAM_FILES.as_mut().unwrap().push(Some(input.clone()));
        cmd.OUTPUT = Some(root.join("missing/a.txt"));
        assert_eq!(
            cmd.with_output(&mut out).unwrap_err().class(),
            "htsjdk.samtools.SAMException"
        );
        assert!(out.is_empty());
        let output = root.join("a.txt");
        cmd.OUTPUT = Some(output.clone());
        assert_eq!(cmd.with_output(&mut out).unwrap(), 0);
        assert_eq!(out, b"SAM files match.\n");
        let text = std::fs::read_to_string(&output).unwrap();
        assert!(text.contains("## METRICS CLASS\tpicard.sam.SamComparisonMetric\n"));
        assert!(text.contains("\t1\t0\t0\t0\t0\t0\t0\t0\tY\n"));
        cmd.samComparisonArgumentCollection = None;
        assert_eq!(cmd.with_output(&mut out).unwrap_err().class(), NPE);
        assert_eq!(out, b"SAM files match.\n");
        std::fs::remove_file(output).unwrap();
        std::fs::remove_file(input).unwrap();
        std::fs::remove_dir(root).unwrap();
    }
}
