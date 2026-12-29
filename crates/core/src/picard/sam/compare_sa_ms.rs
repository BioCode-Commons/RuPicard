//! Port of picard/sam/CompareSAMs.java (owner: T22).
#![allow(non_snake_case)]

use super::util::{
    sam_comparison::SamComparison,
    sam_comparison_argument_collection::SAMComparisonArgumentCollection,
};
use crate::helpers::exceptions::{self, caused, error, raised};
use ruhtsjdk::htsjdk::samtools::{
    FactorySamReader, SamReader, SamReaderError, SamReaderFactory,
    metrics::{Header, MetricsFile},
};
use rupicard_jdk::java::{
    io::file::{absolute, file_name},
    lang::{j_str::JStr, throwable::ThrowableRef},
};
use std::{
    io::Write,
    path::{Path, PathBuf},
};

type Checked<T> = Result<T, ThrowableRef>;
const NPE: &str = "java.lang.NullPointerException";
const RUNTIME_IO: &str = "htsjdk.samtools.util.RuntimeIOException";

fn full(file: &Path) -> Checked<String> {
    absolute(file).map_err(|e| raised("java.io.IOException", e.to_string()))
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
        self.with_output(&mut crate::helpers::lifecycle::system_out())
    }
    fn with_output(&self, out: &mut impl Write) -> Checked<i32> {
        let mut factory = SamReaderFactory::makeDefault();
        factory
            .referenceSequenceNullable(self.REFERENCE_SEQUENCE.as_deref())
            .map_err(|e| exceptions::of(&e))?;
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
            Err(e) if exceptions::is_subclass(e.class(), "java.io.IOException") => {
                Err(caused(error(RUNTIME_IO, "Error opening file"), e))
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
            raised(
                NPE,
                r#"Cannot invoke "java.util.List.get(int)" because "this.SAM_FILES" is null"#,
            )
        })?;
        let path = files
            .get(index)
            .ok_or_else(|| {
                raised(
                    "java.lang.IndexOutOfBoundsException",
                    format!("Index {index} out of bounds for length {}", files.len()),
                )
            })?
            .as_deref()
            .ok_or_else(|| {
                raised(
                    NPE,
                    r#"Cannot invoke "java.nio.file.Path.getFileName()" because "samPath" is null"#,
                )
            })?;
        let mut reader = factory.open(path).map_err(|e| exceptions::of(&e))?;
        let result = work(&mut reader, path);
        let closed = reader.close().map_err(|e| match e {
            SamReaderError::Io(io) => raised("java.io.IOException", io.to_string()),
            _ => exceptions::of(&e),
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
    /// Observed with Picard: the exception for either file has a second one as its cause.
    #[test]
    fn a_file_that_ends_too_early_fails_with_a_cause() {
        let root = std::env::temp_dir().join(format!("compare-cause-{}", std::process::id()));
        std::fs::create_dir(&root).unwrap();
        let read = format!(
            "r\t0\tc\t1\t60\t100M\t*\t0\t0\t{}\t{}\n",
            "A".repeat(100),
            "I".repeat(100)
        );
        let text = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\n{}",
            read.repeat(4000)
        );
        let (whole, cut) = (root.join("whole.sam"), root.join("cut.sam.gz"));
        std::fs::write(&whole, &text).unwrap();
        std::fs::write(&cut, exceptions::tests::gzip_without_end(&text)).unwrap();
        for files in [[&whole, &cut], [&cut, &whole]] {
            let command = CompareSAMs {
                SAM_FILES: Some(files.map(|file| Some(file.clone())).to_vec()),
                ..Default::default()
            };
            let error = command.with_output(&mut Vec::new()).unwrap_err();
            assert_eq!(error.class(), "htsjdk.samtools.util.RuntimeIOException");
            assert_eq!(
                error.getCause().unwrap().toString().to_string(),
                "java.io.EOFException: Unexpected end of ZLIB input stream"
            );
        }
        std::fs::remove_dir_all(root).unwrap();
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
