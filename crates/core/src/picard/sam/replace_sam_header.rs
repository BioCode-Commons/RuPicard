//! Replace the header using Picard's distinct BAM and record-copy paths.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files, check_output_alias};
use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SAMFileHeader, SAMFileWriter, SAMFileWriterFactory, SamReader,
    SamReaderFactory, SamReaderType, ValidationStringency,
    cram::{build::CramIO, io::InputStreamUtils, structure::Container},
};
use std::{fs::File, io::BufReader, path::Path, sync::Arc};

#[derive(Clone, Copy, Debug, Default)]
pub struct ReplaceSamHeader;

#[allow(non_snake_case)]
impl ReplaceSamHeader {
    pub fn doWork(input: &str, source: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        Self::doWorkWithAsyncWriter(input, source, output, io, false)
    }
    /// GATK enables asynchronous SAM/BAM writers; standalone Picard does not.
    /// Keep that host policy separate from the BAM block-copy implementation.
    pub fn doWorkWithAsyncWriter(
        input: &str,
        source: &str,
        output: &str,
        io: &AlignmentIo,
        asynchronous: bool,
    ) -> NativeResult<()> {
        check_files(&[input, source], Some(output))?;
        let block_copy = BamFileIoUtils::isBamFile(Some(Path::new(input)));
        if io.md5 {
            let digest = format!("{output}.md5");
            // The writer owns MD5 creation on close, after copying records.
            // Protect inputs without moving that failure ahead of traversal.
            check_output_alias(&[input, source], &digest)?;
        }
        let header = Self::getHeaderFromFile(source, io)?;
        if block_copy {
            if io.index {
                check_output_alias(&[input, source], &format!("{output}.bai"))?;
            }
            Self::blockCopyReheader(input, output, io, &header)
        } else {
            // OUTPUT was checked above. Let the writer open its index and
            // finalize its digest at the original lifecycle points.
            io.check_writer_aliases(input, output)?;
            Self::standardReheader(input, output, io, header, asynchronous)
        }
    }
    fn standardReheader(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        header: SAMFileHeader,
        asynchronous: bool,
    ) -> NativeResult<()> {
        let mut config = io.clone();
        config.policy = "SILENT".into();
        let mut reader = config.reader(input)?;
        let order = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .getSortOrder();
        if order != header.getSortOrder() {
            return Err(format!(
                "Sort orders of INPUT ({order}) and HEADER ({}) do not agree.",
                header.getSortOrder()
            )
            .into());
        }
        let header = Arc::new(header);
        let mut writer: Box<dyn SAMFileWriter> = if asynchronous {
            let mut factory = SAMFileWriterFactory::new();
            factory
                .setUseAsyncIo(true)
                .setCreateIndex(io.index)
                .setCreateMd5File(io.md5)
                .setCompressionLevel(io.compression)
                .setTempDirectory(io.tmp.as_deref());
            if let Some(limit) = io.max_records {
                factory.setMaxRecordsInRam(limit);
            }
            Box::new(factory.makeWriter(header.clone(), true, output, io.reference.as_deref())?)
        } else {
            io.writer(header.clone(), true, output)?
        };
        for item in reader.iterator()? {
            let mut rec = item?;
            rec.setHeader(header.clone())?;
            writer.addAlignment(rec)?;
        }
        writer.close()?;
        let _ = reader.close();
        Ok(())
    }
    fn blockCopyReheader(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        header: &SAMFileHeader,
    ) -> NativeResult<()> {
        BamFileIoUtils::reheaderBamFileWithOptions(header, input, output, io.md5, io.index)?;
        Ok(())
    }
    fn getHeaderFromFile(file: &str, io: &AlignmentIo) -> NativeResult<SAMFileHeader> {
        if SamReaderType::CRAM_TYPE.hasValidFileExtension(Some(file)) {
            // Only consume the CRAM file header and first container. No reference is needed.
            let mut stream = InputStreamUtils::fromReader(BufReader::new(File::open(file)?));
            let header = CramIO::readCramHeader(&mut stream)?;
            return Ok(Container::readSAMFileHeaderContainer(
                &header.getCRAMVersion(),
                &mut stream,
                Some(file),
            )?);
        }
        Ok(SamReaderFactory::makeDefault()
            .setValidationStringency(ValidationStringency::valueOf(&io.policy)?)
            .getFileHeader(file)?)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::{
        fs,
        path::PathBuf,
        sync::atomic::{AtomicUsize, Ordering},
    };

    struct Fixture(PathBuf);
    impl Fixture {
        fn new() -> Self {
            static NEXT: AtomicUsize = AtomicUsize::new(0);
            let p = std::env::temp_dir().join(format!(
                "replace-header-sidecars-{}-{}",
                std::process::id(),
                NEXT.fetch_add(1, Ordering::Relaxed)
            ));
            fs::create_dir(&p).unwrap();
            let h = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\n@SQ\tSN:chr2\tLN:20\n";
            fs::write(
                p.join("input.sam"),
                format!("{h}pair\t65\tchr1\t1\t60\t4M\tchr2\t5\t0\tACGT\tIIII\n"),
            )
            .unwrap();
            fs::write(p.join("header.sam"), h).unwrap();
            fs::write(
                p.join("missing.sam"),
                "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\n",
            )
            .unwrap();
            Self(p)
        }
        fn run(&self, header: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
            ReplaceSamHeader::doWork(
                self.0.join("input.sam").to_str().unwrap(),
                self.0.join(header).to_str().unwrap(),
                self.0.join(output).to_str().unwrap(),
                io,
            )
        }
    }
    impl Drop for Fixture {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn md5_directory_is_reported_on_close_after_complete_output() {
        let f = Fixture::new();
        fs::create_dir(f.0.join("output.bam.md5")).unwrap();
        let io = AlignmentIo {
            md5: true,
            ..AlignmentIo::default()
        };
        let error = f.run("header.sam", "output.bam", &io).unwrap_err();
        assert!(error.to_string().contains("Is a directory"));
        let mut reader = io.reader(f.0.join("output.bam").to_str().unwrap()).unwrap();
        let mut records = reader.iterator().unwrap();
        let record = records.next().unwrap().unwrap();
        assert_eq!(
            record.getSAMString().unwrap().trim_end(),
            "pair\t65\tchr1\t1\t60\t4M\tchr2\t5\t0\tACGT\tIIII"
        );
        assert!(records.next().is_none());
    }

    #[test]
    fn missing_mate_precedes_md5_close_and_index_failure_opens_output() {
        let f = Fixture::new();
        fs::create_dir(f.0.join("missing.bam.md5")).unwrap();
        let io = AlignmentIo {
            md5: true,
            ..AlignmentIo::default()
        };
        let error = f.run("missing.sam", "missing.bam", &io).unwrap_err();
        assert_eq!(
            error.to_string(),
            "Reference index for 'chr2' not found in sequence dictionary."
        );
        assert_eq!(fs::metadata(f.0.join("missing.bam")).unwrap().len(), 0);
        fs::create_dir(f.0.join("indexed.bai")).unwrap();
        let io = AlignmentIo {
            index: true,
            ..AlignmentIo::default()
        };
        let error = f.run("header.sam", "indexed.bam", &io).unwrap_err();
        assert!(error.to_string().contains("Not creating BAM index"));
        assert_eq!(fs::metadata(f.0.join("indexed.bam")).unwrap().len(), 0);
    }

    #[test]
    fn deferred_sidecar_checks_keep_header_alias_protected() {
        let f = Fixture::new();
        let header = f.0.join("header.sam");
        let before = fs::read(&header).unwrap();
        fs::hard_link(&header, f.0.join("alias.bam.md5")).unwrap();
        let io = AlignmentIo {
            md5: true,
            ..AlignmentIo::default()
        };
        assert!(f.run("header.sam", "alias.bam", &io).is_err());
        assert!(!f.0.join("alias.bam").exists());
        assert_eq!(fs::read(header).unwrap(), before);
    }

    #[test]
    fn record_copy_preserves_mate_names_with_both_writer_policies() {
        let f = Fixture::new();
        let input = f.0.join("input.sam");
        let header = f.0.join("header.sam");
        fs::write(&input, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\n@SQ\tSN:chr2\tLN:20\npair\t65\tchr1\t1\t60\t4M\tchr2\t5\t0\tACGT\tIIII\tXX:Z:keep\n").unwrap();
        fs::write(
            &header,
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr2\tLN:20\n@SQ\tSN:chr1\tLN:20\n",
        )
        .unwrap();
        let io = AlignmentIo {
            index: true,
            md5: true,
            ..AlignmentIo::default()
        };
        for asynchronous in [false, true] {
            let output = f.0.join(format!("result-{asynchronous}.bam"));
            ReplaceSamHeader::doWorkWithAsyncWriter(
                input.to_str().unwrap(),
                header.to_str().unwrap(),
                output.to_str().unwrap(),
                &io,
                asynchronous,
            )
            .unwrap();
            let mut reader = io.reader(output.to_str().unwrap()).unwrap();
            let mut iter = reader.iterator().unwrap();
            let record = iter.next().unwrap().unwrap();
            assert_eq!(record.getReferenceIndex().unwrap(), 1);
            assert_eq!(record.getMateReferenceIndex().unwrap(), 0);
            assert_eq!(
                record.getSAMString().unwrap().trim_end(),
                "pair\t65\tchr1\t1\t60\t4M\tchr2\t5\t0\tACGT\tIIII\tXX:Z:keep"
            );
            assert!(iter.next().is_none());
            drop(iter);
            assert!(reader.hasIndex());
            let mut query = SamReader::queryAlignmentStart(&mut reader, "chr1", 1).unwrap();
            assert_eq!(
                query.next().unwrap().unwrap().getSAMString().unwrap(),
                record.getSAMString().unwrap()
            );
            assert!(query.next().is_none());
            let digest = fs::read_to_string(format!("{}.md5", output.display())).unwrap();
            assert_eq!(
                digest,
                ruhtsjdk::htsjdk::samtools::util::SequenceUtil::calculateMD5String(
                    &fs::read(&output).unwrap()
                )
            );
            assert!(fs::metadata(output.with_extension("bai")).unwrap().len() > 8);
        }
    }

    #[test]
    fn malformed_first_record_abandons_pending_output_in_both_hosts() {
        let f = Fixture::new();
        let input = f.0.join("invalid.sam");
        let header = f.0.join("header.sam");
        let h = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:20\n";
        fs::write(&input, format!("{h}not\ta\tSAM\n")).unwrap();
        fs::write(&header, h).unwrap();
        let io = AlignmentIo {
            md5: true,
            ..AlignmentIo::default()
        };
        for asynchronous in [false, true] {
            let output = f.0.join(format!("invalid-{asynchronous}.bam"));
            let error = ReplaceSamHeader::doWorkWithAsyncWriter(
                input.to_str().unwrap(),
                header.to_str().unwrap(),
                output.to_str().unwrap(),
                &io,
                asynchronous,
            )
            .unwrap_err();
            assert!(error.to_string().contains("Not enough fields"));
            assert_eq!(fs::metadata(&output).unwrap().len(), 0);
            assert!(!Path::new(&format!("{}.md5", output.display())).exists());
        }
    }
}
