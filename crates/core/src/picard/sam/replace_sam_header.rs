//! Replace the header using Picard's distinct BAM and record-copy paths.
use crate::helpers::hts_records::AlignmentIo;
use crate::picard::cmdline::command_line_program::{NativeResult, check_files};
use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SAMFileHeader, SamReader, SamReaderFactory, SamReaderType,
    ValidationStringency,
    cram::{build::CramIO, io::InputStreamUtils, structure::Container},
};
use std::{fs::File, io::BufReader, path::Path, sync::Arc};

#[derive(Clone, Copy, Debug, Default)]
pub struct ReplaceSamHeader;

#[allow(non_snake_case)]
impl ReplaceSamHeader {
    pub fn doWork(input: &str, source: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        check_files(&[input, source], Some(output))?;
        if io.md5 {
            check_files(&[input, source], Some(&format!("{output}.md5")))?;
        }
        let header = Self::getHeaderFromFile(source, io)?;
        if BamFileIoUtils::isBamFile(Some(Path::new(input))) {
            if io.index {
                check_files(&[input, source], Some(&format!("{output}.bai")))?;
            }
            Self::blockCopyReheader(input, output, io, &header)
        } else {
            io.check(input, output)?;
            Self::standardReheader(input, output, io, header)
        }
    }
    fn standardReheader(
        input: &str,
        output: &str,
        io: &AlignmentIo,
        header: SAMFileHeader,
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
        let mut writer = io.writer(header.clone(), true, output)?;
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
