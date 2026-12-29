//! Replace the header using Picard's distinct BAM and record-copy paths.
use crate::helpers::{
    exceptions::{self, sam_exception},
    hts_records::AlignmentIo,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::{
    NativeResult, check_files, check_files_read_before, refuse_input,
};
use ruhtsjdk::htsjdk::samtools::{
    BamFileIoUtils, SAMFileHeader, SamReader, SamReaderFactory, SamReaderType, SortOrder,
    ValidationStringency,
    cram::{build::CramIO, io::InputStreamUtils, structure::Container},
};
use std::{fs::File, io::BufReader, path::Path, sync::Arc};

#[derive(Clone, Copy, Debug, Default)]
pub struct ReplaceSamHeader;

#[allow(non_snake_case)]
impl ReplaceSamHeader {
    pub fn doWork(input: &str, source: &str, output: &str, io: &AlignmentIo) -> NativeResult<()> {
        check_files(&[input], Some(output))?;
        check_files_read_before(&[source], output)?;
        let header = Self::getHeaderFromFile(source, io)?;
        if BamFileIoUtils::isBamFile(Some(Path::new(input))) {
            if io.index && header.getSortOrder() == SortOrder::coordinate {
                // An index that cannot be written is no error, see `GatherBamFiles::doWork`.
                refuse_input([input], format!("{output}.bai"))?;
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
            return Err(exceptions::error(
                "picard.PicardException",
                format!(
                    "Sort orders of INPUT ({order}) and HEADER ({}) do not agree.",
                    header.getSortOrder()
                ),
            )
            .into());
        }
        let header = Arc::new(header);
        let mut writer = io.writer(header.clone(), true, output)?;
        let mut progress = progress_logger("ReplaceSamHeader", 1_000_000, "Processed", "records");
        for item in reader.iterator()? {
            let mut rec = item?;
            rec.setHeader(header.clone())?;
            progress.addAndRecord(rec, |r| writer.addAlignment(r))?;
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
        BamFileIoUtils::reheaderBamFileWithOptions(header, input, output, io.md5, io.index)
            .map_err(sam_exception)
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
