//! Port of `picard/illumina/IlluminaBasecallsToSam.java` (owner: T33C).

use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMReadGroupRecord, SortOrder};
use rupicard_boundary::channel::{Fault, Transport};
use rupicard_boundary::wire::JavaString;
use rupicard_spi::bytes;
use std::sync::Arc;

use super::{basecalls_converter::Conversion, cluster_data_to_sam_converter::Converter};
use crate::helpers::{
    hts_fastq::{flag, text},
    hts_illumina::{EXTRACT, info},
    hts_records,
};
use crate::picard::cmdline::command_line_program::{Clp, Program};

const CLASS: &str = "picard.illumina.IlluminaBasecallsToSam";

#[derive(Default)]
pub struct IlluminaBasecallsToSam;

impl<T: Transport> Program<T> for IlluminaBasecallsToSam {
    fn custom_command_line_validation(
        &mut self,
        clp: &mut Clp<'_, T>,
    ) -> Result<Option<Vec<Option<JavaString>>>, Fault> {
        if text(clp, EXTRACT, "READ_STRUCTURE")?.as_deref() == Some("25T8B25T") {
            return Ok(Some(vec![Some(JavaString::of(
                "BARCODE_PARAMS or LIBRARY_PARAMS is missing.  If READ_STRUCTURE contains a B (barcode) then either LIBRARY_PARAMS or BARCODE_PARAMS(deprecated) must be provided!",
            ))]));
        }
        Ok(None)
    }

    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let base = hts_records::file(clp, EXTRACT, "BASECALLS_DIR")?;
        bytes::assert_directory_is_readable(clp.ch, &JavaString::of(&base))?;
        let output = hts_records::file(clp, CLASS, "OUTPUT")?;
        let out = JavaString::of(&output);
        bytes::assert_file_is_writable(clp.ch, &out)?;
        let sorted = flag(clp, CLASS, "SORT")?;
        let run = text(clp, CLASS, "RUN_BARCODE")?
            .ok_or_else(|| Fault::Internal("missing run".into()))?;
        let id =
            text(clp, CLASS, "READ_GROUP_ID")?.unwrap_or_else(|| run.chars().take(5).collect());
        let group = format!("{id}.1");
        let structure = text(clp, EXTRACT, "READ_STRUCTURE")?.unwrap_or_default();
        // initialize and buildSamFileWriter both perform this check.
        bytes::assert_file_is_writable(clp.ch, &out)?;
        let mut rg = SAMReadGroupRecord::new(group.clone());
        rg.setSample(text(clp, CLASS, "SAMPLE_ALIAS")?.as_deref());
        rg.setLibrary(text(clp, CLASS, "LIBRARY_NAME")?.as_deref());
        rg.setPlatform(text(clp, CLASS, "PLATFORM")?.as_deref());
        rg.setPlatformUnit(Some(&format!("{run}.1")));
        rg.setSequencingCenter(text(clp, CLASS, "SEQUENCING_CENTER")?.as_deref());
        let mut header = SAMFileHeader::new();
        header.setSortOrder(if sorted {
            SortOrder::queryname
        } else {
            SortOrder::unsorted
        });
        header.addReadGroup(rg).map_err(Fault::Internal)?;
        let opts = hts_records::common(clp)?;
        let mut writer = hts_records::configured_writer(
            clp.ch,
            Arc::new(header),
            &output,
            &opts,
            sorted,
            true,
            None,
        )?;
        let job = Conversion::new(clp, CLASS, &base, sorted)?;
        let converter = Converter {
            run,
            group,
            molecular: structure == "25S8M25T",
        };
        info(
            clp.ch,
            CLASS,
            &format!("DONE_READING STRUCTURE IS {structure}"),
        )?;
        job.process(
            clp.ch,
            |ch, tile| converter.collect(ch, &job, tile),
            |ch, mut rec| writer.add(ch, &mut rec, &output),
        )?;
        writer.close(clp.ch, &output)?;
        Ok(0)
    }
}
