use crate::helpers::{
    hts_records::AlignmentIo,
    lifecycle::log,
    progress::{RecordForms, progress_logger},
};
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::samtools::SamReader;
use ruhtsjdk::htsjdk::samtools::SortOrder as HeaderOrder;
#[derive(Clone, Copy, Debug, Default)]
pub struct SortSam;

#[derive(Clone, Copy, Debug)]
pub struct SortOrder {
    order: HeaderOrder,
    description: &'static str,
}
#[allow(non_snake_case)]
impl SortOrder {
    pub fn new(name: &str) -> NativeResult<Self> {
        let (order, description) = match name {
            "queryname" => (
                HeaderOrder::queryname,
                "Sorts according to the readname. This will place read-pairs and other derived reads (secondary and supplementary) adjacent to each other. Note that the readnames are compared lexicographically, even though they may include numbers. In paired reads, Read1 sorts before Read2.",
            ),
            "coordinate" => (
                HeaderOrder::coordinate,
                "Sorts primarily according to the SEQ and POS fields of the record. The sequence will sorted according to the order in the sequence dictionary, taken from from the header of the file. Within each reference sequence, the reads are sorted by the position. Unmapped reads whose mates are mapped will be placed near their mates. Unmapped read-pairs are placed after all the mapped reads and their mates.",
            ),
            "duplicate" => (
                HeaderOrder::duplicate,
                "Sorts the reads so that duplicates reads are adjacent. Required that the mate-cigar (MC) tag is present. The resulting will be sorted by library, unclipped 5-prime position, orientation, and mate's unclipped 5-prime position.",
            ),
            _ => {
                return Err(format!(
                    "Invalid SORT_ORDER {name}. Expected queryname, coordinate or duplicate"
                )
                .into());
            }
        };
        Ok(Self { order, description })
    }
    pub fn getSortOrder(&self) -> HeaderOrder {
        self.order
    }
    pub fn getHelpDoc(&self) -> &'static str {
        self.description
    }
}
#[allow(non_snake_case)]
impl SortSam {
    pub fn doWork(
        input: &str,
        output: &str,
        order: SortOrder,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        io.check(input, output)?;
        let mut reader = io.reader(input)?;
        let mut header = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .duplicate();
        header.setSortOrder(order.getSortOrder());
        let mut writer = io.writer(header, false, output)?;
        let written = progress_logger(
            "SortSam",
            10_000_000,
            "Wrote",
            "records from a sorting collection",
        );
        writer.setProgressLogger(Some(Box::new(written)));
        let mut progress = progress_logger("SortSam", 10_000_000, "Read", "records");
        for record in reader.iterator()? {
            progress.addAndRecord(record?, |r| writer.addAlignment(r))?;
        }
        log("SortSam").info(["Finished reading inputs, merging and writing to output now."]);
        let _ = reader.close();
        writer.close()?;
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn supported_order_names() {
        for name in ["queryname", "coordinate", "duplicate"] {
            let o = SortOrder::new(name).unwrap();
            assert_eq!(o.getSortOrder(), HeaderOrder::valueOf(name).unwrap());
            assert!(!o.getHelpDoc().is_empty());
        }
        assert!(SortOrder::new("unsorted").is_err());
        assert!(SortOrder::new("unknown").is_err());
    }
}
