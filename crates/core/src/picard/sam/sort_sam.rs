use crate::helpers::hts_records::{self as hts, AlignmentIo};
use crate::picard::cmdline::command_line_program::{Clp, NativeResult, Program};
use ruhtsjdk::htsjdk::samtools::SamReader;
use ruhtsjdk::htsjdk::samtools::SortOrder as HeaderOrder;
use rupicard_boundary::channel::{Fault, Transport};
const CLASS: &str = "picard.sam.SortSam";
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
        io.check_conversion(input, output)?;
        let mut reader = io.reader(input)?;
        let cpus = if input.ends_with(".bam")
            && std::fs::metadata(input).is_ok_and(|m| m.is_file() && m.len() >= 1024 * 1024)
        {
            std::thread::available_parallelism().map_or(1, usize::from)
        } else {
            1
        };
        // A large affinity set can put decoder and consumer on separate
        // caches. Only pipeline coordinate reads on small processor sets.
        if io.policy == "SILENT"
            && cpus >= 3
            && (cpus <= 4 || order.getSortOrder() == HeaderOrder::queryname)
        {
            reader.prepare_sequential_bam_scan((cpus - 1).min(3));
        }
        let mut header = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .tryClone()?;
        header.setSortOrder(order.getSortOrder());
        let fresh_output = cpus >= 3
            && order.getSortOrder() == HeaderOrder::coordinate
            && output.ends_with(".bam")
            && std::fs::symlink_metadata(output)
                .is_err_and(|e| e.kind() == std::io::ErrorKind::NotFound);
        let mut writer = io.sort_writer(header, output, cpus.saturating_sub(1))?;
        // A coordinate sort does not consult optional tags. The private
        // iterator can keep verified attributes packed until the BAM sink.
        let retain = order.getSortOrder() == HeaderOrder::coordinate
            && matches!(io.policy.as_str(), "STRICT" | "LENIENT")
            && input.ends_with(".bam")
            && output.ends_with(".bam")
            && std::fs::metadata(input).is_ok_and(|m| m.is_file());
        let records = if retain {
            // Read ahead only for large files and fresh output. In particular,
            // opening a path that aliases the input may truncate the source.
            if fresh_output {
                reader.prepare_bam_inflate_ahead(2);
            }
            reader.coordinate_sort_iterator()?
        } else {
            reader.iterator()?
        };
        for record in records {
            writer.addAlignment(record?)?;
        }
        let _ = reader.close();
        writer.close()?;
        Ok(())
    }
}
impl<T: Transport> Program<T> for SortSam {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let (input, output) = hts::paths(clp, CLASS)?;
        let io = AlignmentIo::from_clp(clp)?;
        let rupicard_boundary::value::Value::Enum { name, .. } =
            hts::field(clp, CLASS, "SORT_ORDER")?
        else {
            return Err(Fault::InvalidInput("Missing SORT_ORDER".into()));
        };
        let order = SortOrder::new(&name.to_string_lossy())
            .map_err(|e| Fault::InvalidInput(e.to_string()))?;
        Self::doWork(&input, &output, order, &io)
            .map(|_| 0)
            .map_err(|e| Fault::InvalidInput(e.to_string()))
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
