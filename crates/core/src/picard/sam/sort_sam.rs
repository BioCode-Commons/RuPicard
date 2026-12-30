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
        Self::sort(input, output, order, io)
            .map_err(|e| hts::alignment_error(e, io.md5.then_some(output)))
    }
    // A null level fails at the first Log call. The BAM writer logs as it
    // opens the block stream. For SAM, SortSam logs after reading all records.
    #[doc(hidden)]
    pub fn beforeNullLog(
        input: &str,
        output: &str,
        order: SortOrder,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        Self::before_null_log(input, output, order, io).map_err(|e| hts::alignment_error(e, None))
    }
    fn before_null_log(
        input: &str,
        output: &str,
        order: SortOrder,
        io: &AlignmentIo,
    ) -> NativeResult<()> {
        use ruhtsjdk::htsjdk::samtools::util::IOUtil;
        use std::io::Write;
        IOUtil::assertFileIsReadable(input)?;
        IOUtil::assertFileIsWritable(output)?;
        let mut reader = io.reader(input)?;
        let mut header = reader
            .getFileHeader()
            .ok_or("Missing SAM header")?
            .tryClone()?;
        header.setSortOrder(order.getSortOrder());
        let text = output.ends_with(".sam");
        if !text && !output.ends_with(".bam") {
            return Ok(());
        }
        // The original writer opens/truncates existing destinations too. Keep
        // input/reference/sidecar alias protection before touching any output.
        io.check_writer_aliases(input, output)?;
        let mut file = std::fs::File::create(output)?;
        if text {
            file.write_all(header.getSAMString().as_bytes())?;
        }
        drop(file);
        if text {
            use ruhtsjdk::htsjdk::samtools::SAMFileWriterImpl;
            let limit = io
                .max_records
                .unwrap_or_else(SAMFileWriterImpl::getDefaultMaxRecordsInRam);
            if limit <= 0 {
                return Err(
                    "java.lang.IllegalArgumentException: maxRecordsInRam must be > 0".into(),
                );
            }
            // The first spill initializes SnappyLoader, which logs before it
            // writes a run. Do not read beyond that failure or finish the sort.
            for record in reader.iterator()?.take(limit as usize + 1) {
                record?;
            }
        }
        Ok(())
    }
    fn sort(input: &str, output: &str, order: SortOrder, io: &AlignmentIo) -> NativeResult<()> {
        // Picard validates these paths and reads the header before writer setup.
        // The writer guard below protects the input, reference and sidecars.
        use ruhtsjdk::htsjdk::samtools::util::IOUtil;
        IOUtil::assertFileIsReadable(input)?;
        IOUtil::assertFileIsWritable(output)?;
        let mut reader = io.reader(input)?;
        io.check_writer_aliases(input, output)?;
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
        // On larger CPU sets SILENT still uses the ordinary iterator.
        // Inflate independent BGZF blocks ahead of that iterator without
        // moving record decoding, validation or lookahead off the caller.
        // Keep the existing small-CPU decode queue and alias guard intact.
        if fresh_output && (retain || (cpus > 4 && io.policy == "SILENT")) {
            reader.prepare_bam_inflate_ahead(2);
        }
        let records = if retain {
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
    fn null_log_leaves_partial_header_and_retains_alias_protection() {
        use std::{
            fs,
            sync::atomic::{AtomicUsize, Ordering},
        };
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let dir = std::env::temp_dir().join(format!(
            "sort-null-log-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&dir).unwrap();
        let header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\n";
        let sam = format!("{header}r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\n");
        let input = dir.join("input.sam");
        fs::write(&input, &sam).unwrap();
        let io = AlignmentIo::default();
        for existing in [false, true] {
            for ext in ["sam", "bam"] {
                let output = dir.join(format!("output-{existing}.{ext}"));
                if existing {
                    fs::write(&output, "SENTINEL").unwrap();
                }
                SortSam::beforeNullLog(
                    input.to_str().unwrap(),
                    output.to_str().unwrap(),
                    SortOrder::new("coordinate").unwrap(),
                    &io,
                )
                .unwrap();
                assert_eq!(
                    fs::read_to_string(output).unwrap(),
                    if ext == "sam" { header } else { "" }
                );
            }
        }
        let alias = dir.join("alias.sam");
        fs::hard_link(&input, &alias).unwrap();
        assert!(
            SortSam::beforeNullLog(
                input.to_str().unwrap(),
                alias.to_str().unwrap(),
                SortOrder::new("coordinate").unwrap(),
                &io
            )
            .is_err()
        );
        assert_eq!(fs::read_to_string(input).unwrap(), sam);
        fs::remove_dir_all(dir).unwrap();
    }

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
