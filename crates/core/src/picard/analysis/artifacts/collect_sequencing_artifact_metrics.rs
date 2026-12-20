//! Port of `picard/analysis/artifacts/CollectSequencingArtifactMetrics.java` (owner: T13).

use super::artifact_counter::{Counter, Output};
use crate::helpers::hts_metrics2::{Pass, pair_error, run};
use crate::helpers::hts_metrics3::{bounds, integer, set_order};
use crate::helpers::hts_records::field;
use crate::picard::analysis::single_pass_sam_program::boolean;
use crate::picard::cmdline::command_line_program::{Clp, Program};
use crate::picard::picard_exception::picard_exception;
use crate::picard::sam::markduplicates::util::abstract_mark_duplicates_command_line_program::caps;
use ruhtsjdk::htsjdk::samtools::{SAMFileHeader, SAMRecord};
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{bytes, functions, runtime};
use std::collections::BTreeMap;

const CLASS: &str = "picard.analysis.artifacts.CollectSequencingArtifactMetrics";
const SUMMARY: &str = concat!(
    "SAMPLE_ALIAS\tLIBRARY\tREF_BASE\tALT_BASE\tTOTAL_QSCORE\tWORST_CXT\tWORST_CXT_QSCORE\t",
    "WORST_PRE_CXT\tWORST_PRE_CXT_QSCORE\tWORST_POST_CXT\tWORST_POST_CXT_QSCORE\tARTIFACT_NAME"
);
const FILES: [(&str, &str, &str); 5] = [
    (
        ".pre_adapter_summary_metrics",
        "SequencingArtifactMetrics$PreAdapterSummaryMetrics",
        SUMMARY,
    ),
    (
        ".pre_adapter_detail_metrics",
        "SequencingArtifactMetrics$PreAdapterDetailMetrics",
        concat!(
            "SAMPLE_ALIAS\tLIBRARY\tREF_BASE\tALT_BASE\tCONTEXT\t",
            "PRO_REF_BASES\tPRO_ALT_BASES\tCON_REF_BASES\tCON_ALT_BASES\tERROR_RATE\tQSCORE"
        ),
    ),
    (
        ".bait_bias_summary_metrics",
        "SequencingArtifactMetrics$BaitBiasSummaryMetrics",
        SUMMARY,
    ),
    (
        ".bait_bias_detail_metrics",
        "SequencingArtifactMetrics$BaitBiasDetailMetrics",
        concat!(
            "SAMPLE_ALIAS\tLIBRARY\tREF_BASE\tALT_BASE\tCONTEXT\t",
            "FWD_CXT_REF_BASES\tFWD_CXT_ALT_BASES\tREV_CXT_REF_BASES\tREV_CXT_ALT_BASES\tFWD_ERROR_RATE\tREV_ERROR_RATE\tERROR_RATE\tQSCORE"
        ),
    ),
    (
        ".error_summary_metrics",
        "ErrorSummaryMetrics",
        "REF_BASE\tALT_BASE\tSUBSTITUTION\tREF_COUNT\tALT_COUNT\tSUBSTITUTION_RATE",
    ),
];

#[derive(Default)]
pub struct CollectSequencingArtifactMetrics;
impl<T: Transport> Program<T> for CollectSequencingArtifactMetrics {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        run::<Collector, _>(clp)
    }
}

pub(crate) struct Collector {
    sample: String,
    order: Vec<String>,
    counters: BTreeMap<String, Counter>,
    paths: [JavaString; 5],
    min_q: i32,
    min_mq: i32,
    min_insert: i32,
    max_insert: i32,
    unpaired: bool,
    duplicates: bool,
    failed: bool,
    oq: bool,
    tandem: bool,
    size: usize,
}

impl Pass for Collector {
    const USES_NO_REF_READS: bool = false;
    fn setup<T: Transport>(
        clp: &mut Clp<'_, T>,
        header: &SAMFileHeader,
        _: &JavaString,
        output: &JavaString,
    ) -> Result<Self, Fault> {
        let ext = match field(clp, CLASS, "FILE_EXTENSION")? {
            Value::Str(s) => s.to_string_lossy(),
            _ => String::new(),
        };
        let paths = FILES.map(|(suffix, _, _)| JavaString::of(&format!("{output}{suffix}{ext}")));
        for p in &paths {
            bytes::assert_file_is_writable(clp.ch, p)?;
        }
        let caps = caps(runtime::memory(clp.ch)?.max)?;
        let groups = header.getReadGroups();
        let sample = set_order(
            clp.ch,
            &caps,
            groups
                .iter()
                .map(|g| g.getSample().unwrap_or("UnknownSample").into())
                .collect(),
        )?
        .join(",");
        let libs = set_order(
            clp.ch,
            &caps,
            groups
                .iter()
                .map(|g| g.getLibrary().unwrap_or("UnknownLibrary").into())
                .collect(),
        )?;
        let mut h = functions::History::new();
        let slot = h.map(None);
        for lib in &libs {
            let key = h.key(functions::Key::Value(Value::str(lib)));
            h.put(slot, key);
        }
        h.ask(slot);
        let order = functions::orders(clp.ch, &caps, &[h])?[0][0]
            .iter()
            .map(|&i| libs[i as usize].clone())
            .collect();
        Ok(Self {
            sample,
            order,
            paths,
            counters: libs.into_iter().map(|l| (l, Counter::default())).collect(),
            min_q: integer(clp, CLASS, "MINIMUM_QUALITY_SCORE")?,
            min_mq: integer(clp, CLASS, "MINIMUM_MAPPING_QUALITY")?,
            min_insert: integer(clp, CLASS, "MINIMUM_INSERT_SIZE")?,
            max_insert: integer(clp, CLASS, "MAXIMUM_INSERT_SIZE")?,
            size: integer(clp, CLASS, "CONTEXT_SIZE")? as usize,
            unpaired: boolean(clp, CLASS, "INCLUDE_UNPAIRED")?,
            duplicates: boolean(clp, CLASS, "INCLUDE_DUPLICATES")?,
            failed: boolean(clp, CLASS, "INCLUDE_NON_PF_READS")?,
            tandem: boolean(clp, CLASS, "TANDEM_READS")?,
            oq: boolean(clp, CLASS, "USE_OQ")?,
        })
    }
    fn accept<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        r: &SAMRecord,
        reference: Option<&[u8]>,
    ) -> Result<(), Fault> {
        if (!self.failed && r.getReadFailsVendorQualityCheckFlag())
            || r.isSecondaryAlignment()
            || (!self.duplicates && r.getDuplicateReadFlag())
            || r.getReadUnmappedFlag()
            || r.getMappingQuality() < self.min_mq
        {
            return Ok(());
        }
        let size = r.getInferredInsertSize().wrapping_abs();
        if !self.unpaired
            && (!r.getReadPairedFlag()
                || size < self.min_insert
                || (self.max_insert != 0 && size > self.max_insert))
        {
            return Ok(());
        }
        let lib = r
            .getReadGroup()
            .map_err(|e| pair_error(ch, e.into()))?
            .and_then(|g| g.getLibrary())
            .unwrap_or("UnknownLibrary");
        let counter = self.counters.get_mut(lib).ok_or_else(|| {
            picard_exception(
                ch,
                &JavaString::of(&format!(
                    "Record contains library that is missing from header: {lib}"
                )),
            )
        })?;
        let reference =
            reference.ok_or_else(|| Fault::Internal("missing reference bases".into()))?;
        let bases = r.getReadBases().unwrap_or_default();
        let oq = if self.oq {
            r.getOriginalBaseQualities()
                .map_err(|e| pair_error(ch, e.into()))?
        } else {
            None
        };
        let quals = oq
            .as_deref()
            .or_else(|| r.getBaseQualities())
            .unwrap_or_default();
        let second = r.getReadPairedFlag()
            && r.getSecondOfPairFlag()
                .map_err(|e| pair_error(ch, e.into()))?;
        let con = r.getReadNegativeStrandFlag() ^ (second && !self.tandem);
        for b in r
            .getAlignmentBlocks()
            .map_err(|e| pair_error(ch, e.into()))?
        {
            for offset in 0..b.getLength() {
                let i = b.getReadStart().wrapping_add(offset).wrapping_sub(1) as usize;
                let q = *quals.get(i).ok_or_else(|| bounds(ch, i, quals.len()))? as i8;
                if i32::from(q) < self.min_q {
                    continue;
                }
                let base = bases
                    .get(i)
                    .ok_or_else(|| bounds(ch, i, bases.len()))?
                    .to_ascii_uppercase();
                if base == b'N' {
                    continue;
                }
                let pos = b.getReferenceStart().wrapping_add(offset).wrapping_sub(1) as usize;
                if pos < self.size || pos >= reference.len().saturating_sub(self.size) {
                    continue;
                }
                let context = &reference[pos - self.size..=pos + self.size];
                if context.iter().all(u8::is_ascii_alphabetic)
                    && !context.iter().any(|b| b.eq_ignore_ascii_case(&b'N'))
                {
                    counter.count(context, base, con);
                }
            }
        }
        Ok(())
    }
    fn finish<T: Transport>(self, clp: &mut Clp<'_, T>, _: &JavaString) -> Result<(), Fault> {
        let caps = caps(runtime::memory(clp.ch)?.max)?;
        let mut out = Output::default();
        for name in self.order {
            self.counters[&name].finish(clp.ch, &caps, &mut out, &self.sample, &name, self.size)?;
        }
        for i in [1, 0, 3, 2, 4] {
            if i == 4 {
                out.error_summary(clp.ch, &caps)?;
            }
            let (_, bean, columns) = FILES[i];
            std::mem::take(&mut out.files[i]).write(
                clp,
                &self.paths[i],
                &format!("picard.analysis.artifacts.{bean}"),
                columns,
                "",
            )?;
        }
        Ok(())
    }
}
