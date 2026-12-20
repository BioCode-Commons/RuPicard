//! Port of `picard/sam/MergeBamAlignment.java` (owner: T20).
use super::{abstract_alignment_merger, sam_alignment_merger::merge};
use crate::helpers::{hts_records as hts, hts_records2 as bam, hts_sort::info};
use crate::picard::cmdline::command_line_program::{Clp, CommonArguments, Program};
use rupicard_boundary::{
    channel::{Channel, Fault, Transport},
    value::Value,
    wire::JavaString,
};
use rupicard_spi::{bytes, functions::JavaRandom, runtime};

const CLASS: &str = "picard.sam.MergeBamAlignment";
pub(super) const MERGER: &str = "picard.sam.SamAlignmentMerger";
#[derive(Default)]
pub struct MergeBamAlignment;

pub(super) struct Options {
    pub unmapped: String,
    pub aligned: String,
    pub reference: String,
    pub output: String,
    pub mode: String,
    pub gaps: i32,
    pub retain: Vec<String>,
    pub adapters: bool,
    pub overlap: bool,
    pub mc: bool,
    pub proper: bool,
    pub secondary: bool,
    pub only: bool,
    pub bisulfite: bool,
    pub common: CommonArguments,
}
pub(super) fn log<T: Transport>(
    ch: &mut Channel<T>,
    class: &str,
    level: runtime::Level,
    msg: &str,
) -> Result<(), Fault> {
    runtime::log(ch, class, level, None, &[Value::Str(JavaString::of(msg))])?;
    ch.flush()
}
impl<T: Transport> Program<T> for MergeBamAlignment {
    fn do_work(&mut self, clp: &mut Clp<'_, T>) -> Result<i32, Fault> {
        let Value::List(paths) = hts::field(clp, CLASS, "ALIGNED_BAM")? else {
            return Err(Fault::Internal("missing ALIGNED_BAM".into()));
        };
        let [Value::File(path)] = paths.as_slice() else {
            return Err(Fault::Internal("expected one aligned file".into()));
        };
        let Value::Enum { name, .. } = hts::field(clp, CLASS, "PRIMARY_ALIGNMENT_STRATEGY")? else {
            return Err(Fault::Internal("missing strategy".into()));
        };
        let Value::Int(gaps) = hts::field(clp, CLASS, "MAX_INSERTIONS_OR_DELETIONS")? else {
            return Err(Fault::Internal("missing gap limit".into()));
        };
        let Value::List(tags) = hts::field(clp, CLASS, "ATTRIBUTES_TO_RETAIN")? else {
            return Err(Fault::Internal("missing retain list".into()));
        };
        let opts = Options {
            aligned: path.to_string_lossy(),
            unmapped: hts::file(clp, CLASS, "UNMAPPED_BAM")?,
            reference: clp
                .reference_sequence
                .as_ref()
                .and_then(JavaString::to_string_exact)
                .ok_or_else(|| Fault::Internal("missing reference".into()))?,
            output: hts::file(clp, CLASS, "OUTPUT")?,
            mode: name.to_string_lossy(),
            gaps,
            retain: tags
                .into_iter()
                .map(|v| match v {
                    Value::Str(s) => Ok(s.to_string_lossy()),
                    _ => Err(Fault::Internal("non-string tag".into())),
                })
                .collect::<Result<_, _>>()?,
            adapters: bam::flag(clp, CLASS, "CLIP_ADAPTERS")?,
            overlap: bam::flag(clp, CLASS, "CLIP_OVERLAPPING_READS")?,
            mc: bam::flag(clp, CLASS, "ADD_MATE_CIGAR")?,
            proper: bam::flag(clp, CLASS, "ALIGNER_PROPER_PAIR_FLAGS")?,
            secondary: bam::flag(clp, CLASS, "INCLUDE_SECONDARY_ALIGNMENTS")?,
            only: bam::flag(clp, CLASS, "ALIGNED_READS_ONLY")?,
            bisulfite: bam::flag(clp, CLASS, "IS_BISULFITE_SEQUENCE")?,
            common: hts::common(clp)?,
        };
        let ch = &mut *clp.ch;
        bytes::assert_file_is_readable(ch, &JavaString::of(&opts.unmapped))?;
        bytes::assert_file_is_writable(ch, &JavaString::of(&opts.output))?;
        bytes::assert_file_is_readable(ch, &JavaString::of(&opts.reference))?;
        let mut rng = JavaRandom::new(1, &hts::order_caps(ch)?);
        let result = match merge(ch, &opts, &mut rng, false) {
            Err(Fault::Thrown(t))
                if runtime::token_instanceof(ch, t.id, "java.lang.IllegalStateException")? =>
            {
                let why = t
                    .message()
                    .map_or_else(|| "null".into(), JavaString::to_string_lossy);
                runtime::token_release(ch, t.id)?;
                log(
                    ch,
                    MERGER,
                    runtime::Level::Warning,
                    &format!(
                        "Exception merging bam alignment - attempting to sort aligned reads and try again: {why}"
                    ),
                )?;
                merge(ch, &opts, &mut rng, true)
            }
            result => result,
        };
        rng.release(ch)?;
        let (aligned, unmapped) = result?;
        info(
            ch,
            abstract_alignment_merger::CLASS,
            &format!(
                "Wrote {aligned} alignment records and {} unmapped reads.",
                if opts.only { 0 } else { unmapped }
            ),
        )?;
        Ok(0)
    }
}
