//! Port of `picard/illumina/ClusterDataToSamConverter.java` (owner: T33C).

use ruhtsjdk::htsjdk::samtools::filter::{SamRecordFilter, SolexaNoiseFilter};
use ruhtsjdk::htsjdk::samtools::{
    SAMRecord, SAMRecordError, SAMRecordQueryNameComparator, SAMTagValue, SAMUtils,
};
use rupicard_boundary::channel::{Channel, Fault, Transport};

use super::basecalls_converter::Conversion;
use crate::helpers::{hts_fastq::record_error, hts_illumina::eamss};

pub(super) struct Converter {
    pub run: String,
    pub group: String,
    pub molecular: bool,
}

// Single-end ClippingUtility, the four default SAM adapters truncated to
// the maximum template length. INDEXED and DUAL_INDEXED agree here.
fn adapter(bases: &[u8]) -> Option<usize> {
    const ADAPTERS: [&[u8]; 3] = [
        b"AGATCGGAAGAGCACACGTCTGAACT",
        b"CTGTCTCTTATACACATCTCCGAGC",
        b"AGACCAAGTCTCTGCTACCGTANNN",
    ];
    ADAPTERS
        .iter()
        .find_map(|seq| super::basecalls_converter::clip(bases, seq))
}

impl Converter {
    pub fn collect<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        job: &Conversion,
        tile: u32,
    ) -> Result<Vec<SAMRecord>, Fault> {
        let pf = job.lane.filter(ch, tile)?;
        let positions = job.lane.positions(ch, tile)?;
        let index = if self.molecular {
            Some(job.lane.cycles(ch, tile, 26..=33, pf.len())?)
        } else {
            None
        };
        let calls = job.lane.cycles(ch, tile, 34..=58, pf.len())?;
        if positions.len() != pf.len() {
            return Err(Fault::Internal(
                "position count changed after preflight".into(),
            ));
        }
        let mut result = Vec::new();
        for (i, (flag, (x, y))) in pf.into_iter().zip(positions).enumerate() {
            if flag == 0 && !job.include_non_pf {
                continue;
            }
            let name = format!("{}:1:{tile}:{x}:{y}", self.run);
            let (bases, mut qualities) = calls.cluster(i);
            if job.apply_eamss {
                eamss(&bases, &mut qualities);
            }
            let clip = adapter(&bases);
            let mut rec = SAMRecord::new(None);
            rec.setReadName(name.as_str());
            rec.setReadBases(bases);
            rec.setBaseQualities(qualities);
            rec.setReadUnmappedFlag(true);
            rec.setReadFailsVendorQualityCheckFlag(flag == 0);
            if SolexaNoiseFilter::new()
                .filterOut(&rec)
                .map_err(|e| record_error(ch, e))?
            {
                rec.setAttribute("XN", SAMTagValue::Integer(1))
                    .map_err(|e| record_error(ch, SAMRecordError::Attribute(e)))?;
            }
            rec.setAttribute("RG", SAMTagValue::String(self.group.clone()))
                .map_err(|e| record_error(ch, SAMRecordError::Attribute(e)))?;
            if let Some(idx) = &index {
                let (b, mut q) = idx.cluster(i);
                if job.apply_eamss {
                    eamss(&b, &mut q);
                }
                let barcode = String::from_utf8(b).map_err(|e| Fault::Internal(e.to_string()))?;
                let quality = SAMUtils::phredToFastq(q.as_slice())
                    .map_err(|e| Fault::Internal(e.to_string()))?
                    .unwrap_or_default();
                for (tag, value) in [("RX", barcode), ("QX", quality)] {
                    rec.setAttribute(tag, SAMTagValue::String(value))
                        .map_err(|e| record_error(ch, SAMRecordError::Attribute(e)))?;
                }
            }
            if let Some(pos) = clip {
                rec.setAttribute("XT", SAMTagValue::Integer(pos as i32 + 1))
                    .map_err(|e| record_error(ch, SAMRecordError::Attribute(e)))?;
            }
            result.push(rec);
        }
        if job.sorted {
            result.sort_by(|a, b| {
                SAMRecordQueryNameComparator::compareReadNames(
                    a.getReadName().unwrap_or_default(),
                    b.getReadName().unwrap_or_default(),
                )
                .cmp(&0)
            });
        }
        Ok(result)
    }
}
