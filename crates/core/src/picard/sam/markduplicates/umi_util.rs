//! Port of `picard/sam/markduplicates/UmiUtil.java` (owner: T15).

use super::util::abstract_mark_duplicates_command_line_program::Options;
use super::util::read_ends_for_mark_duplicates::End;
use crate::helpers::hts_records as hts;
use crate::picard::picard_exception::picard_exception;
use ruhtsjdk::htsjdk::samtools::{SAMRecord, SAMUtils, SAMUtilsError};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{functions, runtime};

fn bottom(rec: &SAMRecord) -> Result<bool, SAMUtilsError> {
    if rec.getReadUnmappedFlag() || rec.getMateUnmappedFlag()? {
        return Ok(false);
    }
    let reference = rec.getReferenceIndex()?;
    let mate = rec.getMateReferenceIndex()?;
    let earlier = if reference != mate {
        reference < mate
    } else {
        let pos = if rec.getReadNegativeStrandFlag() {
            rec.getUnclippedEnd()?
        } else {
            rec.getUnclippedStart()?
        };
        let other = if rec.getMateNegativeStrandFlag()? {
            SAMUtils::getMateUnclippedEnd(rec)?
        } else {
            SAMUtils::getMateUnclippedStart(rec)?
        };
        pos <= other
    };
    Ok(rec.getFirstOfPairFlag()? != earlier)
}

fn umi<T: Transport>(ch: &mut Channel<T>, rec: &SAMRecord, opts: &Options) -> Result<Value, Fault> {
    let Some(tag) = &opts.barcodes[0] else {
        return Ok(Value::Null);
    };
    let Some(umi) = rec
        .getStringAttribute(tag)
        .map_err(|e| hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned)))?
    else {
        return Ok(Value::Null);
    };
    if !umi.bytes().all(|b| b"ATCGNatcgn-".contains(&b)) {
        return Err(picard_exception(
            ch,
            &JavaString::of(
                "UMI found with illegal characters.  UMIs must match the regular expression ^[ATCGNatcgn-]*$.",
            ),
        ));
    }
    if opts.duplex {
        let fields: Vec<_> = umi.trim_end_matches('-').split('-').collect();
        let [left, right] = fields[..] else {
            return Err(picard_exception(
                ch,
                &JavaString::of(&format!(
                    "Duplex UMIs must be of the form X-Y where X and Y are equal length UMIs, for example AT-GA.  Found UMI, {umi}"
                )),
            ));
        };
        if bottom(rec).map_err(|e| hts::exception(ch, e.className(), Some(e.getMessage())))? {
            return Ok(Value::Str(JavaString::of(&format!("{right}-{left}"))));
        }
    }
    Ok(Value::Str(JavaString::of(umi)))
}

#[derive(Default)]
pub(crate) struct Barcodes {
    primary: Vec<[Value; 1]>,
    reads: Vec<Value>,
    slots: Vec<(usize, usize)>,
    bytes: usize,
}

impl Barcodes {
    pub fn push<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        rec: &SAMRecord,
        opts: &Options,
        first: bool,
    ) -> Result<(), Fault> {
        let main = umi(ch, rec, opts)?;
        let slot = if first { 1 } else { 2 };
        if let Some(tag) = &opts.barcodes[slot]
            && let Some(value) = rec.getStringAttribute(tag).map_err(|e| {
                hts::exception(ch, e.className(), e.getMessageOrNull().map(str::to_owned))
            })?
        {
            self.slots.push((self.primary.len(), slot));
            self.reads.push(Value::Str(JavaString::of(value)));
            self.bytes += value.len() * 2 + 16;
        }
        if let Value::Str(ref value) = main {
            self.bytes += value.len() * 2;
        }
        self.primary.push([main]);
        self.bytes += 128;
        Ok(())
    }

    pub fn full(&self, caps: &Caps) -> bool {
        self.primary.len() >= caps.records.min(4096) as usize || self.bytes >= caps.bytes as usize
    }

    pub fn fill<'a, T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        ends: impl Iterator<Item = &'a mut End>,
    ) -> Result<(), Fault> {
        let hashes = functions::hashes(ch, caps, &self.primary)?;
        // EstimateLibraryComplexity.getReadBarcodeValue uses String.hashCode,
        // not Objects.hash. Java SE 17 Formatter's %h asks the JVM for
        // hashCode as hex. Do this for the whole column in one request.
        let mut read_hashes = vec![[0; 2]; hashes.len()];
        if !self.reads.is_empty() {
            let text = runtime::format(ch, &"%h\n".repeat(self.reads.len()), &self.reads)?
                .to_string_lossy();
            if text.lines().count() != self.slots.len() {
                return Err(Fault::Internal("wrong barcode column length".into()));
            }
            for (&(i, slot), s) in self.slots.iter().zip(text.lines()) {
                read_hashes[i][slot - 1] = u32::from_str_radix(s, 16)
                    .map_err(|_| Fault::Internal("bad barcode hash".into()))?
                    as i32;
            }
        }
        for ((e, hash), [one, two]) in ends.zip(hashes).zip(read_hashes) {
            e.barcode = [hash, one, two];
        }
        self.primary.clear();
        self.reads.clear();
        self.slots.clear();
        self.bytes = 0;
        Ok(())
    }
}
