//! Port of `picard/sam/markduplicates/util/ReadEndsForMarkDuplicatesWithBarcodesCodec.java` (owner: T15).

use super::{
    read_ends_for_mark_duplicates_codec::{
        ReadEndsForMarkDuplicatesCodec, field, io_exception, write_ints,
    },
    read_ends_for_mark_duplicates_with_barcodes::ReadEndsForMarkDuplicatesWithBarcodes,
};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::any::Any;
use std::ops::{Deref, DerefMut};

#[derive(Default)]
pub struct ReadEndsForMarkDuplicatesWithBarcodesCodec<'a>(ReadEndsForMarkDuplicatesCodec<'a>);

impl Clone for ReadEndsForMarkDuplicatesWithBarcodesCodec<'_> {
    fn clone(&self) -> Self {
        // The Java subclass creates a fresh codec, losing forceSerialization.
        Self::default()
    }
}

impl<'a> Deref for ReadEndsForMarkDuplicatesWithBarcodesCodec<'a> {
    type Target = ReadEndsForMarkDuplicatesCodec<'a>;
    fn deref(&self) -> &Self::Target {
        &self.0
    }
}

impl DerefMut for ReadEndsForMarkDuplicatesWithBarcodesCodec<'_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.0
    }
}

impl ReadEndsForMarkDuplicatesWithBarcodesCodec<'_> {
    pub fn encode(&mut self, read: &dyn Any) -> JResult<()> {
        let Some(value) = read.downcast_ref::<ReadEndsForMarkDuplicatesWithBarcodes>() else {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some("Read was not a ReadEndsForMarkDuplicatesWithBarcodes".into()),
            });
        };
        self.0.encode(&value.read)?;
        let out = self
            .getOutputStream()
            .expect("parent encoder has written the common fields");
        write_ints(
            out,
            [
                value.barcode,
                value.read_one_barcode,
                value.read_two_barcode,
            ],
        )
        .map_err(io_exception)
    }

    pub fn decode(&mut self) -> JResult<Option<ReadEndsForMarkDuplicatesWithBarcodes>> {
        let Some(parent) = self.0.decode()? else {
            return Ok(None);
        };
        // The Java copy constructor deliberately leaves duplicateSetSize at -1.
        let mut value = ReadEndsForMarkDuplicatesWithBarcodes::from_read(&parent);
        let input = self
            .getInputStream()
            .expect("parent decoder has read the common fields");
        value.barcode = i32::from_be_bytes(field(input)?);
        value.read_one_barcode = i32::from_be_bytes(field(input)?);
        value.read_two_barcode = i32::from_be_bytes(field(input)?);
        Ok(Some(value))
    }
}
