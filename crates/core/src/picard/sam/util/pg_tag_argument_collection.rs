//! Port of `picard/sam/util/PGTagArgumentCollection.java` (owner: S0C).

use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_spi::arguments::{self, Handle, Target};

/// The class.
pub const CLASS: &str = "picard.sam.util.PGTagArgumentCollection";

/// `ADD_PG_TAG_TO_READS` of the parsed collection.
pub fn add_pg_tag_to_reads<T: Transport>(
    ch: &mut Channel<T>,
    collection: Handle,
) -> Result<bool, Fault> {
    match arguments::field_get(ch, Target::Object(collection), CLASS, "ADD_PG_TAG_TO_READS")? {
        Value::Bool(b) => Ok(b),
        v => Err(Fault::Internal(format!("ADD_PG_TAG_TO_READS is {v:?}"))),
    }
}
