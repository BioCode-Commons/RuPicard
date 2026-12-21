//! Port of `picard/sam/markduplicates/util/RepresentativeReadIndexerCodec.java` (owner: T15).

use super::read_ends_for_mark_duplicates_codec::{
    field, io_exception, missing_stream, read_first, write_ints,
};
use crate::picard::sam::util::representative_read_indexer::RepresentativeReadIndexer;
use rupicard_jdk::java::lang::throwable::JResult;
use std::io::{Read, Write};

#[derive(Default)]
pub struct RepresentativeReadIndexerCodec<'a> {
    input: Option<&'a mut dyn Read>,
    output: Option<&'a mut dyn Write>,
}

impl Clone for RepresentativeReadIndexerCodec<'_> {
    fn clone(&self) -> Self {
        Self::default()
    }
}

#[allow(non_snake_case)]
impl<'a> RepresentativeReadIndexerCodec<'a> {
    pub fn setOutputStream(&mut self, output: &'a mut dyn Write) {
        self.output = Some(output);
    }

    pub fn setInputStream(&mut self, input: &'a mut dyn Read) {
        self.input = Some(input);
    }

    pub fn getInputStream(&mut self) -> Option<&mut (dyn Read + 'a)> {
        self.input.as_deref_mut()
    }

    pub fn getOutputStream(&mut self) -> Option<&mut (dyn Write + 'a)> {
        self.output.as_deref_mut()
    }

    pub fn encode(&mut self, rni: &RepresentativeReadIndexer) -> JResult<()> {
        let out = self.getOutputStream().ok_or_else(|| missing_stream(
            r#"Cannot invoke "java.io.DataOutputStream.writeInt(int)" because "this.out" is null"#,
        ))?;
        write_ints(
            out,
            [
                rni.read_index_in_file,
                rni.set_size,
                rni.representative_read_index_in_file,
            ],
        )
        .map_err(io_exception)
    }

    pub fn decode(&mut self) -> JResult<Option<RepresentativeReadIndexer>> {
        let input = self.getInputStream().ok_or_else(|| {
            missing_stream(
                r#"Cannot invoke "java.io.DataInputStream.readInt()" because "this.in" is null"#,
            )
        })?;
        let Some(first) = read_first(input)? else {
            return Ok(None);
        };
        Ok(Some(RepresentativeReadIndexer {
            read_index_in_file: i32::from_be_bytes(first),
            set_size: i32::from_be_bytes(field(input)?),
            representative_read_index_in_file: i32::from_be_bytes(field(input)?),
        }))
    }
}
