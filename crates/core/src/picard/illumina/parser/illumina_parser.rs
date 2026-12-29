//! Port of picard/illumina/parser/IlluminaParser.java.
#![allow(non_snake_case)]

use super::{illumina_data::IlluminaData, illumina_data_type::IlluminaDataType};
use crate::helpers::exceptions::Outcome;
use rupicard_jdk::java::lang::throwable::JResult;

pub trait IlluminaParser {
    type Data: IlluminaData;
    fn seekToTile(&mut self, oneBasedTileNumber: i32) -> Outcome;
    fn next(&mut self) -> Outcome<Self::Data>;
    fn hasNext(&mut self) -> Outcome<bool>;
    fn getTileOfNextCluster(&mut self) -> Outcome<i32>;
    fn verifyData(&self, tiles: Option<&[Option<i32>]>, cycles: Option<&[i32]>) -> JResult<()>;
    fn supportedTypes(&self) -> &'static [IlluminaDataType];
    fn close(&mut self);
}
