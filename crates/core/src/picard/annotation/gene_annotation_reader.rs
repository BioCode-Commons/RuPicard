//! Port of `picard/annotation/GeneAnnotationReader.java` (owner: T29).

use super::ref_flat_reader::{GeneDetector, RefFlatReader};
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::path::Path;

pub struct GeneAnnotationReader;
impl GeneAnnotationReader {
    #[allow(non_snake_case)]
    pub fn loadRefFlat(file: Option<&Path>, dictionary: Option<&[JStr]>) -> JResult<GeneDetector> {
        RefFlatReader::load(file, dictionary)
    }
}
