//! Optional sequence dictionaries used by standalone feature commands.
use ruhtsjdk::htsjdk::{
    samtools::SAMSequenceDictionary, variant::utils::SAMSequenceDictionaryExtractor,
};
pub(crate) fn dictionary(path: Option<&str>) -> std::io::Result<Option<SAMSequenceDictionary>> {
    path.map(SAMSequenceDictionaryExtractor::extractDictionary)
        .transpose()
        .map(Option::flatten)
}
