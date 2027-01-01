//! Port of `picard/cmdline/argumentcollections/OptionalReferenceArgumentCollection.java`
//! (owner: S0C). Barclay fills the stock object, whose default is
//! `htsjdk.samtools.Defaults.REFERENCE_FASTA`; its methods are in
//! [`super::reference_argument_collection`].

/// The class, which declares `REFERENCE_SEQUENCE` (its `Log` name too).
pub const CLASS: &str = "picard.cmdline.argumentcollections.OptionalReferenceArgumentCollection";

use super::reference_argument_collection::{
    HtsPath, ReferenceArgumentCollection, ReferencePath, reference_path,
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{path::PathBuf, rc::Rc};

#[allow(non_snake_case)]
#[derive(Default)]
pub struct OptionalReferenceArgumentCollection {
    pub REFERENCE_SEQUENCE: Option<Rc<HtsPath>>,
}

impl ReferenceArgumentCollection for OptionalReferenceArgumentCollection {
    fn getReferenceFile(&self) -> JResult<Option<PathBuf>> {
        Self::getFileSafe(self.REFERENCE_SEQUENCE.as_deref(), Some(CLASS))
    }
    fn getReferencePath(&self) -> JResult<Option<ReferencePath>> {
        self.REFERENCE_SEQUENCE
            .as_deref()
            .map(reference_path)
            .transpose()
    }
    fn getHtsPath(&self) -> JResult<Option<Rc<HtsPath>>> {
        Ok(self.REFERENCE_SEQUENCE.clone())
    }
}
