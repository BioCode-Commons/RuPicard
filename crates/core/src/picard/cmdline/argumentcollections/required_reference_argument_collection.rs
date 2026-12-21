//! Port of `picard/cmdline/argumentcollections/RequiredReferenceArgumentCollection.java`
//! (owner: S0C). Barclay fills the stock object; its methods are in
//! [`super::reference_argument_collection`].

/// The class, which declares `REFERENCE_SEQUENCE` (its `Log` name too).
pub const CLASS: &str = "picard.cmdline.argumentcollections.RequiredReferenceArgumentCollection";

use super::reference_argument_collection::{
    HtsPath, ReferenceArgumentCollection, ReferencePath, reference_path,
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{path::PathBuf, rc::Rc};

#[allow(non_snake_case)]
#[derive(Default)]
pub struct RequiredReferenceArgumentCollection {
    pub REFERENCE_SEQUENCE: Option<Rc<HtsPath>>,
}

impl ReferenceArgumentCollection for RequiredReferenceArgumentCollection {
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
