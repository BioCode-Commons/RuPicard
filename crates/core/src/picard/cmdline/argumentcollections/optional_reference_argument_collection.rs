//! Port of `picard/cmdline/argumentcollections/OptionalReferenceArgumentCollection.java`
//! (owner: S0C). Barclay fills the stock object, whose default is
//! `htsjdk.samtools.Defaults.REFERENCE_FASTA`; its methods are in
//! [`super::reference_argument_collection`].

/// The class, which declares `REFERENCE_SEQUENCE` (its `Log` name too).
pub const CLASS: &str = "picard.cmdline.argumentcollections.OptionalReferenceArgumentCollection";

use super::reference_argument_collection::{
    HtsPath, ReferenceArgumentCollection, ReferencePath, absolute, new_path, reference_path,
};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{
    path::{Path, PathBuf},
    rc::Rc,
};

#[allow(non_snake_case)]
#[derive(Default)]
pub struct OptionalReferenceArgumentCollection {
    pub REFERENCE_SEQUENCE: Option<Rc<HtsPath>>,
}

impl OptionalReferenceArgumentCollection {
    /// Use the configured Defaults.REFERENCE_FASTA when supplied. With no
    /// properties set, the pinned HTSJDK default is null (Default::default).
    pub fn with_default(file: Option<&Path>) -> JResult<Self> {
        let sequence = file.map(|p| new_path(Some(&absolute(p)?))).transpose()?;
        Ok(Self {
            REFERENCE_SEQUENCE: sequence,
        })
    }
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
