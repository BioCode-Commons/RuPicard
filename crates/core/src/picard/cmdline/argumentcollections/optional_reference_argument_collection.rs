//! Port of `picard/cmdline/argumentcollections/OptionalReferenceArgumentCollection.java`
//! (owner: S0C). Barclay fills the stock object, whose default is
//! `htsjdk.samtools.Defaults.REFERENCE_FASTA`; its methods are in
//! [`super::reference_argument_collection`].

/// The class, which declares `REFERENCE_SEQUENCE` (its `Log` name too).
pub const CLASS: &str = "picard.cmdline.argumentcollections.OptionalReferenceArgumentCollection";
