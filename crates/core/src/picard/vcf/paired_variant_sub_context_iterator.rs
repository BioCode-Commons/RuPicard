//! Port of picard/vcf/PairedVariantSubContextIterator.java.
use crate::picard::cmdline::command_line_program::NativeResult;
use ruhtsjdk::htsjdk::{
    samtools::{SAMSequenceDictionary, util::IteratorError},
    variant::variantcontext::{VariantContext, VariantContextComparator},
};

pub type VariantRows<'a> = Box<dyn Iterator<Item = NativeResult<VariantContext>> + 'a>;

struct Peek<'a> {
    rows: VariantRows<'a>,
    sample: &'a str,
    head: Option<VariantContext>,
}
impl<'a> Peek<'a> {
    fn open(mut rows: VariantRows<'a>, sample: &'a str) -> NativeResult<Self> {
        let head = rows.next().transpose()?;
        Ok(Self { rows, sample, head })
    }
    fn take(&mut self) -> NativeResult<VariantContext> {
        let current = self
            .head
            .take()
            .ok_or(IteratorError::NoSuchElementException)?;
        // Picard's PeekableIterator reads ahead before subsetting the record.
        self.head = self.rows.next().transpose()?;
        Ok(current.subContextFromSample(self.sample)?)
    }
}

pub struct PairedVariantSubContextIterator<'a> {
    left: Peek<'a>,
    right: Peek<'a>,
    comparator: VariantContextComparator,
}

#[allow(non_snake_case)]
impl<'a> PairedVariantSubContextIterator<'a> {
    pub fn new(
        left: VariantRows<'a>,
        left_sample: &'a str,
        right: VariantRows<'a>,
        right_sample: &'a str,
        dict: Option<&SAMSequenceDictionary>,
    ) -> NativeResult<Self> {
        let left = Peek::open(left, left_sample)?;
        let right = Peek::open(right, right_sample)?;
        let dictionary=dict.ok_or("java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.SAMSequenceDictionary.getSequences()\" because \"dictionary\" is null")?;
        let comparator = VariantContextComparator::fromDictionary(dictionary)?;
        Ok(Self {
            left,
            right,
            comparator,
        })
    }
    pub fn hasNext(&self) -> bool {
        self.left.head.is_some() || self.right.head.is_some()
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&mut self) -> NativeResult<VcfTuple> {
        if !self.hasNext() {
            return Err(
                "java.lang.IllegalStateException: next() called while hasNext() is false.".into(),
            );
        }
        let order = match (&self.left.head, &self.right.head) {
            (Some(a), Some(b)) => self.comparator.compare(a, b)?,
            (None, Some(_)) => 1,
            (Some(_), None) => -1,
            _ => return Err("java.lang.IllegalStateException: BUG: Both contexts empty.".into()),
        };
        Ok(if order == 0 {
            VcfTuple::both(self.left.take()?, self.right.take()?)
        } else if order < 0 {
            VcfTuple::withLeft(self.left.take()?, None)
        } else {
            VcfTuple::withRight(None, self.right.take()?)
        })
    }
    pub fn remove(&self) -> NativeResult<()> {
        Err(IteratorError::UnsupportedOperationException(None).into())
    }
}

pub struct VcfTuple {
    pub left_variant_context: Option<VariantContext>,
    pub right_variant_context: Option<VariantContext>,
}

#[allow(non_snake_case)]
impl VcfTuple {
    fn new(
        left_variant_context: Option<VariantContext>,
        right_variant_context: Option<VariantContext>,
    ) -> Self {
        Self {
            left_variant_context,
            right_variant_context,
        }
    }
    pub fn both(left: VariantContext, right: VariantContext) -> Self {
        Self::new(Some(left), Some(right))
    }
    pub fn withRight(left: Option<VariantContext>, right: VariantContext) -> Self {
        Self::new(left, Some(right))
    }
    pub fn withLeft(left: VariantContext, right: Option<VariantContext>) -> Self {
        Self::new(Some(left), right)
    }
}
