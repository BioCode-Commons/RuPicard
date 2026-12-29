//! Port of `picard/util/QuerySortedReadPairIteratorUtil.java` (owner: U-SAMUTIL).

use crate::helpers::exceptions::{self, null};
use ruhtsjdk::htsjdk::samtools::{SAMRecord, util::PeekableIterator};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{cell::RefCell, rc::Rc};

pub type SharedRead = Rc<RefCell<SAMRecord>>;
#[derive(Default, Clone)]
pub struct ReadPair {
    pub read1: Option<SharedRead>,
    pub read2: Option<SharedRead>,
}

pub struct QuerySortedReadPairIteratorUtil;
#[allow(non_snake_case)]
impl QuerySortedReadPairIteratorUtil {
    pub fn getNextReadPair<I>(
        mut iterator: Option<&mut PeekableIterator<I>>,
    ) -> JResult<Option<ReadPair>>
    where
        I: Iterator,
        I::Item: Clone + Into<Option<SharedRead>>,
    {
        let Some(first) = Self::getNextUsableRead(iterator.as_deref_mut(), false)? else {
            return Ok(None);
        };
        let next = Self::getNextUsableRead(iterator.as_deref_mut(), true)?;
        let matches = if let Some(r) = next {
            let record = r.borrow();
            let name=record.tryGetReadName().map_err(exceptions::record_error)?.ok_or_else(||null("Cannot invoke \"String.equals(Object)\" because the return value of \"htsjdk.samtools.SAMRecord.getReadName()\" is null"))?;
            Some(name)
                == first
                    .borrow()
                    .tryGetReadName()
                    .map_err(exceptions::record_error)?
        } else {
            false
        };
        let read2 = if matches {
            Self::getNextUsableRead(iterator, false)?
        } else {
            None
        };
        Ok(Some(ReadPair {
            read1: Some(first),
            read2,
        }))
    }
    pub fn getNextUsableRead<I>(
        iterator: Option<&mut PeekableIterator<I>>,
        just_peek: bool,
    ) -> JResult<Option<SharedRead>>
    where
        I: Iterator,
        I::Item: Clone + Into<Option<SharedRead>>,
    {
        let it=iterator.ok_or_else(||null("Cannot invoke \"htsjdk.samtools.util.PeekableIterator.hasNext()\" because \"iterator\" is null"))?;
        while it.hasNext() {
            // Java's PeekableIterator uses a null lookahead as end-of-input.
            let Some(read) = it.peek().cloned().and_then(Into::into) else {
                return Ok(None);
            };
            let rejected = {
                let r = read.borrow();
                r.getReadFailsVendorQualityCheckFlag() || r.isSecondaryOrSupplementary()
            };
            if rejected {
                it.next();
                continue;
            }
            return Ok(if just_peek {
                Some(read)
            } else {
                it.next().and_then(Into::into)
            });
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use QuerySortedReadPairIteratorUtil as Pairs;
    fn r(name: Option<&str>, flags: i32) -> SharedRead {
        let mut record = SAMRecord::new(None);
        record.setReadName(name);
        record.setFlags(flags);
        Rc::new(RefCell::new(record))
    }
    #[test]
    fn skip_rejected_reads_even_on_peek() {
        let first = r(Some("a"), 4);
        let next = r(Some("a"), 0);
        let input = vec![
            r(None, 0x200),
            first.clone(),
            r(None, 0x100),
            r(None, 0x800),
            next.clone(),
        ];
        let mut it = PeekableIterator::new(input.into_iter());
        assert!(Rc::ptr_eq(
            &Pairs::getNextUsableRead(Some(&mut it), true)
                .unwrap()
                .unwrap(),
            &first
        ));
        let pair = Pairs::getNextReadPair(Some(&mut it)).unwrap().unwrap();
        assert!(Rc::ptr_eq(&pair.read1.unwrap(), &first));
        assert!(Rc::ptr_eq(&pair.read2.unwrap(), &next));
        assert!(Pairs::getNextReadPair(Some(&mut it)).unwrap().is_none());
    }
    #[test]
    fn null_next_name_is_rejected_after_consuming_the_first_read() {
        let empty = r(None, 0);
        let mut it = PeekableIterator::new(
            vec![r(Some("a"), 0), empty.clone(), r(Some("b"), 0)].into_iter(),
        );
        assert!(Pairs::getNextReadPair(Some(&mut it)).is_err());
        assert!(Rc::ptr_eq(it.peek().unwrap(), &empty));
        assert!(
            Pairs::getNextReadPair(Some(&mut it))
                .unwrap()
                .unwrap()
                .read2
                .is_none()
        );
        assert_eq!(
            it.peek().unwrap().borrow().tryGetReadName().unwrap(),
            Some("b")
        );
    }
    #[test]
    fn null_item_stops_without_advancing_the_source() {
        let mut it = PeekableIterator::new(vec![None, Some(r(Some("b"), 0))].into_iter());
        assert!(Pairs::getNextReadPair(Some(&mut it)).unwrap().is_none());
        assert!(it.next().unwrap().is_none());
        assert!(Pairs::getNextReadPair(Some(&mut it)).unwrap().is_some());
    }
}
