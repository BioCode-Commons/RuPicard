//! Port of `picard/sam/markduplicates/util/PhysicalLocationForMateCigarSet.java` (owner: T17).

use super::physical_location_for_mate_cigar::PhysicalLocationForMateCigar as Location;
use super::read_ends::ReadEnds;
use crate::picard::sam::util::physical_location::PhysicalLocation;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::{
    cell::RefCell,
    collections::{BTreeMap, HashMap, HashSet},
    rc::Rc,
};

pub type ReadEndHandle<T> = Rc<RefCell<T>>;

/// A live set with identity equality. The owning handle keeps each pointer
/// valid for the duration of its membership. Traversal uses insertion order
/// independently of allocation addresses and the hash table's bucket order.
#[derive(Debug)]
pub struct ReadEndSet<T> {
    identity: HashMap<*const RefCell<T>, usize>,
    entries: BTreeMap<usize, ReadEndHandle<T>>,
}

impl<T> Default for ReadEndSet<T> {
    fn default() -> Self {
        Self {
            identity: HashMap::new(),
            entries: BTreeMap::new(),
        }
    }
}

impl<T> ReadEndSet<T> {
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = &ReadEndHandle<T>> {
        self.entries.values()
    }

    pub fn contains(&self, end: &ReadEndHandle<T>) -> bool {
        self.identity.contains_key(&Rc::as_ptr(end))
    }

    pub fn insert(&mut self, end: &ReadEndHandle<T>) -> bool {
        use std::collections::hash_map::Entry;
        let Entry::Vacant(slot) = self.identity.entry(Rc::as_ptr(end)) else {
            return false;
        };
        let ordinal = self.entries.last_key_value().map_or(0, |(k, _)| k + 1);
        slot.insert(ordinal);
        self.entries.insert(ordinal, Rc::clone(end));
        true
    }

    pub fn remove(&mut self, end: &ReadEndHandle<T>) -> bool {
        let Some(k) = self.identity.remove(&Rc::as_ptr(end)) else {
            return false;
        };
        self.entries.remove(&k);
        true
    }

    pub fn clear(&mut self) {
        self.identity.clear();
        self.entries.clear();
    }
}

/// Picard tracks a set of location snapshots separately from the original
/// read objects. Mutating a read or the returned set cannot rewrite snapshots.
#[derive(Debug)]
pub struct PhysicalLocationForMateCigarSet<T = ReadEnds> {
    read_ends: Rc<RefCell<ReadEndSet<T>>>,
    physical_locations: HashSet<Location>,
}

impl<T: PhysicalLocation> Default for PhysicalLocationForMateCigarSet<T> {
    fn default() -> Self {
        Self::new()
    }
}

#[allow(non_snake_case)]
impl<T: PhysicalLocation> PhysicalLocationForMateCigarSet<T> {
    pub fn new() -> Self {
        Self {
            read_ends: Rc::default(),
            physical_locations: HashSet::new(),
        }
    }

    pub fn add<'a>(&mut self, end: impl Into<Option<&'a ReadEndHandle<T>>>) -> JResult<()>
    where
        T: 'a,
    {
        let end = end.into().ok_or_else(Location::null_record)?;
        let location = Location::new(&*end.borrow())?;
        if !self.physical_locations.contains(&location) {
            self.read_ends.borrow_mut().insert(end);
            self.physical_locations.insert(Location::new(&location)?);
        }
        Ok(())
    }

    pub fn size(&self) -> i32 {
        self.physical_locations.len() as i32
    }

    pub fn remove<'a>(&mut self, end: impl Into<Option<&'a ReadEndHandle<T>>>) -> JResult<()>
    where
        T: 'a,
    {
        let end = end.into().ok_or_else(Location::null_record)?;
        let location = Location::new(&*end.borrow())?;
        if self.physical_locations.contains(&location) {
            // A distinct end at the same coordinates removes only the snapshot.
            self.read_ends.borrow_mut().remove(end);
            self.physical_locations.remove(&location);
        }
        Ok(())
    }

    pub fn getReadEnds(&self) -> Rc<RefCell<ReadEndSet<T>>> {
        Rc::clone(&self.read_ends)
    }

    pub fn replace<'a>(
        &mut self,
        current: impl Into<Option<&'a ReadEndHandle<T>>>,
        other: impl Into<Option<&'a ReadEndHandle<T>>>,
    ) -> JResult<()>
    where
        T: 'a,
    {
        let current = current.into().ok_or_else(Location::null_record)?;
        let location = Location::new(&*current.borrow())?;
        if !self.physical_locations.contains(&location) {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some("Trying to replace something not in the set".into()),
            });
        }
        // Removing first is observable if constructing the second snapshot fails.
        self.remove(current)?;
        self.add(other)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn end() -> ReadEndHandle<ReadEnds> {
        Rc::default()
    }

    #[test]
    fn remove_same_location_distinct_record_leaves_the_original_member() {
        let mut s = PhysicalLocationForMateCigarSet::new();
        let (a, b) = (end(), end());
        let live = s.getReadEnds();
        s.add(&a).unwrap();
        s.add(&b).unwrap();
        assert_eq!(s.size(), 1);
        assert_eq!(live.borrow().len(), 1);
        assert!(!live.borrow().contains(&b));
        s.remove(&b).unwrap();
        assert_eq!(s.size(), 0);
        assert!(live.borrow().contains(&a));
        assert_eq!(
            s.replace(&a, &b).unwrap_err().class,
            "picard.PicardException"
        );
    }

    #[test]
    fn changing_coordinates_and_clearing_the_live_set_preserve_snapshots() {
        let mut s = PhysicalLocationForMateCigarSet::new();
        let a = end();
        s.add(&a).unwrap();
        a.borrow_mut().setX(9);
        s.add(&a).unwrap();
        assert_eq!(s.size(), 2);
        let live = s.getReadEnds();
        assert_eq!(live.borrow().len(), 1);
        live.borrow()
            .iter()
            .next()
            .unwrap()
            .borrow_mut()
            .is_optical_duplicate = true;
        assert!(a.borrow().is_optical_duplicate);
        live.borrow_mut().clear();
        assert_eq!(s.size(), 2);
        s.add(&a).unwrap();
        assert!(s.getReadEnds().borrow().is_empty());
    }

    #[test]
    fn replacement_keeps_the_existing_member_of_an_occupied_location() {
        let mut s = PhysicalLocationForMateCigarSet::new();
        let (a, b, c) = (end(), end(), end());
        a.borrow_mut().setY(42);
        s.add(&a).unwrap();
        s.add(&b).unwrap();
        s.replace(&a, &c).unwrap();
        let live = s.getReadEnds();
        assert_eq!(s.size(), 1);
        assert_eq!(live.borrow().len(), 1);
        assert!(live.borrow().contains(&b));
        let err = s.replace(&b, None).unwrap_err();
        assert_eq!(err.class, "java.lang.NullPointerException");
        assert_eq!(s.size(), 0);
        assert!(live.borrow().is_empty());
    }
}
