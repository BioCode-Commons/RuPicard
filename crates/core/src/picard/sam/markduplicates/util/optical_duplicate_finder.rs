//! Port of `picard/sam/markduplicates/util/OpticalDuplicateFinder.java` (owner: T15).

use super::read_ends_for_mark_duplicates::{End, FR, RF};
use crate::picard::{sam::util::physical_location::PhysicalLocation, util::graph_utils::Graph};
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_jdk::java::lang::throwable::JResult;
use std::{collections::BTreeMap, io::Write, time::Instant};

pub(crate) const BASE: &str =
    "picard.sam.markduplicates.util.AbstractOpticalDuplicateFinderCommandLineProgram";

use crate::picard::sam::util::read_name_parser::ReadNameParser;
const DEFAULT_REGEX: &str = ReadNameParser::DEFAULT_READ_NAME_REGEX;

/// Coordinates are supplied by the caller. The regex controls whether optical
/// duplicate detection is enabled, even if locations have already been parsed.
#[derive(Clone, Debug)]
pub struct OpticalDuplicateFinder {
    pub optical_duplicate_pixel_distance: i32,
    pub parser: ReadNameParser,
    big_duplicate_set_size: i32,
    max_duplicate_set_size: i64,
}

impl Default for OpticalDuplicateFinder {
    fn default() -> Self {
        Self::new()
    }
}

fn same(a: &dyn PhysicalLocation, b: &dyn PhysicalLocation) -> bool {
    std::ptr::addr_eq(a, b)
}

// Evaluating the log arguments can fail for locations without a read group.
fn progress(loc: &dyn PhysicalLocation) -> JResult<()> {
    let _ = (loc.getReadGroup()?, loc.getX());
    Ok(())
}

#[allow(non_snake_case)]
impl OpticalDuplicateFinder {
    pub const DEFAULT_OPTICAL_DUPLICATE_DISTANCE: i32 = 100;
    pub const DEFAULT_BIG_DUPLICATE_SET_SIZE: i32 = 1000;
    pub const DEFAULT_MAX_DUPLICATE_SET_SIZE: i64 = 300000;

    pub fn setBigDuplicateSetSize(&mut self, size: i32) {
        self.big_duplicate_set_size = size
    }
    pub fn setMaxDuplicateSetSize(&mut self, size: i64) {
        // The upstream setter unconditionally assigns its input on the last line,
        // including zero and negative values.
        self.max_duplicate_set_size = size;
    }
    pub fn new() -> Self {
        Self::with_distance(
            Some(DEFAULT_REGEX),
            Self::DEFAULT_OPTICAL_DUPLICATE_DISTANCE,
            false,
        )
    }
    pub fn with_distance(regex: Option<&str>, distance: i32, log: bool) -> Self {
        Self::with_limit(regex, distance, Self::DEFAULT_MAX_DUPLICATE_SET_SIZE, log)
    }
    pub fn with_limit(regex: Option<&str>, distance: i32, max: i64, log: bool) -> Self {
        Self {
            parser: ReadNameParser::with_log(regex, log),
            optical_duplicate_pixel_distance: distance,
            big_duplicate_set_size: Self::DEFAULT_BIG_DUPLICATE_SET_SIZE,
            max_duplicate_set_size: max,
        }
    }

    pub fn findOpticalDuplicates(
        &self,
        list: &[&dyn PhysicalLocation],
        keeper: Option<&dyn PhysicalLocation>,
    ) -> JResult<Vec<bool>> {
        let mut flags = vec![false; list.len()];
        if self.parser.read_name_regex.is_none()
            || list.len() < 2
            || list.len() as i64 > self.max_duplicate_set_size
        {
            return Ok(flags);
        }
        let actual = Self::keeperOrNull(list, keeper);
        let log_progress = list.len() as i64 > i64::from(self.big_duplicate_set_size);
        // This cutoff tests the original keeper argument. An external keeper
        // can select the fast path even when it is absent from the list.
        let cutoff = if keeper.is_none() { 3 } else { 4 };
        if list.len() >= cutoff {
            self.getOpticalDuplicatesFlagWithGraph(list, actual, &mut flags, log_progress)?;
        } else {
            self.getOpticalDuplicatesFlagFast(list, actual, &mut flags, log_progress)?;
        }
        Ok(flags)
    }

    fn getOpticalDuplicatesFlagFast(
        &self,
        list: &[&dyn PhysicalLocation],
        keeper: Option<&dyn PhysicalLocation>,
        flags: &mut [bool],
        log_progress: bool,
    ) -> JResult<()> {
        let distance = self.optical_duplicate_pixel_distance;
        if let Some(k) = keeper {
            for (flag, &other) in flags.iter_mut().zip(list) {
                *flag = Self::closeEnough(k, other, distance)?;
            }
        }
        for (i, &lhs) in list.iter().enumerate() {
            if keeper.is_some_and(|k| same(k, lhs)) {
                continue;
            }
            if log_progress {
                progress(lhs)?;
            }
            for (j, &rhs) in list.iter().enumerate().skip(i + 1) {
                if keeper.is_some_and(|k| same(k, rhs)) || flags[i] && flags[j] {
                    continue;
                }
                if Self::closeEnough(lhs, rhs, distance)? {
                    let index = if flags[j] { i } else { j };
                    flags[index] = true;
                }
            }
        }
        Ok(())
    }

    fn getOpticalDuplicatesFlagWithGraph(
        &self,
        list: &[&dyn PhysicalLocation],
        keeper: Option<&dyn PhysicalLocation>,
        flags: &mut [bool],
        log_progress: bool,
    ) -> JResult<()> {
        let mut graph = Graph::<i32>::new();
        let mut groups = BTreeMap::<i32, Vec<usize>>::new();
        let mut keeper_index = None;
        for (i, &loc) in list.iter().enumerate() {
            // If the same object occurs repeatedly Java takes the last index.
            if keeper.is_some_and(|k| same(k, loc)) {
                keeper_index = Some(i);
            }
            if loc.hasLocation() {
                let key =
                    (i32::from(loc.getReadGroup()?) << 16).wrapping_add(i32::from(loc.getTile()));
                groups.entry(key).or_default().push(i);
            }
            graph.add_node(i as i32);
        }
        // Groups are disjoint. The order of the indices inside each group is
        // significant for the subsequent union operations.
        for group in groups.values().filter(|g| g.len() > 1) {
            Self::fillGraphFromAGroup(
                list,
                group,
                log_progress,
                self.optical_duplicate_pixel_distance,
                &mut graph,
            )?;
        }
        let clusters = graph.cluster();
        let mut representative = vec![None; list.len()];
        let keeper_cluster = keeper_index.map(|k| {
            let &(_, component) = clusters
                .iter()
                .find(|entry| *entry.0 as usize == k)
                .expect("each input has a graph node");
            representative[component as usize] = Some(k);
            component
        });
        for (&index, component) in clusters {
            let i = index as usize;
            let current = list[i];
            if log_progress {
                progress(current)?;
            }
            let chosen = &mut representative[component as usize];
            if let Some(previous) = *chosen
                && Some(i) != keeper_index
            {
                let old = list[previous];
                if keeper_cluster != Some(component)
                    && (current.getX() < old.getX()
                        || (current.getX() == old.getX() && current.getY() < old.getY()))
                {
                    flags[previous] = true;
                    *chosen = Some(i);
                } else {
                    flags[i] = true;
                }
            } else {
                *chosen = Some(i);
            }
        }
        Ok(())
    }

    fn fillGraphFromAGroup(
        list: &[&dyn PhysicalLocation],
        group: &[usize],
        log_progress: bool,
        distance: i32,
        graph: &mut Graph<i32>,
    ) -> JResult<()> {
        for (position, &i) in group.iter().enumerate() {
            if log_progress {
                progress(list[i])?;
            }
            for &j in &group[position + 1..] {
                if Self::closeEnoughShort(list[i], list[j], distance) {
                    graph.add_edge(i as i32, j as i32);
                }
            }
        }
        Ok(())
    }

    fn keeperOrNull<'a>(
        list: &[&dyn PhysicalLocation],
        keeper: Option<&'a dyn PhysicalLocation>,
    ) -> Option<&'a dyn PhysicalLocation> {
        keeper.filter(|&k| k.hasLocation() && list.iter().any(|&loc| same(loc, k)))
    }

    fn closeEnough(
        lhs: &dyn PhysicalLocation,
        rhs: &dyn PhysicalLocation,
        distance: i32,
    ) -> JResult<bool> {
        Ok(!same(lhs, rhs)
            && lhs.hasLocation()
            && rhs.hasLocation()
            && lhs.getReadGroup()? == rhs.getReadGroup()?
            && lhs.getTile() == rhs.getTile()
            && Self::closeEnoughShort(lhs, rhs, distance))
    }

    fn closeEnoughShort(
        lhs: &dyn PhysicalLocation,
        rhs: &dyn PhysicalLocation,
        distance: i32,
    ) -> bool {
        // Java's Math.abs(Integer.MIN_VALUE) is still negative.
        !same(lhs, rhs)
            && lhs.getX().wrapping_sub(rhs.getX()).wrapping_abs() <= distance
            && lhs.getY().wrapping_sub(rhs.getY()).wrapping_abs() <= distance
    }
}

// Existing callers store coordinates on the temporary sorting record.
#[allow(non_snake_case)]
impl PhysicalLocation for End {
    fn getReadGroup(&self) -> JResult<i16> {
        Ok(self.rg)
    }
    fn setReadGroup(&mut self, rg: i16) -> JResult<()> {
        self.rg = rg;
        Ok(())
    }
    fn getLibraryId(&self) -> JResult<i16> {
        Ok(self.library)
    }
    fn setLibraryId(&mut self, lib: i16) -> JResult<()> {
        self.library = lib;
        Ok(())
    }
    fn getX(&self) -> i32 {
        self.x
    }
    fn setX(&mut self, x: i32) {
        self.x = x
    }
    fn getY(&self) -> i32 {
        self.y
    }
    fn setY(&mut self, y: i32) {
        self.y = y
    }
    fn getTile(&self) -> i16 {
        self.tile
    }
    fn setTile(&mut self, tile: i16) {
        self.tile = tile
    }
}

pub(crate) fn locate<T: Transport>(
    _ch: &mut Channel<T>,
    end: &mut End,
    name: &str,
    rg: i16,
    warned: &mut bool,
) -> Result<(), Fault> {
    let mut fields = [0; 3];
    let warning = match ReadNameParser::getLastThreeFields(name, 58, &mut fields) {
        Ok(5 | 7) => {
            let [tile, x, y] = fields;
            end.rg = rg;
            end.tile = tile as i16;
            end.x = x;
            end.y = y;
            return Ok(());
        }
        _ if *warned => return Ok(()),
        Ok(_) => format!(
            "Default READ_NAME_REGEX '<optimized capture of last three ':' separated fields as numeric values>' did not match read name '{name}'.  You may need to specify a READ_NAME_REGEX in order to correctly identify optical duplicates.  Note that this message will not be emitted again even if other read names do not match the regex."
        ),
        Err(error) => format!(
            "A field field parsed out of a read name was expected to contain an integer and did not. Read name: {name}. Cause: {error}"
        ),
    };
    *warned = true;
    let _ = writeln!(std::io::stderr(), "WARN\t{BASE}\t{warning}");
    Ok(())
}

pub(crate) struct Finder {
    pub distance: i32,
    pub max_set: i64,
}

impl Finder {
    pub fn find<T: Transport>(
        &self,
        _ch: &mut Channel<T>,
        _caps: &Caps,
        ends: &[End],
        best: usize,
    ) -> Result<Vec<bool>, Fault> {
        let mut flags = vec![false; ends.len()];
        let has = |o| ends.iter().any(|e| e.optical_orientation == o);
        let split = has(FR) && has(RF);
        let finder = OpticalDuplicateFinder::with_limit(
            Some(DEFAULT_REGEX),
            self.distance,
            self.max_set,
            false,
        );
        let keeper = ends.get(best).map(|e| e as &dyn PhysicalLocation);
        for &o in if split { &[FR, RF][..] } else { &[0][..] } {
            let indices: Vec<_> = (0..ends.len())
                .filter(|&i| !split || ends[i].optical_orientation == o)
                .collect();
            let list: Vec<_> = indices
                .iter()
                .map(|&i| &ends[i] as &dyn PhysicalLocation)
                .collect();
            let local = finder
                .findOpticalDuplicates(&list, keeper)
                .map_err(|e| Fault::Internal(e.to_string()))?;
            for (i, flag) in indices.into_iter().zip(local) {
                flags[i] = flag;
            }
        }
        Ok(flags)
    }
}

// Shared counters still used by other commands while those ports are in progress.
pub(crate) struct Progress {
    start: Instant,
    last: Option<Instant>,
    count: i64,
    interval: i64,
    verb: &'static str,
    noun: &'static str,
}
impl Progress {
    pub fn new<T: Transport>(
        _ch: &mut Channel<T>,
        interval: i64,
        verb: &'static str,
        noun: &'static str,
        _active: bool,
    ) -> Result<Self, Fault> {
        Ok(Self {
            start: Instant::now(),
            last: None,
            count: 0,
            interval,
            verb,
            noun,
        })
    }
    pub fn tick<T: Transport>(&mut self, _ch: &mut Channel<T>) -> Result<bool, Fault> {
        self.last.get_or_insert_with(Instant::now);
        self.count += 1;
        Ok(self.count % self.interval == 0)
    }
    pub fn report<T: Transport>(
        &mut self,
        _ch: &mut Channel<T>,
        class: &str,
        chrom: &str,
        pos: i32,
        name: Option<&str>,
    ) -> Result<(), Fault> {
        let now = Instant::now();
        let elapsed = now.duration_since(self.start).as_secs();
        let period = now
            .duration_since(self.last.replace(now).unwrap_or(now))
            .as_secs();
        let mut location = if chrom == "*" {
            "*/*".to_owned()
        } else {
            format!("{chrom}:{pos}")
        };
        if let Some(name) = name {
            location.push_str(".  Last read name: ");
            location.push_str(name);
        }
        let _ = writeln!(
            std::io::stderr(),
            "INFO\t{class}\t{} {:13} {}.  Elapsed time: {:02}:{:02}:{:02}s.  Time for last {}: {period:4}s.  Last read position: {location}",
            self.verb,
            self.count,
            self.noun,
            elapsed / 3600,
            elapsed / 60 % 60,
            elapsed % 60,
            self.interval
        );
        Ok(())
    }
}
#[cfg(test)]
mod tests {
    use super::{OpticalDuplicateFinder as Finder, PhysicalLocation};
    use crate::picard::sam::markduplicates::util::read_ends::ReadEnds;
    fn loc(x: i32) -> ReadEnds {
        let mut l = ReadEnds::default();
        l.setTile(1);
        l.setX(x);
        l
    }

    #[test]
    fn keeper_identity_selects_algorithm_before_membership_check() {
        let (a, b, c, external) = (loc(110), loc(0), loc(55), loc(55));
        let list: [&dyn PhysicalLocation; 3] = [&a, &b, &c];
        let f = Finder::with_distance(Some(".*"), 60, false);
        assert_eq!(
            f.findOpticalDuplicates(&list, None).unwrap(),
            [true, false, true]
        );
        assert_eq!(
            f.findOpticalDuplicates(&list, Some(&external)).unwrap(),
            [false, true, true]
        );
        assert_eq!(
            f.findOpticalDuplicates(&list, Some(&c)).unwrap(),
            [true, true, false]
        );
    }

    #[test]
    fn signed_overflow_and_nonpositive_limit() {
        let (a, b) = (loc(i32::MIN), loc(0));
        let list: [&dyn PhysicalLocation; 2] = [&a, &b];
        let mut f = Finder::with_distance(Some(".*"), 0, false);
        assert_eq!(f.findOpticalDuplicates(&list, None).unwrap(), [false, true]);
        for max in [0, -1] {
            f.setMaxDuplicateSetSize(max);
            assert_eq!(
                f.findOpticalDuplicates(&list, None).unwrap(),
                [false, false]
            );
        }
    }
}
