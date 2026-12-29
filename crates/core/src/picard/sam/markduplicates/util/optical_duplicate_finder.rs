//! Port of `picard/sam/markduplicates/util/OpticalDuplicateFinder.java` (owner: T15).

use crate::helpers::{lifecycle::log, progress::progress_logger};
use crate::picard::{
    sam::util::physical_location::PhysicalLocation,
    util::graph_utils::{find_rep_node, join_nodes, map_order},
};
use ruhtsjdk::htsjdk::samtools::util::ProgressLogger;
use rupicard_jdk::java::lang::throwable::JResult;
use std::collections::BTreeMap;

use crate::picard::sam::util::read_name_parser::ReadNameParser;
const CLASS: &str = "OpticalDuplicateFinder";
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
fn record(progress: &mut ProgressLogger, loc: &dyn PhysicalLocation) -> JResult<()> {
    progress.recordPosition(Some(&loc.getReadGroup()?.to_string()), loc.getX());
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

    /// `keeper_text` is `toString()` of the keeper.
    pub fn findOpticalDuplicates(
        &self,
        list: &[&dyn PhysicalLocation],
        keeper: Option<&dyn PhysicalLocation>,
        keeper_text: &dyn Fn() -> String,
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
        if log_progress {
            let log = log(CLASS);
            log.info([format!("Large duplicate set. size = {}", list.len())]);
            log.debugLazy(|| {
                let text = actual.map_or_else(|| "null".into(), |_| keeper_text());
                format!("About to compare to keeper:{text}")
            });
        }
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
        let mut rest = log_progress.then(|| {
            log(CLASS).debug(["Done with comparing to keeper, now the rest."]);
            progress_logger(CLASS, 1_000, "compared", "ReadEnds to others")
        });
        for (i, &lhs) in list.iter().enumerate() {
            if keeper.is_some_and(|k| same(k, lhs)) {
                continue;
            }
            if let Some(progress) = &mut rest {
                record(progress, lhs)?;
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
        let mut keeper_progress = log_progress.then(|| {
            log(CLASS).debug(["Building adjacency graph for duplicate group"]);
            progress_logger(CLASS, 10_000, "compared", "ReadEnds to keeper")
        });
        let mut rest =
            log_progress.then(|| progress_logger(CLASS, 1_000, "compared", "ReadEnds to others"));
        let mut components: Vec<usize> = (0..list.len()).collect();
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
        }
        // Groups are disjoint. The order of the indices inside each group is
        // significant for the subsequent union operations.
        for group in groups.values().filter(|g| g.len() > 1) {
            Self::fillGraphFromAGroup(
                list,
                group,
                keeper_progress.as_mut(),
                self.optical_duplicate_pixel_distance,
                &mut components,
            )?;
        }
        // Keep Java's component-map traversal for ties and repeated
        // identities, even though the component labels are now indexed.
        if log_progress {
            log(CLASS).debug([
                "Finished building adjacency graph for duplicate group, moving onto clustering",
            ]);
        }
        let mut representative = vec![None; list.len()];
        let keeper_cluster = keeper_index.map(|k| {
            let component = find_rep_node(&mut components, k);
            representative[component] = Some(k);
            component
        });
        // For consecutive keys 0..n below 2^16 the spread hash is
        // the key itself. The final table has at least n buckets, so
        // traversal is already in index order, including ties.
        let order = (list.len() > 1 << 16).then(|| map_order(&(0..list.len()).collect::<Vec<_>>()));
        for position in 0..list.len() {
            let i = order.as_ref().map_or(position, |o| o[position]);
            let component = find_rep_node(&mut components, i);
            let current = list[i];
            if let Some(progress) = &mut rest {
                record(progress, current)?;
            }
            let chosen = &mut representative[component];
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
        mut progress: Option<&mut ProgressLogger>,
        distance: i32,
        components: &mut [usize],
    ) -> JResult<()> {
        for (position, &i) in group.iter().enumerate() {
            if let Some(progress) = &mut progress {
                record(progress, list[i])?;
            }
            for &j in &group[position + 1..] {
                if Self::closeEnoughShort(list[i], list[j], distance) {
                    // Indices in a tile are increasing. This is the first
                    // visit of edge (i, j) in Graph::cluster_of_each_node.
                    // Its reverse visit can never merge two components.
                    join_nodes(components, j, i);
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
            f.findOpticalDuplicates(&list, None, &String::new).unwrap(),
            [true, false, true]
        );
        assert_eq!(
            f.findOpticalDuplicates(&list, Some(&external), &String::new)
                .unwrap(),
            [false, true, true]
        );
        assert_eq!(
            f.findOpticalDuplicates(&list, Some(&c), &String::new)
                .unwrap(),
            [true, true, false]
        );
    }

    #[test]
    fn signed_overflow_and_nonpositive_limit() {
        let (a, b) = (loc(i32::MIN), loc(0));
        let list: [&dyn PhysicalLocation; 2] = [&a, &b];
        let mut f = Finder::with_distance(Some(".*"), 0, false);
        assert_eq!(
            f.findOpticalDuplicates(&list, None, &String::new).unwrap(),
            [false, true]
        );
        for max in [0, -1] {
            f.setMaxDuplicateSetSize(max);
            assert_eq!(
                f.findOpticalDuplicates(&list, None, &String::new).unwrap(),
                [false, false]
            );
        }
    }
}
