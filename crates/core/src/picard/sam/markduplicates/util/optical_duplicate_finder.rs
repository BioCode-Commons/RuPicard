//! Port of `picard/sam/markduplicates/util/OpticalDuplicateFinder.java` (owner: T15).

use super::read_ends_for_mark_duplicates::{End, FR, RF};
use crate::picard::util::graph_utils::Graph;
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::JavaString;
use rupicard_spi::{
    functions::{self, History, Key},
    runtime,
};
use std::collections::BTreeMap;

const CLASS: &str = "picard.sam.markduplicates.util.OpticalDuplicateFinder";
pub(crate) const BASE: &str =
    "picard.sam.markduplicates.util.AbstractOpticalDuplicateFinderCommandLineProgram";

// ReadNameParser's default parser reads numeric prefixes from the right,
// before checking the field count. Read names are SAM printable ASCII.
fn location(name: &str) -> Result<Option<[i32; 3]>, &str> {
    let mut coords = [-1; 3];
    for (coord, field) in coords.iter_mut().rev().zip(name.rsplit(':')) {
        let number = field.strip_prefix('-').unwrap_or(field);
        if !number.as_bytes().first().is_some_and(u8::is_ascii_digit) {
            return Err(field);
        }
        let value = number
            .bytes()
            .take_while(u8::is_ascii_digit)
            .fold(0i32, |v, b| {
                v.wrapping_mul(10).wrapping_add(i32::from(b - b'0'))
            });
        *coord = if number == field {
            value
        } else {
            value.wrapping_neg()
        };
    }
    Ok(matches!(
        name.split(':').count() - usize::from(name.starts_with(':')),
        5 | 7
    )
    .then_some(coords))
}

pub(crate) fn locate<T: Transport>(
    ch: &mut Channel<T>,
    end: &mut End,
    name: &str,
    rg: i16,
    warned: &mut bool,
) -> Result<(), Fault> {
    let warning = match location(name) {
        Ok(Some([tile, x, y])) => {
            end.rg = rg;
            end.tile = tile as i16;
            end.x = x;
            end.y = y;
            return Ok(());
        }
        _ if *warned => return Ok(()),
        Ok(None) => format!(
            "Default READ_NAME_REGEX '<optimized capture of last three ':' separated fields as numeric values>' did not match read name '{name}'.  You may need to specify a READ_NAME_REGEX in order to correctly identify optical duplicates.  Note that this message will not be emitted again even if other read names do not match the regex."
        ),
        Err(field) => format!(
            "A field field parsed out of a read name was expected to contain an integer and did not. Read name: {name}. Cause: String '{field}' did not start with a parsable number."
        ),
    };
    *warned = true;
    runtime::log(
        ch,
        BASE,
        runtime::Level::Warning,
        None,
        &[Value::Str(JavaString::of(&warning))],
    )?;
    ch.flush()
}

pub(crate) struct Finder {
    pub distance: i32,
    pub max_set: i64,
}

impl Finder {
    pub fn find<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        ends: &[End],
        best: usize,
    ) -> Result<Vec<bool>, Fault> {
        let mut flags = vec![false; ends.len()];
        let has = |o| ends.iter().any(|e| e.optical_orientation == o);
        let split = has(FR) && has(RF);
        for &o in if split { &[FR, RF][..] } else { &[0][..] } {
            let indices: Vec<_> = (0..ends.len())
                .filter(|&i| !split || ends[i].optical_orientation == o)
                .collect();
            if indices.len() < 2 || indices.len() as i64 > self.max_set {
                continue;
            }
            let list: Vec<_> = indices.iter().map(|&i| &ends[i]).collect();
            let keeper = indices
                .iter()
                .position(|&i| i == best && ends[i].tile != -1);
            let local = if list.len() < 4 {
                self.fast(&list, keeper)
            } else {
                self.graph(ch, caps, &list, keeper)?
            };
            for (i, flag) in indices.into_iter().zip(local) {
                flags[i] = flag;
            }
        }
        Ok(flags)
    }

    // OpticalDuplicateFinder uses subtraction only for the distance test
    // (including abs(MIN_VALUE)). Its graph selects by direct x/y comparisons
    // in cluster iteration order. Neither step sorts locations.
    fn close(&self, a: &End, b: &End) -> bool {
        a.x.wrapping_sub(b.x).wrapping_abs() <= self.distance
            && a.y.wrapping_sub(b.y).wrapping_abs() <= self.distance
    }

    fn fast(&self, list: &[&End], keeper: Option<usize>) -> Vec<bool> {
        let near = |i: usize, j: usize| {
            i != j
                && list[i].tile != -1
                && list[i].tile == list[j].tile
                && list[i].rg == list[j].rg
                && self.close(list[i], list[j])
        };
        let mut flags: Vec<_> = (0..list.len())
            .map(|i| keeper.is_some_and(|k| near(i, k)))
            .collect();
        for i in 0..list.len() {
            if keeper == Some(i) {
                continue;
            }
            for j in i + 1..list.len() {
                if keeper != Some(j) && !(flags[i] && flags[j]) && near(i, j) {
                    let duplicate = if flags[j] { i } else { j };
                    flags[duplicate] = true;
                }
            }
        }
        flags
    }

    fn graph<T: Transport>(
        &self,
        ch: &mut Channel<T>,
        caps: &Caps,
        list: &[&End],
        keeper: Option<usize>,
    ) -> Result<Vec<bool>, Fault> {
        let large = list.len() > 1000;
        let mut build = Progress::new(ch, 10000, "compared", "ReadEnds to keeper", large)?;
        let mut visit = Progress::new(ch, 1000, "compared", "ReadEnds to others", large)?;
        if large {
            runtime::log(
                ch,
                CLASS,
                runtime::Level::Info,
                None,
                &[
                    Value::Str(JavaString::of("Large duplicate set. size = ")),
                    Value::Int(list.len() as i32),
                ],
            )?;
            ch.flush()?;
        }
        let mut graph = Graph::new();
        let mut groups = BTreeMap::<i32, Vec<usize>>::new();
        let mut keys = vec![];
        for (i, e) in list.iter().enumerate() {
            graph.add_node(i);
            if e.tile != -1 {
                let key = (i32::from(e.rg) << 16).wrapping_add(i32::from(e.tile));
                let group = groups.entry(key).or_default();
                if group.is_empty() {
                    keys.push(key);
                }
                group.push(i);
            }
        }
        // Groups are disjoint. Their iteration order is visible only at
        // progress boundaries. Cluster iteration itself is always observable.
        if list.len() >= 10000 {
            let mut history = History::new();
            let map = history.map(None);
            for &key in &keys {
                let place = history.key(Key::Value(Value::Int(key)));
                history.put(map, place);
            }
            history.ask(map);
            keys = functions::orders(ch, caps, &[history])?[0][0]
                .iter()
                .map(|&i| keys[i as usize])
                .collect();
        }
        for key in keys {
            let group = &groups[&key];
            if group.len() < 2 {
                continue;
            }
            for (p, &i) in group.iter().enumerate() {
                if large {
                    build.location(ch, list[i])?;
                }
                for &j in &group[p + 1..] {
                    if self.close(list[i], list[j]) {
                        graph.add_edge(i, j);
                    }
                }
            }
        }
        let clusters = graph.cluster(ch, caps, |&i| Key::Value(Value::Int(i as i32)))?;
        let mut representatives = BTreeMap::new();
        if let Some(k) = keeper {
            for &(&i, cluster) in &clusters {
                if i == k {
                    representatives.insert(cluster, k);
                    break;
                }
            }
        }
        let mut flags = vec![false; list.len()];
        for (&i, cluster) in clusters {
            if large {
                visit.location(ch, list[i])?;
            }
            let rep = representatives.entry(cluster).or_insert(i);
            if i != *rep {
                let xy = |n: usize| (list[n].x, list[n].y);
                if keeper != Some(*rep) && xy(i) < xy(*rep) {
                    flags[*rep] = true;
                    *rep = i;
                } else {
                    flags[i] = true;
                }
            }
        }
        Ok(flags)
    }
}

// The shared record progress helper has a fixed million-record interval.
// Optical comparisons use custom nouns and intervals, writing uses 10^7.
pub(crate) struct Progress {
    start: i64,
    last: Option<i64>,
    count: i64,
    interval: i64,
    verb: &'static str,
    noun: &'static str,
}

impl Progress {
    pub fn new<T: Transport>(
        ch: &mut Channel<T>,
        interval: i64,
        verb: &'static str,
        noun: &'static str,
        active: bool,
    ) -> Result<Self, Fault> {
        Ok(Self {
            start: if active { runtime::now(ch)?.0 } else { 0 },
            last: None,
            count: 0,
            interval,
            verb,
            noun,
        })
    }

    fn location<T: Transport>(&mut self, ch: &mut Channel<T>, e: &End) -> Result<(), Fault> {
        if self.tick(ch)? {
            let rg = runtime::to_string(ch, &Value::Short(e.rg))?;
            self.report(ch, CLASS, &rg.to_string_lossy(), e.x, None)?;
        }
        Ok(())
    }

    pub fn tick<T: Transport>(&mut self, ch: &mut Channel<T>) -> Result<bool, Fault> {
        if self.last.is_none() {
            self.last = Some(runtime::now(ch)?.0);
        }
        self.count += 1;
        Ok(self.count % self.interval == 0)
    }

    pub fn report<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        class: &str,
        chrom: &str,
        pos: i32,
        name: Option<&str>,
    ) -> Result<(), Fault> {
        let now = runtime::now(ch)?.0;
        let elapsed = (now - self.start) / 1000;
        let period = (now - self.last.replace(now).unwrap_or(now)) / 1000;
        let mut location = if chrom == "*" {
            "*/*".to_owned()
        } else {
            format!(
                "{chrom}:{}",
                runtime::decimal_format(ch, "#,###", f64::from(pos))?
            )
        };
        if let Some(name) = name {
            location.push_str(".  Last read name: ");
            location.push_str(name);
        }
        let line = runtime::format(
            ch,
            "%s %,13d %s.  Elapsed time: %02d:%02d:%02ds.  Time for last %,d: %,4ds.  Last read position: %s",
            &[
                Value::Str(JavaString::of(self.verb)),
                Value::Long(self.count),
                Value::Str(JavaString::of(self.noun)),
                Value::Long(elapsed / 3600),
                Value::Long(elapsed / 60 % 60),
                Value::Long(elapsed % 60),
                Value::Long(self.interval),
                Value::Long(period),
                Value::Str(JavaString::of(&location)),
            ],
        )?;
        runtime::log(ch, class, runtime::Level::Info, None, &[Value::Str(line)])?;
        ch.flush()
    }
}
