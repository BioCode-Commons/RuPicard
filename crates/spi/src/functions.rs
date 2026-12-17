//! Family 4 order operations from port/ubase-f4-use (0d606d5).

use crate::runtime;
use rupicard_boundary::batch::Caps;
use rupicard_boundary::channel::{Channel, Fault, Transport};
use rupicard_boundary::value::Value;
use rupicard_boundary::wire::{Reader, WireError, Writer};

/// The family number.
pub const SERVICE: u8 = 4;

/// The iteration order of a hash map or set.
pub const OP_ORDER: u8 = 5;
/// The iteration orders of many small hash maps and sets at once.
pub const OP_ORDERS: u8 = 11;

/// How many of `items` go into the next request: at least one.
fn cut<I>(caps: &Caps, items: &[I], size: impl Fn(&I) -> usize) -> usize {
    let mut bytes = 0usize;
    let mut n = 0;
    for i in items.iter().take(caps.records as usize) {
        bytes = bytes.saturating_add(size(i));
        if n > 0 && bytes > caps.bytes as usize {
            break;
        }
        n += 1;
    }
    n
}

/// The handle that an operation on an object answers: the one it was asked
/// with, or a new one.
fn read_handle(r: &mut Reader<'_>, asked: i64) -> Result<i64, Fault> {
    match r.i64()? {
        h if h > 0 && (asked == 0 || asked == h) => Ok(h),
        h => Err(Fault::Internal(format!("handle {h} for handle {asked}"))),
    }
}

/// RELEASE for an object that may not have been made yet.
fn release<T: Transport>(ch: &mut Channel<T>, handle: i64) -> Result<(), Fault> {
    if handle == 0 {
        return Ok(());
    }
    runtime::release(ch, handle)
}

/// A hash container of stock's code; the number is the capacity given to its
/// constructor, None for the constructor without one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Container {
    /// `java.util.HashMap`.
    HashMap(Option<i32>),
    /// `java.util.HashSet`.
    HashSet(Option<i32>),
    /// `CollectionUtil.DefaultingMap` with a default value.
    DefaultingMap,
}

/// A key of a hash container.
#[derive(Clone, Debug, PartialEq)]
pub enum Key {
    /// Null, a string, or a boxed boolean, character or number.
    Value(Value),
    /// An object of a Picard class that Rust holds: `id` names it (equal objects
    /// have the same), `hash` is what its `hashCode` gives.
    Ticket {
        /// Its name.
        id: i32,
        /// Its hash code.
        hash: i32,
    },
}

impl Key {
    fn size(&self) -> usize {
        match self {
            Key::Value(v) => 1 + value_size(v),
            Key::Ticket { .. } => 9,
        }
    }

    fn write(&self, w: &mut Writer) -> Result<(), WireError> {
        match self {
            Key::Value(v) => v.write(w.bool(false)),
            Key::Ticket { id, hash } => {
                w.bool(true).i32(*id).i32(*hash);
                Ok(())
            }
        }
    }
}

/// What stock's code does with a container.
#[derive(Clone, Debug, PartialEq)]
pub enum Step {
    /// `put` or `add`, also of a key that is there.
    Put(Key),
    /// `remove`, also of a key that isn't there.
    Remove(Key),
}

/// The iteration order of a hash container. Every step since its creation must
/// be given, removed keys too: the table's size and its tree bins depend on them
/// (L140.3).
#[derive(Debug)]
pub struct Order {
    container: Container,
    handle: i64,
}

impl Order {
    /// A new, empty container.
    pub fn new(container: Container) -> Order {
        Order {
            container,
            handle: 0,
        }
    }

    /// Does the steps, then answers for each key in iteration order the number of
    /// the step that brought it, counted from 0 over the life of the container.
    pub fn after<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        caps: &Caps,
        steps: &[Step],
    ) -> Result<Vec<i32>, Fault> {
        let mut rest = steps;
        loop {
            let n = cut(caps, rest, |s| match s {
                Step::Put(k) | Step::Remove(k) => 1 + k.size(),
            });
            let (part, behind) = rest.split_at(n);
            rest = behind;
            if let Some(order) = self.steps(ch, part, rest.is_empty())? {
                return Ok(order);
            }
        }
    }

    fn steps<T: Transport>(
        &mut self,
        ch: &mut Channel<T>,
        steps: &[Step],
        last: bool,
    ) -> Result<Option<Vec<i32>>, Fault> {
        let w = ch.req();
        if self.handle == 0 {
            let (kind, capacity) = match self.container {
                Container::HashMap(n) => (0, n),
                Container::HashSet(n) => (1, n),
                Container::DefaultingMap => (2, None),
            };
            w.u8(kind).i32(capacity.unwrap_or(-1));
        }
        w.bool(last).count(steps.len())?;
        for s in steps {
            let (step, key) = match s {
                Step::Put(k) => (0, k),
                Step::Remove(k) => (1, k),
            };
            key.write(w.u8(step))?;
        }
        let mut r = ch.call_ok(SERVICE, OP_ORDER, self.handle)?;
        self.handle = read_handle(&mut r, self.handle)?;
        let order = if last {
            let n = r.count(4)?;
            Some((0..n).map(|_| r.i32()).collect::<Result<_, _>>()?)
        } else {
            None
        };
        r.end()?;
        Ok(order)
    }

    /// Frees Java's object.
    pub fn release<T: Transport>(self, ch: &mut Channel<T>) -> Result<(), Fault> {
        release(ch, self.handle)
    }
}

/// A container of a [`History`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Slot(i32);

/// A key of a [`History`]: what [`orders`] answers.
pub type Place = i32;

/// The argument of a copy or a bulk call of a [`History`].
#[derive(Clone, Copy, Debug)]
pub enum Source<'a> {
    /// A list of keys; a key may be there twice.
    List(&'a [Place]),
    /// Another container, or an unmodifiable view of it.
    Container(Slot),
}

/// What stock's code does with a few small hash maps and sets, from their
/// creation to the moment at which it walks them: every step, as for [`Order`].
/// For containers that live longer, or that the port asks several times, there
/// is [`Order`].
#[derive(Clone, Debug, Default)]
pub struct History {
    keys: Vec<Key>,
    steps: Vec<u8>,
    count: usize,
    slots: i32,
    asked: Vec<Slot>,
}

impl History {
    /// No keys and no containers yet.
    pub fn new() -> History {
        History::default()
    }

    /// Names a key for the steps: 0 for the first one, then 1, and so on.
    pub fn key(&mut self, key: Key) -> Place {
        self.keys.push(key);
        self.keys.len() as Place - 1
    }

    /// `new HashMap<>()`, or with a capacity.
    pub fn map(&mut self, capacity: Option<i32>) -> Slot {
        self.step(0).int(capacity.unwrap_or(-1)).slot()
    }

    /// `new HashSet<>()`, or with a capacity.
    pub fn set(&mut self, capacity: Option<i32>) -> Slot {
        self.step(1).int(capacity.unwrap_or(-1)).slot()
    }

    /// `new HashMap<>(from)` of a map, `new HashSet<>(from)` of a set or a list.
    pub fn copy(&mut self, from: Source<'_>) -> Slot {
        self.step(2).source(from).slot()
    }

    /// `list.stream().collect(Collectors.toMap(k -> k, ...))`; no key twice.
    pub fn to_map(&mut self, list: &[Place]) -> Slot {
        self.step(3).list(list).slot()
    }

    /// `put` or `add`, also of a key that is there.
    pub fn put(&mut self, to: Slot, key: Place) {
        self.step(4).int(to.0).int(key);
    }

    /// `remove`, also of a key that isn't there.
    pub fn remove(&mut self, from: Slot, key: Place) {
        self.step(5).int(from.0).int(key);
    }

    /// `addAll` of a set, or `putAll` of a map; its source is a map then.
    pub fn put_all(&mut self, to: Slot, from: Source<'_>) {
        self.step(6).int(to.0).source(from);
    }

    /// `removeAll` of a set.
    pub fn remove_all(&mut self, set: Slot, what: Source<'_>) {
        self.step(7).int(set.0).source(what);
    }

    /// Asks for the order that the container has after ALL steps.
    pub fn ask(&mut self, container: Slot) {
        self.asked.push(container);
    }

    fn step(&mut self, step: u8) -> &mut History {
        self.count += 1;
        self.steps.push(step);
        self
    }

    fn int(&mut self, i: i32) -> &mut History {
        // the wire's byte order, see Writer::i32
        self.steps.extend_from_slice(&i.to_le_bytes());
        self
    }

    fn list(&mut self, list: &[Place]) -> &mut History {
        self.int(list.len() as i32);
        list.iter().fold(self, |h, k| h.int(*k))
    }

    fn source(&mut self, from: Source<'_>) -> &mut History {
        match from {
            Source::List(l) => {
                self.steps.push(0);
                self.list(l)
            }
            Source::Container(c) => {
                self.steps.push(1);
                self.int(c.0)
            }
        }
    }

    fn slot(&mut self) -> Slot {
        self.slots += 1;
        Slot(self.slots - 1)
    }

    fn size(&self) -> usize {
        12 + self.keys.iter().map(Key::size).sum::<usize>()
            + self.steps.len()
            + 4 * self.asked.len()
    }

    fn write(&self, w: &mut Writer) -> Result<(), WireError> {
        w.count(self.keys.len())?;
        self.keys.iter().try_for_each(|k| k.write(w))?;
        w.count(self.count)?.bytes(&self.steps);
        w.count(self.asked.len())?;
        self.asked.iter().for_each(|s| {
            w.i32(s.0);
        });
        Ok(())
    }
}

/// For each history, and for each container that it asks for, the keys in
/// iteration order. Of keys that are equal it is always the first.
pub fn orders<T: Transport>(
    ch: &mut Channel<T>,
    caps: &Caps,
    histories: &[History],
) -> Result<Vec<Vec<Vec<Place>>>, Fault> {
    // the answer doesn't say which history a container belongs to
    let mut asked = histories.iter().map(|h| h.asked.len());
    let mut flat = Vec::with_capacity(histories.len());
    let mut rest = histories;
    while !rest.is_empty() {
        let (part, behind) = rest.split_at(cut(caps, rest, History::size));
        rest = behind;
        let w = ch.req();
        w.count(part.len())?;
        part.iter().try_for_each(|h| h.write(w))?;
        let mut r = ch.call_ok(SERVICE, OP_ORDERS, 0)?;
        for n in asked.by_ref().take(part.len()) {
            let mut of_one = Vec::with_capacity(n);
            for _ in 0..n {
                let keys = r.count(4)?;
                of_one.push((0..keys).map(|_| r.i32()).collect::<Result<_, _>>()?);
            }
            flat.push(of_one);
        }
        r.end()?;
    }
    Ok(flat)
}

/// The size of a value that can be hashed, or more.
fn value_size(v: &Value) -> usize {
    match v {
        Value::Str(s) => 6 + 2 * s.len(),
        _ => 9,
    }
}
