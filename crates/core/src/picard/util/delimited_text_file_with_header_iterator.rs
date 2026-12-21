//! Native implementation of picard.util.DelimitedTextFileWithHeaderIterator.
#![allow(non_snake_case)]
use super::{
    abstract_input_parser::{Fields, InputParser, ParseError},
    basic_input_parser::BasicInputParser,
};
use std::{cell::RefCell, fmt, rc::Rc};
#[derive(Debug)]
pub enum HeaderError {
    Parser(ParseError),
    PicardException(String),
    NoSuchElementException(String),
    NullPointerException,
    ArrayIndexOutOfBoundsException { index: usize, length: usize },
    NumberFormatException(String),
    UnsupportedOperationException,
    ConcurrentModificationException,
}
impl From<ParseError> for HeaderError {
    fn from(error: ParseError) -> Self {
        Self::Parser(error)
    }
}
impl std::error::Error for HeaderError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Parser(error) => Some(error),
            _ => None,
        }
    }
}
impl fmt::Display for HeaderError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self{
 Self::Parser(error)=>fmt::Display::fmt(error,f),
 Self::PicardException(message)|Self::NoSuchElementException(message)=>f.write_str(message),
 Self::NullPointerException=>f.write_str("Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.Map.get(Object)\" is null"),
 Self::ArrayIndexOutOfBoundsException{index,length}=>write!(f,"Index {index} out of bounds for length {length}"),
 Self::NumberFormatException(value)=>write!(f,"For input string: \"{value}\""),
 Self::UnsupportedOperationException=>Ok(()),Self::ConcurrentModificationException=>f.write_str("Only one iterator allowed at a time."),
}
    }
}
// Integer.parseInt inspects each UTF-16 unit using Character.digit. Supplementary
// digits are surrogate pairs and cannot count as a single decimal digit here.
fn parse_integer(value: &str) -> Result<i32, HeaderError> {
    let invalid = || HeaderError::NumberFormatException(value.to_owned());
    if value.is_ascii() {
        return value.parse::<i32>().map_err(|_| invalid());
    }
    const ZEROES: &[u32] = &[
        0x0660, 0x06f0, 0x07c0, 0x0966, 0x09e6, 0x0a66, 0x0ae6, 0x0b66, 0x0be6, 0x0c66, 0x0ce6,
        0x0d66, 0x0de6, 0x0e50, 0x0ed0, 0x0f20, 0x1040, 0x1090, 0x17e0, 0x1810, 0x1946, 0x19d0,
        0x1a80, 0x1a90, 0x1b50, 0x1bb0, 0x1c40, 0x1c50, 0xa620, 0xa8d0, 0xa900, 0xa9d0, 0xa9f0,
        0xaa50, 0xabf0, 0xff10,
    ];
    let mut normalized = String::with_capacity(value.len());
    for c in value.chars() {
        if c.is_ascii() {
            normalized.push(c);
        } else {
            let digit = ZEROES
                .iter()
                .find_map(|&zero| (c as u32).checked_sub(zero).filter(|&n| n < 10))
                .ok_or_else(invalid)?;
            normalized.push(char::from(b'0' + digit as u8));
        }
    }
    normalized.parse::<i32>().map_err(|_| invalid())
}
// A list of column labels is observable. Compute positions from the label's
// UTF-16 units. Tree bins promote their root in iteration order after balancing.
// Arena indices keep row lookups and live key-set removal independent of moves.
const NIL: usize = usize::MAX;
struct LabelNode {
    key: Option<String>,
    index: usize,
    hash: i32,
    parent: usize,
    child: [usize; 2],
    red: bool,
}
#[derive(Default)]
struct LabelBin {
    order: Vec<usize>,
    tree: bool,
}
struct LabelMap {
    nodes: Vec<LabelNode>,
    bins: Vec<LabelBin>,
    size: usize,
}
impl LabelMap {
    fn new(columns: Fields) -> Self {
        let mut map = Self {
            nodes: Vec::with_capacity(columns.len()),
            bins: (0..16).map(|_| LabelBin::default()).collect(),
            size: 0,
        };
        for (index, key) in columns.into_iter().enumerate() {
            map.put(key, index);
        }
        map
    }
    fn spread(label: Option<&str>) -> i32 {
        let h = label
            .unwrap_or("")
            .encode_utf16()
            .fold(0u32, |h, c| h.wrapping_mul(31).wrapping_add(u32::from(c)));
        (h ^ (h >> 16)) as i32
    }
    fn find(&self, bin: usize, label: Option<&str>) -> Option<usize> {
        self.bins[bin]
            .order
            .iter()
            .copied()
            .find(|&x| self.nodes[x].key.as_deref() == label)
    }
    fn index(&self, label: Option<&str>) -> Option<usize> {
        let bin = Self::spread(label) as usize & (self.bins.len() - 1);
        self.find(bin, label).map(|x| self.nodes[x].index)
    }
    fn len(&self) -> usize {
        self.size
    }
    fn is_empty(&self) -> bool {
        self.size == 0
    }
    fn snapshot(&self) -> Fields {
        self.bins
            .iter()
            .flat_map(|b| &b.order)
            .map(|&x| self.nodes[x].key.clone())
            .collect()
    }
    fn clear(&mut self) {
        self.nodes.clear();
        for b in &mut self.bins {
            b.order.clear();
            b.tree = false;
        }
        self.size = 0;
    }
    fn put(&mut self, key: Option<String>, index: usize) {
        let hash = Self::spread(key.as_deref());
        let b = hash as usize & (self.bins.len() - 1);
        if let Some(x) = self.find(b, key.as_deref()) {
            self.nodes[x].index = index;
            return;
        }
        let x = self.nodes.len();
        self.nodes.push(LabelNode {
            key,
            index,
            hash,
            parent: NIL,
            child: [NIL; 2],
            red: false,
        });
        if self.bins[b].tree {
            let mut root = self.bins[b].order[0];
            let parent = self.attach(&mut root, x);
            let order = &mut self.bins[b].order;
            let pos = order.iter().position(|&id| id == parent).unwrap();
            order.insert(pos + 1, x);
            self.front(b, root);
        } else {
            self.bins[b].order.push(x);
            if self.bins[b].order.len() > 8 {
                if self.bins.len() < 64 {
                    self.grow();
                } else {
                    self.treeify(b);
                }
            }
        }
        self.size += 1;
        if self.size > self.bins.len() / 4 * 3 {
            self.grow();
        }
    }
    fn grow(&mut self) {
        let old = std::mem::take(&mut self.bins);
        let n = old.len();
        self.bins.resize_with(2 * n, LabelBin::default);
        for (i, bin) in old.into_iter().enumerate() {
            for x in bin.order {
                let b = self.nodes[x].hash as usize & (2 * n - 1);
                self.bins[b].order.push(x);
            }
            if bin.tree {
                let split = !self.bins[i].order.is_empty() && !self.bins[i + n].order.is_empty();
                for b in [i, i + n] {
                    if self.bins[b].order.len() > 6 {
                        if split {
                            self.treeify(b);
                        } else {
                            self.bins[b].tree = true;
                        }
                    }
                }
            }
        }
    }
    fn front(&mut self, b: usize, root: usize) {
        let order = &mut self.bins[b].order;
        let pos = order.iter().position(|&x| x == root).unwrap();
        order[..=pos].rotate_right(1);
    }
    fn treeify(&mut self, b: usize) {
        let mut root = NIL;
        for i in 0..self.bins[b].order.len() {
            let x = self.bins[b].order[i];
            self.attach(&mut root, x);
        }
        self.bins[b].tree = true;
        self.front(b, root);
    }
    fn red(&self, x: usize) -> bool {
        x != NIL && self.nodes[x].red
    }
    fn side(&self, parent: usize, x: usize) -> usize {
        usize::from(self.nodes[parent].child[1] == x)
    }
    fn replace(&mut self, root: &mut usize, x: usize, y: usize) {
        let p = self.nodes[x].parent;
        if p == NIL {
            *root = y;
            if y != NIL {
                self.nodes[y].red = false;
            }
        } else {
            let d = self.side(p, x);
            self.nodes[p].child[d] = y;
        }
        if y != NIL {
            self.nodes[y].parent = p;
        }
    }
    // Promote the child on side d. Side 0 is left and side 1 is right.
    fn rotate(&mut self, root: &mut usize, x: usize, d: usize) {
        let y = self.nodes[x].child[d];
        let middle = self.nodes[y].child[1 - d];
        self.replace(root, x, y);
        self.nodes[x].child[d] = middle;
        if middle != NIL {
            self.nodes[middle].parent = x;
        }
        self.nodes[y].child[1 - d] = x;
        self.nodes[x].parent = y;
    }
    fn attach(&mut self, root: &mut usize, mut x: usize) -> usize {
        self.nodes[x].child = [NIL; 2];
        self.nodes[x].parent = NIL;
        self.nodes[x].red = *root != NIL;
        if *root == NIL {
            *root = x;
            return NIL;
        }
        let mut parent = *root;
        loop {
            let a = &self.nodes[x];
            let b = &self.nodes[parent];
            let cmp = a.hash.cmp(&b.hash).then_with(|| match (&a.key, &b.key) {
                (Some(s), Some(t)) => s.encode_utf16().cmp(t.encode_utf16()),
                _ => a.key.cmp(&b.key),
            });
            let d = usize::from(cmp.is_gt());
            let next = self.nodes[parent].child[d];
            if next == NIL {
                self.nodes[parent].child[d] = x;
                self.nodes[x].parent = parent;
                break;
            }
            parent = next;
        }
        while self.red(self.nodes[x].parent) {
            let p = self.nodes[x].parent;
            let g = self.nodes[p].parent;
            let d = self.side(g, p);
            let u = self.nodes[g].child[1 - d];
            if self.red(u) {
                self.nodes[p].red = false;
                self.nodes[u].red = false;
                self.nodes[g].red = true;
                x = g;
            } else {
                let top = if self.nodes[p].child[1 - d] == x {
                    self.rotate(root, p, 1 - d);
                    x
                } else {
                    p
                };
                self.nodes[top].red = false;
                self.nodes[g].red = true;
                self.rotate(root, g, d);
                break;
            }
        }
        self.nodes[*root].red = false;
        parent
    }
    fn remove(&mut self, label: Option<&str>) -> bool {
        let b = Self::spread(label) as usize & (self.bins.len() - 1);
        let Some(mut x) = self.find(b, label) else {
            return false;
        };
        let mut root = self.bins[b].order[0];
        self.bins[b].order.retain(|&id| id != x);
        self.size -= 1;
        self.nodes[x].key = None;
        if !self.bins[b].tree {
            return true;
        }
        // Key-set removal examines the tree shape before unlinking the tree node.
        let [left, right] = self.nodes[root].child;
        if right == NIL || left == NIL || self.nodes[left].child[0] == NIL {
            self.bins[b].tree = false;
            return true;
        }
        let [l, r] = self.nodes[x].child;
        if l != NIL && r != NIL {
            let mut s = r;
            while self.nodes[s].child[0] != NIL {
                s = self.nodes[s].child[0];
            }
            // Preserve the successor's iteration position while moving its payload.
            let key = self.nodes[s].key.take();
            self.nodes[x].key = key;
            self.nodes[x].index = self.nodes[s].index;
            self.nodes[x].hash = self.nodes[s].hash;
            let pos = self.bins[b].order.iter().position(|&id| id == s).unwrap();
            self.bins[b].order[pos] = x;
            x = s;
        }
        let [l, r] = self.nodes[x].child;
        let replacement = if l != NIL {
            l
        } else if r != NIL {
            r
        } else {
            x
        };
        if replacement != x {
            self.replace(&mut root, x, replacement);
        }
        if !self.nodes[x].red {
            self.balance_delete(&mut root, replacement);
        }
        if replacement == x {
            self.replace(&mut root, x, NIL);
        }
        self.front(b, root);
        true
    }
    fn balance_delete(&mut self, root: &mut usize, mut x: usize) {
        while x != *root && !self.red(x) {
            let p = self.nodes[x].parent;
            let d = self.side(p, x);
            let other = 1 - d;
            let mut s = self.nodes[p].child[other];
            if self.red(s) {
                self.nodes[s].red = false;
                self.nodes[p].red = true;
                self.rotate(root, p, other);
                s = self.nodes[p].child[other];
            }
            if s == NIL {
                x = p;
                continue;
            }
            let near = self.nodes[s].child[d];
            let far = self.nodes[s].child[other];
            if !self.red(near) && !self.red(far) {
                self.nodes[s].red = true;
                x = p;
                continue;
            }
            if !self.red(far) {
                self.nodes[near].red = false;
                self.nodes[s].red = true;
                self.rotate(root, s, d);
                s = self.nodes[p].child[other];
            }
            self.nodes[s].red = self.nodes[p].red;
            self.nodes[p].red = false;
            let far = self.nodes[s].child[other];
            if far != NIL {
                self.nodes[far].red = false;
            }
            self.rotate(root, p, other);
            x = *root;
        }
        self.nodes[x].red = false;
    }
}

struct State {
    parser: BasicInputParser,
    labels: LabelMap,
}
impl State {
    fn index(&self, label: Option<&str>) -> Option<usize> {
        self.labels.index(label)
    }
}
/// Live view. Removing a column also changes lookups for previously read rows.
#[derive(Clone)]
pub struct ColumnLabels {
    shared: Rc<RefCell<State>>,
    writable: bool,
}
impl ColumnLabels {
    pub fn len(&self) -> usize {
        self.shared.borrow().labels.len()
    }
    pub fn is_empty(&self) -> bool {
        self.shared.borrow().labels.is_empty()
    }
    pub fn contains<'a>(&self, label: impl Into<Option<&'a str>>) -> bool {
        self.shared.borrow().index(label.into()).is_some()
    }
    pub fn snapshot(&self) -> Fields {
        self.shared.borrow().labels.snapshot()
    }
    pub fn remove<'a>(&self, label: impl Into<Option<&'a str>>) -> Result<bool, HeaderError> {
        if !self.writable {
            return Err(HeaderError::UnsupportedOperationException);
        }
        Ok(self.shared.borrow_mut().labels.remove(label.into()))
    }
    pub fn clear(&self) -> Result<(), HeaderError> {
        if !self.writable {
            return Err(HeaderError::UnsupportedOperationException);
        }
        self.shared.borrow_mut().labels.clear();
        Ok(())
    }
}
impl IntoIterator for ColumnLabels {
    type Item = Option<String>;
    type IntoIter = std::vec::IntoIter<Self::Item>;
    fn into_iter(self) -> Self::IntoIter {
        self.snapshot().into_iter()
    }
}
pub struct Row {
    pub fields: Fields,
    pub current_line: Option<String>,
    shared: Rc<RefCell<State>>,
}
impl Row {
    fn new(fields: Fields, source: Option<String>, shared: Rc<RefCell<State>>) -> Self {
        Self {
            fields,
            current_line: source,
            shared,
        }
    }
    pub fn getFields(&self) -> &Fields {
        &self.fields
    }
    fn at(&self, index: usize) -> Result<Option<&str>, HeaderError> {
        self.fields.get(index).map(Option::as_deref).ok_or(
            HeaderError::ArrayIndexOutOfBoundsException {
                index,
                length: self.fields.len(),
            },
        )
    }
    pub fn getField<'a>(
        &self,
        column_label: impl Into<Option<&'a str>>,
    ) -> Result<Option<&str>, HeaderError> {
        let label = column_label.into();
        let state = self.shared.borrow();
        let index = state.index(label).ok_or_else(|| {
            HeaderError::NoSuchElementException(format!(
                "column {} in {}",
                label.unwrap_or("null"),
                state.parser.file_name()
            ))
        })?;
        self.at(index)
    }
    pub fn getIntegerField<'a>(
        &self,
        column_label: impl Into<Option<&'a str>>,
    ) -> Result<Option<i32>, HeaderError> {
        // Unboxing an unknown column produces a different error from getField.
        let index = self
            .shared
            .borrow()
            .index(column_label.into())
            .ok_or(HeaderError::NullPointerException)?;
        self.at(index)?.map(parse_integer).transpose()
    }
    pub fn getCurrentLine(&self) -> Option<&str> {
        self.current_line.as_deref()
    }
}
#[derive(Clone)]
pub struct DelimitedTextFileWithHeaderIterator {
    shared: Rc<RefCell<State>>,
}
impl DelimitedTextFileWithHeaderIterator {
    pub fn new(parser: BasicInputParser) -> Result<Self, HeaderError> {
        Self::with_headers(parser, None)
    }
    pub(super) fn with_headers(
        mut parser: BasicInputParser,
        headers: Option<(&str, Fields)>,
    ) -> Result<Self, HeaderError> {
        if !parser.has_next()? {
            let name = headers.as_ref().map_or_else(|| parser.file_name(), |h| h.0);
            return Err(HeaderError::PicardException(format!(
                "No header line found in file {name}"
            )));
        }
        let labels = LabelMap::new(match headers {
            Some((_, labels)) => labels,
            None => parser.next_fields()?,
        });
        Ok(Self {
            shared: Rc::new(RefCell::new(State { parser, labels })),
        })
    }
    pub fn hasColumn<'a>(&self, label: impl Into<Option<&'a str>>) -> bool {
        self.shared.borrow().index(label.into()).is_some()
    }
    pub fn columnLabels(&self) -> ColumnLabels {
        ColumnLabels {
            shared: self.shared.clone(),
            writable: true,
        }
    }
    pub fn getCurrentLineNumber(&self) -> i32 {
        self.shared.borrow().parser.current_line_number()
    }
    pub fn getColumnNames(&self) -> ColumnLabels {
        ColumnLabels {
            shared: self.shared.clone(),
            writable: false,
        }
    }
    pub fn hasNext(&self) -> Result<bool, HeaderError> {
        Ok(self.shared.borrow_mut().parser.has_next()?)
    }
    #[allow(clippy::should_implement_trait)]
    pub fn next(&self) -> Result<Row, HeaderError> {
        let mut state = self.shared.borrow_mut();
        let fields = state.parser.next_fields()?;
        let source = state.parser.current_line().map(str::to_owned);
        Ok(Row::new(fields, source, self.shared.clone()))
    }
    pub fn remove(&self) -> Result<(), HeaderError> {
        Err(HeaderError::UnsupportedOperationException)
    }
    pub fn close(&self) {
        self.shared.borrow_mut().parser.close();
    }
}
