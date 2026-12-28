//! Java-style regular expression matching and search.
//!
//! The compiler emits ordered branches. The VM records candidate positions and
//! capture changes explicitly, so matching a long read never recurses per base.
//! Character classes use the same Java 17 property data as the reference tests.

use super::pattern_data as data;
use crate::java::lang::{
    j_str::JStr,
    throwable::{JResult, JavaException},
};
use std::collections::{HashMap, HashSet};

const I: u8 = 1; // CASE_INSENSITIVE
const D: u8 = 2; // UNIX_LINES
const M: u8 = 4; // MULTILINE
const S: u8 = 8; // DOTALL
const X: u8 = 16; // COMMENTS
const UCASE: u8 = 32;
const UCLASS: u8 = 64;
const INF: usize = i32::MAX as usize;
const NONE: usize = usize::MAX;
// Compilation is recursive. Keep ordinary reads on the caller's stack.
// JDK stack overflow thresholds depend on VM warmup and stack configuration.
const INLINE_DEPTH: usize = 64;
const MAX_GROUP_DEPTH: usize = 1536;
const MAX_DEPTH: usize = 4096;

fn lookup<T: Copy>(rows: &[(u32, T)], c: u32) -> T {
    rows[rows.partition_point(|&(start, _)| start <= c) - 1].1
}
fn upper(c: u32) -> u32 {
    c.wrapping_add_signed(lookup(data::UPPER, c))
}
fn lower(c: u32) -> u32 {
    c.wrapping_add_signed(lookup(data::LOWER, c))
}
fn traits(c: u32) -> u16 {
    lookup(data::FLAGS, c)
}
fn category(c: u32) -> u16 {
    traits(c) & 31
}
fn letter(t: u16) -> bool {
    matches!(t, 1..=5)
}
fn digit(c: u32, unicode: bool) -> bool {
    if unicode {
        category(c) == 9
    } else {
        (48..=57).contains(&c)
    }
}
fn line(c: u32, d: bool) -> bool {
    c == 10 || (!d && matches!(c, 13 | 0x85 | 0x2028 | 0x2029))
}
fn space(c: u32, unicode: bool) -> bool {
    matches!(c, 9..=13 | 32) || (unicode && (c == 0x85 || matches!(category(c), 12..=14)))
}
fn word(c: u32, unicode: bool) -> bool {
    if c < 128 {
        return (c as u8).is_ascii_alphanumeric() || c == 95;
    }
    unicode
        && (traits(c) & 32 != 0
            || matches!(category(c), 6..=9 | 23)
            || matches!(c, 0x200c | 0x200d))
}
fn equal(a: u32, b: u32, f: u8) -> bool {
    if a == b {
        return true;
    }
    if f & I == 0 {
        return false;
    }
    if f & UCASE == 0 {
        return a < 128 && b < 128 && (a as u8).eq_ignore_ascii_case(&(b as u8));
    }
    lower(upper(a)) == lower(upper(b))
}

#[derive(Clone, Debug)]
enum Class {
    Single(u32),
    Range(u32, u32),
    Dot,
    Digit,
    Word,
    Space,
    Horizontal,
    Vertical,
    Category(u32),
    Script(u16),
    Block(u16),
    Predicate(fn(u32) -> bool),
    Has(u16),
    Neg(Box<Class>),
    Any(Vec<Class>),
    All(Vec<Class>),
    Program(Vec<ClassOp>),
}
#[derive(Clone, Debug)]
enum ClassOp {
    Test(Class),
    Not,
    And,
    Or,
}
impl Class {
    fn negate(self) -> Self {
        Self::Neg(Box::new(self))
    }
    // Flatten unusually deep nested classes during compilation so matching,
    // cloning and dropping a compiled expression use bounded native stack.
    fn flatten(self, out: &mut Vec<ClassOp>) {
        let and = matches!(self, Self::All(_));
        match self {
            Self::Neg(x) => {
                x.flatten(out);
                out.push(ClassOp::Not);
            }
            Self::Any(xs) | Self::All(xs) => {
                for (i, x) in xs.into_iter().enumerate() {
                    x.flatten(out);
                    if i != 0 {
                        out.push(if and { ClassOp::And } else { ClassOp::Or });
                    }
                }
            }
            x => out.push(ClassOp::Test(x)),
        }
    }
    fn test(&self, c: u32, f: u8) -> bool {
        let unicode = f & UCLASS != 0;
        match self {
            Self::Single(n) => equal(c, *n, f),
            Self::Range(a, b) => {
                let has = |p| *a <= p && p <= *b;
                has(c)
                    || f & I != 0
                        && if f & UCASE != 0 {
                            let up = upper(c);
                            has(up) || has(lower(up))
                        } else {
                            c < 128
                                && (has((c as u8).to_ascii_uppercase() as u32)
                                    || has((c as u8).to_ascii_lowercase() as u32))
                        }
            }
            Self::Dot => f & S != 0 || !line(c, f & D != 0),
            Self::Digit => digit(c, unicode),
            Self::Word => word(c, unicode),
            Self::Space => space(c, unicode),
            Self::Horizontal => matches!(
                c,
                9 | 32 | 0xa0 | 0x1680 | 0x180e | 0x2000..=0x200a | 0x202f | 0x205f | 0x3000
            ),
            Self::Vertical => matches!(c, 10..=13 | 0x85 | 0x2028 | 0x2029),
            Self::Category(mask) => mask & (1 << category(c)) != 0,
            Self::Script(id) => lookup(data::SCRIPTS, c) == *id,
            Self::Block(id) => lookup(data::BLOCKS, c) == *id,
            Self::Predicate(pred) => pred(c),
            Self::Has(mask) => traits(c) & mask != 0,
            Self::Neg(kind) => !kind.test(c, f),
            Self::Any(choices) => choices.iter().any(|x| x.test(c, f)),
            Self::All(conditions) => conditions.iter().all(|x| x.test(c, f)),
            Self::Program(program) => {
                let mut stack = Vec::<bool>::new();
                for op in program {
                    match op {
                        ClassOp::Test(x) => stack.push(x.test(c, f)),
                        ClassOp::Not => {
                            let top = stack.last_mut().unwrap();
                            *top = !*top;
                        }
                        ClassOp::And | ClassOp::Or => {
                            let rhs = stack.pop().unwrap();
                            let lhs = stack.last_mut().unwrap();
                            if matches!(op, ClassOp::And) {
                                *lhs &= rhs;
                            } else {
                                *lhs |= rhs;
                            }
                        }
                    }
                }
                stack[0]
            }
        }
    }
}

fn script(name: &str) -> Option<Class> {
    let id = name.to_ascii_uppercase();
    data::SCRIPT_NAMES
        .iter()
        .find(|x| x.0 == id)
        .map(|x| Class::Script(x.1))
}
fn block(name: &str) -> Option<Class> {
    // UnicodeBlock.forName accepts the Java identifier and two spellings of
    // the Unicode name. Only spaces may be omitted from the latter form.
    let key = name.to_ascii_uppercase();
    let key = match key.as_str() {
        "GREEK AND COPTIC" | "GREEKANDCOPTIC" => "GREEK",
        "CYRILLIC SUPPLEMENT" | "CYRILLICSUPPLEMENT" => "CYRILLIC_SUPPLEMENTARY",
        "COMBINING DIACRITICAL MARKS FOR SYMBOLS" | "COMBININGDIACRITICALMARKSFORSYMBOLS" => {
            "COMBINING_MARKS_FOR_SYMBOLS"
        }
        // The deprecated block still has a legal name, but no code points.
        "SURROGATES_AREA" => return Some(Class::Predicate(|_| false)),
        k => k,
    };
    if let Some(&(_, id)) = data::BLOCK_NAMES.iter().find(|p| p.0 == key) {
        return Some(Class::Block(id));
    }
    if key.contains('_') {
        return None;
    }
    let compact = key.replace([' ', '-'], "");
    let &(ident, id) = data::BLOCK_NAMES
        .iter()
        .find(|p| p.0.bytes().filter(|&b| b != b'_').eq(compact.bytes()))?;
    let written = match ident {
        "LATIN_1_SUPPLEMENT" => "LATIN-1 SUPPLEMENT".to_owned(),
        "PHAGS_PA" => "PHAGS-PA".to_owned(),
        _ => match ident.rsplit_once('_') {
            Some((stem, letter))
                if letter.len() == 1 && stem != "LINEAR" && !stem.ends_with("_EXTENSION") =>
            {
                format!("{}-{letter}", stem.replace('_', " "))
            }
            _ => ident.replace('_', " "),
        },
    };
    (written == key || written.replace(' ', "") == key).then_some(Class::Block(id))
}
fn category_class(name: &str, f: u8) -> Option<Class> {
    const CATEGORIES: [&str; 31] = [
        "Cn", "Lu", "Ll", "Lt", "Lm", "Lo", "Mn", "Me", "Mc", "Nd", "Nl", "No", "Zs", "Zl", "Zp",
        "Cc", "Cf", "", "Co", "Cs", "Pd", "Ps", "Pe", "Pc", "Po", "Sm", "Sc", "Sk", "So", "Pi",
        "Pf",
    ];
    let mut mask = 0;
    for (i, cat) in CATEGORIES.iter().enumerate() {
        if !cat.is_empty()
            && (name == *cat
                || name.len() == 1 && cat.starts_with(name)
                || name == "LD" && (letter(i as u16) || i == 9)
                || (name == "LC" || f & I != 0 && matches!(name, "Lu" | "Ll" | "Lt"))
                    && matches!(i, 1..=3))
        {
            mask |= 1 << i;
        }
    }
    (mask != 0).then_some(Class::Category(mask))
}
fn unicode_property(name: &str, f: u8) -> Option<Class> {
    use Class::{Has, Predicate as P};
    Some(match name.to_ascii_uppercase().as_str() {
        "ALPHABETIC" | "ALPHA" => Has(1 << 5),
        "IDEOGRAPHIC" => Has(1 << 6),
        "LOWERCASE" | "LOWER" | "UPPERCASE" | "UPPER" | "TITLECASE" if f & I != 0 => {
            P(|c| traits(c) & 384 != 0 || category(c) == 3)
        }
        "LOWERCASE" | "LOWER" => Has(1 << 7),
        "UPPERCASE" | "UPPER" => Has(1 << 8),
        "TITLECASE" => P(|c| category(c) == 3),
        "WHITE_SPACE" | "WHITESPACE" | "SPACE" => P(|c| space(c, true)),
        "CONTROL" | "CNTRL" => P(|c| category(c) == 15),
        "PUNCTUATION" | "PUNCT" => P(|c| matches!(category(c), 20..=24 | 29 | 30)),
        "DIGIT" => P(|c| category(c) == 9),
        "HEX_DIGIT" | "XDIGIT" | "HEXDIGIT" => {
            P(
                |c| {
                    category(c) == 9 || matches!(c,65..=70|97..=102|0xff21..=0xff26|0xff41..=0xff46)
                },
            )
        }
        "LETTER" => P(|c| letter(category(c))),
        "ASSIGNED" => P(|c| category(c) != 0),
        "NONCHARACTER_CODE_POINT" | "NONCHARACTERCODEPOINT" => {
            P(|c| c & 0xffff >= 0xfffe || (0xfdd0..=0xfdef).contains(&c))
        }
        "ALNUM" => P(|c| traits(c) & 32 != 0 || category(c) == 9),
        "BLANK" => P(|c| c == 9 || category(c) == 12),
        "GRAPH" => P(|c| !matches!(category(c), 0 | 12..=15 | 19)),
        "PRINT" => P(|c| !matches!(category(c), 0 | 13..=15 | 19)),
        "WORD" => P(|c| word(c, true)),
        "JOIN_CONTROL" | "JOINCONTROL" => P(|c| matches!(c, 0x200c | 0x200d)),
        _ => return None,
    })
}
fn property(name: &str, f: u8) -> Option<Class> {
    if let Some((key, value)) = name.split_once('=') {
        return match key.to_ascii_lowercase().as_str() {
            "sc" | "script" => script(value),
            "blk" | "block" => block(value),
            "gc" | "general_category" => named_property(value, f),
            _ => None,
        };
    }
    if let Some(s) = name.strip_prefix("In") {
        return block(s);
    }
    if let Some(s) = name.strip_prefix("Is") {
        return unicode_property(s, f)
            .or_else(|| named_property(s, f))
            .or_else(|| script(s));
    }
    if f & UCLASS != 0
        && matches!(
            name.to_ascii_uppercase().as_str(),
            "LOWER"
                | "UPPER"
                | "ALPHA"
                | "DIGIT"
                | "ALNUM"
                | "PUNCT"
                | "GRAPH"
                | "PRINT"
                | "BLANK"
                | "CNTRL"
                | "XDIGIT"
                | "SPACE"
        )
    {
        return unicode_property(name, f);
    }
    named_property(name, f)
}

// In Java, general_category also accepts the exact names of the
// built-in Java and ASCII predicates, independent of the Unicode flag.
fn named_property(name: &str, f: u8) -> Option<Class> {
    use Class::{Has, Predicate as P};
    if let Some(cat) = category_class(name, f) {
        return Some(cat);
    }
    Some(match name {
        "all" => P(|_| true),
        "L1" => P(|c| c <= 255),
        "ASCII" => P(|c| c < 128),
        "Lower" | "Upper" if f & I != 0 => P(|c| c < 128 && (c as u8).is_ascii_alphabetic()),
        "Lower" => P(|c| (97..=122).contains(&c)),
        "Upper" => P(|c| (65..=90).contains(&c)),
        "Alpha" => P(|c| c < 128 && (c as u8).is_ascii_alphabetic()),
        "Digit" => P(|c| digit(c, false)),
        "Alnum" => P(|c| c < 128 && (c as u8).is_ascii_alphanumeric()),
        "Punct" => P(|c| c < 128 && (c as u8).is_ascii_punctuation()),
        "Graph" => P(|c| (33..=126).contains(&c)),
        "Print" => P(|c| (32..=126).contains(&c)),
        "Blank" => P(|c| c == 9 || c == 32),
        "Cntrl" => P(|c| c < 32 || c == 127),
        "XDigit" => P(|c| c < 128 && (c as u8).is_ascii_hexdigit()),
        "Space" => P(|c| space(c, false)),
        "javaLowerCase" | "javaUpperCase" | "javaTitleCase" if f & I != 0 => {
            P(|c| traits(c) & 384 != 0 || category(c) == 3)
        }
        "javaLowerCase" => Has(1 << 7),
        "javaUpperCase" => Has(1 << 8),
        "javaTitleCase" => P(|c| category(c) == 3),
        "javaDigit" => P(|c| digit(c, true)),
        "javaDefined" => P(|c| category(c) != 0),
        "javaLetter" => P(|c| letter(category(c))),
        "javaLetterOrDigit" => P(|c| letter(category(c)) || category(c) == 9),
        "javaAlphabetic" => Has(1 << 5),
        "javaIdeographic" => Has(1 << 6),
        "javaJavaIdentifierStart" => Has(1 << 10),
        "javaJavaIdentifierPart" => Has(1 << 11),
        "javaUnicodeIdentifierStart" => Has(1 << 12),
        "javaUnicodeIdentifierPart" => Has(1 << 13),
        "javaIdentifierIgnorable" => Has(1 << 14),
        "javaSpaceChar" => P(|c| matches!(category(c), 12..=14)),
        "javaWhitespace" => Has(1 << 9),
        "javaISOControl" => P(|c| matches!(c,0..=31|127..=159)),
        "javaMirrored" => Has(1 << 15),
        _ => return None,
    })
}

#[derive(Debug, Clone, Copy)]
enum Boundary {
    PreviousEnd,
    Start,
    End,
    BeginInput,
    EndInput,
    FinalTerminator,
    Word(bool),
    Grapheme,
}
#[derive(Debug, Clone, Copy, PartialEq)]
enum Mode {
    Greedy,
    Reluctant,
    Possessive,
}
#[derive(Debug, Clone, Copy)]
struct LookBehind {
    min: usize,
    max: usize,
    code_points: bool,
}
#[derive(Debug, Clone)]
enum Node {
    Char(Class, u8),
    Boundary(Boundary, u8),
    Break,
    Cluster,
    Backref(usize, u8),
    Sequence(Vec<Node>),
    Branch(Vec<Node>),
    Capture(usize, Box<Node>),
    Atomic(Box<Node>),
    Look {
        inner: Box<Node>,
        positive: bool,
        behind: Option<LookBehind>,
    },
    Repeat {
        inner: Box<Node>,
        min: usize,
        max: usize,
        mode: Mode,
        curly_group: bool,
    },
}
impl Node {
    fn deterministic(&self) -> bool {
        match self {
            Self::Capture(_, child) => child.deterministic(),
            Self::Sequence(sequence) => sequence.iter().all(Self::deterministic),
            Self::Branch(_) | Self::Repeat { .. } => false,
            _ => true,
        }
    }
    fn nested_capture(&self) -> bool {
        match self {
            Self::Capture(..) => true,
            Self::Sequence(sequence) => sequence.iter().any(Self::nested_capture),
            _ => false,
        }
    }
    fn width(&self) -> Option<(usize, usize)> {
        self.study::<false>().map(|(min, max, _)| (min, max))
    }
    fn study<const LOOKBEHIND: bool>(&self) -> Option<(usize, usize, bool)> {
        match self {
            Self::Char(..) => Some((1, 1, true)),
            Self::Boundary(..) | Self::Look { .. } => Some((0, 0, true)),
            Self::Break => Some((1, 2, true)),
            // XGrapheme.study increments minLength only.
            Self::Cluster if LOOKBEHIND => Some((1, 0, false)),
            Self::Cluster => Some((1, INF, false)),
            Self::Backref(..) => None,
            Self::Capture(_, n) | Self::Atomic(n) => n.study::<LOOKBEHIND>(),
            Self::Sequence(seq) => {
                let (mut lo, mut hi) = (0usize, 0usize);
                let mut deterministic = true;
                for n in seq {
                    let (a, b, fixed) = n.study::<LOOKBEHIND>()?;
                    deterministic &= fixed;
                    lo = lo.saturating_add(a);
                    hi = hi.saturating_add(b)
                }
                Some((lo, hi, deterministic))
            }
            Self::Branch(seq) => {
                let (mut lo, mut hi) = (usize::MAX, 0usize);
                for n in seq {
                    let (a, b, _) = n.study::<LOOKBEHIND>()?;
                    lo = lo.min(a);
                    hi = hi.max(b)
                }
                Some((lo, hi, false))
            }
            Self::Repeat {
                inner,
                min,
                max,
                curly_group,
                ..
            } => {
                let (a, b, fixed) = inner.study::<LOOKBEHIND>()?;
                // Pattern.group0 lowers a nondeterministic repeated group
                // to Loop or LazyLoop. Their study() clears maxValid even
                // when the repetition itself has a finite upper bound.
                if LOOKBEHIND && *curly_group && !fixed {
                    return None;
                }
                let upper = b.checked_mul(*max)?;
                if upper > INF {
                    return None;
                }
                Some((a.saturating_mul(*min), upper, fixed && min == max))
            }
        }
    }
}

fn unquote(expr: &str) -> Vec<char> {
    let mut source = expr.chars().peekable();
    let mut text = Vec::with_capacity(expr.len());
    let mut quoted = false;
    let mut first = false;
    while let Some(c) = source.next() {
        if quoted {
            if c == '\\' && source.peek() == Some(&'E') {
                source.next();
                quoted = false;
                continue;
            }
            if first && c.is_ascii_digit() {
                text.extend(['\\', 'x', '3']);
            } else if c.is_ascii() && !c.is_ascii_alphanumeric() {
                text.push('\\');
            }
            first = false;
            text.push(c);
        } else if c == '\\' {
            if source.peek() == Some(&'Q') {
                source.next();
                quoted = true;
                first = true;
            } else {
                text.push(c);
                text.extend(source.next());
            }
        } else {
            text.push(c)
        }
    }
    text
}

struct Parser<'a> {
    source: &'a str,
    text: Vec<char>,
    pos: usize,
    flags: u8,
    groups: usize,
    names: HashMap<String, usize>,
    depth: usize,
    deep_class: bool,
}
impl<'a> Parser<'a> {
    fn new(expr: &'a str) -> Self {
        Self {
            source: expr,
            text: unquote(expr),
            pos: 0,
            flags: 0,
            groups: 0,
            names: HashMap::new(),
            depth: 0,
            deep_class: false,
        }
    }
    fn error(&self, message: impl Into<String>, index: usize) -> JavaException {
        let mut text = message.into();
        if index != NONE {
            text.push_str(&format!(" near index {index}"))
        }
        text.push('\n');
        text.push_str(self.source);
        if index < self.source.encode_utf16().count() {
            text.push('\n');
            text.push_str(&" ".repeat(index));
            text.push('^')
        }
        JavaException::new("java.util.regex.PatternSyntaxException", text)
    }
    fn prior(&self, message: impl Into<String>) -> JavaException {
        self.error(message, self.pos.wrapping_sub(1))
    }
    fn here(&self, message: impl Into<String>) -> JavaException {
        self.error(message, self.pos)
    }
    fn raw(&self) -> Option<char> {
        self.text.get(self.pos).copied()
    }
    fn take(&mut self) -> Option<char> {
        let c = self.raw()?;
        self.pos += 1;
        Some(c)
    }
    fn poll(&mut self, c: char) -> bool {
        if self.raw() == Some(c) {
            self.pos += 1;
            true
        } else {
            false
        }
    }
    fn peek(&mut self) -> Option<char> {
        if self.flags & X != 0 {
            loop {
                match self.raw() {
                    Some(' ' | '\t'..='\r') => self.pos += 1,
                    Some('#') => {
                        self.pos += 1;
                        while self
                            .raw()
                            .is_some_and(|c| !line(c as u32, self.flags & D != 0))
                        {
                            self.pos += 1
                        }
                    }
                    _ => break,
                }
            }
        }
        self.raw()
    }
    fn depth(&mut self) -> JResult<()> {
        if self.depth >= MAX_DEPTH {
            return Err(self.here("Stack overflow during pattern compilation"));
        }
        self.depth += 1;
        Ok(())
    }
    fn expr(&mut self) -> JResult<Node> {
        let mut branches = Vec::new();
        loop {
            let mut seq = Vec::new();
            while let Some(c) = self.peek() {
                if c == ')' || c == '|' {
                    break;
                }
                let f = self.flags;
                self.pos += 1;
                // An atomic group is emitted as one node. It does not go
                // through the group-tail loop rewrite for a counted closure.
                let group = c == '(' && !self.text[self.pos..].starts_with(&['?', '>']);
                let atom = match c {
                    '(' => match self.group()? {
                        None => continue,
                        Some(node) => node,
                    },
                    '[' => {
                        self.deep_class = false;
                        let mut class = self.class()?;
                        if self.deep_class {
                            let mut program = Vec::new();
                            class.flatten(&mut program);
                            class = Class::Program(program);
                        }
                        Node::Char(class, f)
                    }
                    '\\' => self.escape(false)?,
                    '.' => Node::Char(Class::Dot, f),
                    '^' => Node::Boundary(Boundary::Start, f),
                    '$' => Node::Boundary(Boundary::End, f),
                    '*' | '+' | '?' => {
                        return Err(self.prior(format!("Dangling meta character '{c}'")));
                    }
                    '{' => {
                        self.pos -= 1;
                        Node::Sequence(vec![])
                    }
                    _ => Node::Char(Class::Single(c as u32), f),
                };
                seq.push(self.quantify(atom, group)?);
            }
            branches.push(if seq.len() == 1 {
                seq.pop().unwrap()
            } else {
                Node::Sequence(seq)
            });
            if !self.poll('|') {
                break;
            }
        }
        Ok(if branches.len() == 1 {
            branches.pop().unwrap()
        } else {
            Node::Branch(branches)
        })
    }
    fn count(&mut self) -> JResult<usize> {
        let mut count = 0;
        while let Some(d) = self.peek().and_then(|c| c.to_digit(10)) {
            count = count * 10 + d as usize;
            if count > INF {
                return Err(self.here("Illegal repetition range"));
            }
            self.pos += 1;
        }
        Ok(count)
    }
    fn quantify(&mut self, inner: Node, group: bool) -> JResult<Node> {
        let (min, max) = match self.peek() {
            Some('*') => {
                self.pos += 1;
                (0, INF)
            }
            Some('+') => {
                self.pos += 1;
                (1, INF)
            }
            Some('?') => {
                self.pos += 1;
                (0, 1)
            }
            Some('{') => {
                self.pos += 1;
                if !self.raw().is_some_and(|c| c.is_ascii_digit()) {
                    return Err(self.here("Illegal repetition"));
                }
                let low = self.count()?;
                let high = if self.poll(',') {
                    if self.peek() == Some('}') {
                        INF
                    } else {
                        self.count()?
                    }
                } else {
                    low
                };
                if !self.poll('}') {
                    return Err(self.here("Unclosed counted closure"));
                }
                if high < low {
                    return Err(self.prior("Illegal repetition range"));
                }
                (low, high)
            }
            _ => return Ok(inner),
        };
        let mode = match self.peek() {
            Some('?') => {
                self.pos += 1;
                Mode::Reluctant
            }
            Some('+') => {
                self.pos += 1;
                Mode::Possessive
            }
            _ => Mode::Greedy,
        };
        Ok(Node::Repeat {
            inner: Box::new(inner),
            min,
            max,
            mode,
            curly_group: group && (min, max) != (0, 1) && mode != Mode::Possessive,
        })
    }
    fn group_name(&mut self) -> JResult<String> {
        let mut name = String::new();
        if !self.peek().is_some_and(|c| c.is_ascii_alphabetic()) {
            return Err(self.here("capturing group name does not start with a Latin letter"));
        }
        while let Some(c) = self.peek().filter(|c| c.is_ascii_alphanumeric()) {
            self.pos += 1;
            name.push(c)
        }
        if !self.poll('>') {
            return Err(self.here("named capturing group is missing trailing '>'"));
        }
        Ok(name)
    }
    fn modifiers(&mut self) -> JResult<bool> {
        let mut off = false;
        loop {
            let mask = match self.peek() {
                Some('-') if !off => {
                    self.pos += 1;
                    off = true;
                    continue;
                }
                Some('i') => I,
                Some('d') => D,
                Some('m') => M,
                Some('s') => S,
                Some('u') => UCASE,
                Some('x') => X,
                Some('U') => UCLASS | UCASE,
                Some('c') => 0,
                Some(':') => {
                    self.pos += 1;
                    return Ok(true);
                }
                Some(')') => {
                    self.pos += 1;
                    return Ok(false);
                }
                _ => return Err(self.here("Unknown inline modifier")),
            };
            if off {
                self.flags &= !mask
            } else {
                self.flags |= mask
            }
            self.pos += 1;
        }
    }
    fn group(&mut self) -> JResult<Option<Node>> {
        let outer = self.flags;
        let mut capture = true;
        let mut look = None;
        let mut atomic = false;
        if self.peek() == Some('?') {
            self.pos += 1;
            capture = false;
            match self.raw() {
                Some(':') => self.pos += 1,
                Some('>') => {
                    atomic = true;
                    self.pos += 1
                }
                Some('=' | '!') => look = Some((self.take() == Some('='), false)),
                Some('<') => {
                    self.pos += 1;
                    if matches!(self.raw(), Some('=' | '!')) {
                        look = Some((self.take() == Some('='), true))
                    } else {
                        let name = self.group_name()?;
                        if self.names.insert(name.clone(), self.groups + 1).is_some() {
                            return Err(self.prior(format!(
                                "Named capturing group <{name}> is already defined"
                            )));
                        }
                        capture = true;
                    }
                }
                Some('$' | '@') => return Err(self.here("Unknown group type")),
                _ => {
                    if !self.modifiers()? {
                        return Ok(None);
                    }
                }
            }
        }
        if capture {
            self.groups += 1
        }
        let id = self.groups;
        if self.depth >= MAX_GROUP_DEPTH {
            return Err(self.here("Stack overflow during pattern compilation"));
        }
        self.depth()?;
        let body = self.pos;
        let inner = self.expr()?;
        self.depth -= 1;
        self.flags = outer;
        if !self.poll(')') {
            return Err(self.here("Unclosed group"));
        }
        Ok(Some(if let Some((positive, reverse)) = look {
            let behind = if reverse {
                let (min, max, _) = inner.study::<true>().ok_or_else(|| {
                    self.error(
                        "Look-behind group does not have an obvious maximum length",
                        self.pos.saturating_sub(2),
                    )
                })?;
                // Pattern.group0 scans the source from the assertion body
                // through the pattern end to select BehindS or Behind.
                let code_points = self.text[body..].iter().any(|c| c.len_utf16() == 2);
                Some(LookBehind {
                    min,
                    max,
                    code_points,
                })
            } else {
                None
            };
            Node::Look {
                inner: Box::new(inner),
                positive,
                behind,
            }
        } else if atomic {
            Node::Atomic(Box::new(inner))
        } else if capture {
            Node::Capture(id, Box::new(inner))
        } else {
            inner
        }))
    }
    fn hex(&mut self, n: usize, message: &str) -> JResult<u32> {
        let mut value = 0;
        for _ in 0..n {
            let digit = self
                .raw()
                .and_then(|c| c.to_digit(16))
                .ok_or_else(|| self.here(message))?;
            value = value * 16 + digit;
            self.pos += 1;
        }
        Ok(value)
    }
    fn unicode(&mut self) -> JResult<u32> {
        let msg = "Illegal Unicode escape sequence";
        let first = self.hex(4, msg)?;
        if (0xd800..=0xdbff).contains(&first) && self.text[self.pos..].starts_with(&['\\', 'u']) {
            let start = self.pos;
            self.pos += 2;
            let second = self.hex(4, msg)?;
            if (0xdc00..=0xdfff).contains(&second) {
                return Ok(0x10000 + ((first - 0xd800) << 10) + (second - 0xdc00));
            }
            self.pos = start;
        }
        Ok(first)
    }
    fn family(&mut self) -> JResult<Class> {
        let key = if self.poll('{') {
            let start = self.pos;
            while let Some(c) = self.raw() {
                if c == '}' {
                    break;
                }
                self.pos += 1
            }
            if !self.poll('}') {
                return Err(self.here("Unclosed character family"));
            }
            if self.pos == start + 1 {
                return Err(self.prior("Empty character family"));
            }
            self.text[start..self.pos - 1].iter().collect::<String>()
        } else {
            let Some(c) = self.take() else {
                return Err(self.here("Unknown character property name {\0}"));
            };
            c.to_string()
        };
        property(&key, self.flags).ok_or_else(|| {
            if let Some((name, value)) = key.split_once('=') {
                self.prior(format!(
                    "Unknown Unicode property {{name=<{name}>, value=<{value}>}}"
                ))
            } else {
                self.prior(format!("Unknown character property name {{{key}}}"))
            }
        })
    }
    fn named_character(&mut self) -> JResult<u32> {
        if !self.poll('{') {
            return Err(self.here("Illegal character name escape sequence"));
        }
        let start = self.pos;
        while let Some(c) = self.raw() {
            if c == '}' {
                break;
            }
            self.pos += 1
        }
        if !self.poll('}') {
            return Err(self.prior("Unclosed character name escape sequence"));
        }
        let name = self.text[start..self.pos - 1].iter().collect::<String>();
        named_character(&name).ok_or_else(|| self.prior(format!("Unknown character name [{name}]")))
    }
    fn escape(&mut self, in_class: bool) -> JResult<Node> {
        let f = self.flags;
        let c = self.take().ok_or_else(|| {
            if in_class {
                self.here("Unclosed character class")
            } else if self.depth > 0 {
                self.error("Unclosed group", self.pos + 1)
            } else {
                self.here("Unexpected internal error")
            }
        })?;
        if !in_class {
            let boundary = match c {
                'A' => Some(Boundary::BeginInput),
                'G' => Some(Boundary::PreviousEnd),
                'z' => Some(Boundary::EndInput),
                'Z' => Some(Boundary::FinalTerminator),
                'b' if self.text[self.pos..].starts_with(&['{', 'g', '}']) => {
                    self.pos += 3;
                    Some(Boundary::Grapheme)
                }
                'b' | 'B' => Some(Boundary::Word(c == 'b')),
                _ => None,
            };
            if let Some(b) = boundary {
                return Ok(Node::Boundary(b, f));
            }
            match c {
                'X' => return Ok(Node::Cluster),
                'R' => return Ok(Node::Break),
                'k' => {
                    if !self.poll('<') {
                        return Err(
                            self.here("\\k is not followed by '<' for named capturing group")
                        );
                    }
                    let name = self.group_name()?;
                    let id = self.names.get(&name).copied().ok_or_else(|| {
                        self.prior(format!("named capturing group <{name}> does not exist"))
                    })?;
                    return Ok(Node::Backref(id, f));
                }
                '1'..='9' => {
                    let mut id = c as usize - 48;
                    while let Some(d) = self.peek().and_then(|c| c.to_digit(10)) {
                        let n = id * 10 + d as usize;
                        if n > self.groups {
                            break;
                        }
                        self.pos += 1;
                        id = n;
                    }
                    return Ok(Node::Backref(id, f));
                }
                _ => {}
            }
        }
        let mut kind = match c {
            'd' | 'D' => Class::Digit,
            's' | 'S' => Class::Space,
            'w' | 'W' => Class::Word,
            'h' | 'H' => Class::Horizontal,
            'v' | 'V' => Class::Vertical,
            'p' | 'P' => self.family()?,
            _ => Class::Single(match c {
                't' => 9,
                'n' => 10,
                'r' => 13,
                'a' => 7,
                'f' => 12,
                'e' => 27,
                '0' => {
                    let first = self
                        .raw()
                        .and_then(|v| v.to_digit(8))
                        .ok_or_else(|| self.here("Illegal octal escape sequence"))?;
                    self.pos += 1;
                    let mut value = first;
                    for _ in 0..if first < 4 { 2 } else { 1 } {
                        let Some(d) = self.raw().and_then(|v| v.to_digit(8)) else {
                            break;
                        };
                        value = value * 8 + d;
                        self.pos += 1;
                    }
                    value
                }
                'x' if self.poll('{') => {
                    let mut value = 0;
                    let start = self.pos;
                    while let Some(d) = self.raw().and_then(|v| v.to_digit(16)) {
                        value = value * 16 + d;
                        if value > 0x10ffff {
                            return Err(self.here("Hexadecimal codepoint is too big"));
                        }
                        self.pos += 1;
                    }
                    if self.pos == start {
                        return Err(self.prior("Illegal hexadecimal escape sequence"));
                    }
                    if !self.poll('}') {
                        return Err(self.here("Unclosed hexadecimal escape sequence"));
                    }
                    value
                }
                'x' => self.hex(2, "Illegal hexadecimal escape sequence")?,
                'u' => self.unicode()?,
                'c' => {
                    (self
                        .take()
                        .ok_or_else(|| self.prior("Illegal control escape sequence"))?
                        as u32)
                        ^ 64
                }
                'N' => self.named_character()?,
                c if !c.is_ascii_alphanumeric() => c as u32,
                _ => return Err(self.prior("Illegal/unsupported escape sequence")),
            }),
        };
        if matches!(c, 'D' | 'S' | 'W' | 'H' | 'V' | 'P') {
            kind = kind.negate()
        }
        Ok(Node::Char(kind, f))
    }
    fn class_char(&mut self) -> JResult<Class> {
        let c = self
            .take()
            .ok_or_else(|| self.prior("Unclosed character class"))?;
        match c {
            '\\' => match self.escape(true)? {
                Node::Char(c, _) => Ok(c),
                _ => unreachable!(),
            },
            '[' => self.class(),
            _ => Ok(Class::Single(c as u32)),
        }
    }
    fn class(&mut self) -> JResult<Class> {
        self.depth()?;
        self.deep_class |= self.depth > INLINE_DEPTH;
        let neg = self.poll('^');
        let mut intersection = Vec::new();
        let mut union = Vec::new();
        let mut first = true;
        loop {
            let Some(c) = self.peek() else {
                return Err(self.prior("Unclosed character class"));
            };
            if c == ']' && !first {
                if !union.is_empty() {
                    intersection.push(merge_class(union, false))
                }
                if intersection.is_empty() {
                    return Err(self.prior("Bad class syntax"));
                }
                self.pos += 1;
                break;
            }
            first = false;
            if c == '&' && self.text[self.pos..].starts_with(&['&', '&']) {
                self.pos += 2;
                if !union.is_empty() {
                    intersection.push(merge_class(std::mem::take(&mut union), false))
                }
                continue;
            }
            let mut item = self.class_char()?;
            if matches!(item, Class::Vertical) && self.peek() == Some('-') {
                item = Class::Single(11)
            }
            if let Class::Single(a) = item
                && c != '['
                && self.peek() == Some('-')
                && !matches!(self.text.get(self.pos + 1), Some(']' | '['))
            {
                self.pos += 1;
                self.peek();
                match self.text.get(self.pos..).unwrap_or_default() {
                    [] => return Err(self.here("Illegal character range")),
                    ['\\'] => return Err(self.error("Illegal character range", self.pos + 1)),
                    ['\\', 'p' | 'P', ..] => {
                        return Err(self.error("Illegal/unsupported escape sequence", self.pos + 1));
                    }
                    _ => {}
                }
                let end = self.class_char()?;
                let end = if matches!(end, Class::Vertical) {
                    Class::Single(11)
                } else {
                    end
                };
                match end {
                    Class::Single(b) if a <= b => union.push(Class::Range(a, b)),
                    _ => return Err(self.prior("Illegal character range")),
                }
            } else {
                union.push(item)
            }
        }
        self.depth -= 1;
        let value = merge_class(intersection, true);
        Ok(if neg { value.negate() } else { value })
    }
}

fn merge_class(mut items: Vec<Class>, intersection: bool) -> Class {
    if items.len() == 1 {
        items.pop().unwrap()
    } else if intersection {
        Class::All(items)
    } else {
        Class::Any(items)
    }
}

#[derive(Debug, Clone)]
enum Op {
    Accept,
    Char(Class, u8, usize),
    Run {
        class: Class,
        flags: u8,
        min: usize,
        max: usize,
        mode: Mode,
        next: usize,
    },
    Branch(usize, usize),
    Anchor(Boundary, u8, usize),
    LineBreak(usize),
    Cluster(usize),
    Backref(usize, u8, usize),
    Open(usize, usize),
    Close(usize, usize),
    Cut(usize),
    Commit(usize),
    Look {
        entry: usize,
        next: usize,
        behind: Option<LookBehind>,
        positive: bool,
    },
    Init(usize, usize),
    Loop {
        slot: usize,
        min: usize,
        max: usize,
        mode: Mode,
        body: usize,
        next: usize,
    },
}

/// An immutable compiled expression. Captures and backtracking state are per match.
#[derive(Debug, Clone)]
pub struct Pattern {
    code: Vec<Op>,
    entry: usize,
    names: HashMap<String, usize>,
    groups: usize,
    slots: usize,
    regular: bool,
    utf16_search: bool,
    // For each instruction, the starting position slot of the nearest
    // enclosing loop whose body can match the empty string.
    nullable_parent: Vec<usize>,
}
impl Pattern {
    pub fn compile(expr: &str) -> JResult<Self> {
        Self::compile_with_flags(expr, 0)
    }

    /// Pattern.compile(expr, Pattern.CASE_INSENSITIVE). Set the parser
    /// flag directly so syntax errors retain the original source and index.
    pub fn compile_case_insensitive(expr: &str) -> JResult<Self> {
        Self::compile_with_flags(expr, I)
    }

    fn compile_with_flags(expr: &str, flags: u8) -> JResult<Self> {
        if expr
            .bytes()
            .filter(|c| matches!(c, b'(' | b'['))
            .nth(INLINE_DEPTH)
            .is_none()
        {
            return Self::parse(expr, flags);
        }
        // Reserve additional virtual stack only for unusually complex patterns.
        // No worker thread survives compilation or is needed for matching.
        std::thread::scope(|scope| {
            std::thread::Builder::new()
                .stack_size(64 * 1024 * 1024)
                .spawn_scoped(scope, || Self::parse(expr, flags))
                .map_err(|_| {
                    JavaException::new(
                        "java.lang.OutOfMemoryError",
                        "unable to create native thread",
                    )
                })?
                .join()
                .unwrap_or_else(|e| std::panic::resume_unwind(e))
        })
    }
    fn parse(expr: &str, flags: u8) -> JResult<Self> {
        let mut parser = Parser::new(expr);
        parser.flags = flags;
        let root = parser.expr()?;
        if parser.raw().is_some() {
            return Err(parser.prior("Unmatched closing ')'"));
        }
        let groups = parser.groups + 1;
        let mut pattern = Self {
            code: vec![Op::Accept],
            names: parser.names,
            entry: 0,
            groups,
            slots: groups * 3,
            regular: true,
            utf16_search: false,
            nullable_parent: Vec::new(),
        };
        pattern.entry = pattern.emit(root, 0);
        Ok(pattern)
    }
    fn op(&mut self, op: Op) -> usize {
        let pc = self.code.len();
        self.code.push(op);
        pc
    }
    // Emit backwards so branches can share their continuation without cloning it.
    fn emit(&mut self, node: Node, next: usize) -> usize {
        match node {
            Node::Char(c, f) => self.op(Op::Char(c, f, next)),
            Node::Boundary(b, f) => {
                self.utf16_search |= matches!(b, Boundary::Word(_)) && f & UCLASS == 0;
                if matches!(b, Boundary::Grapheme) {
                    self.regular = false;
                }
                self.op(Op::Anchor(b, f, next))
            }
            Node::Break => self.op(Op::LineBreak(next)),
            Node::Cluster => self.op(Op::Cluster(next)),
            Node::Backref(n, f) => {
                self.regular = false;
                self.utf16_search |= f & I != 0;
                self.op(Op::Backref(n, f, next))
            }
            Node::Sequence(children) => children
                .into_iter()
                .rev()
                .fold(next, |n, c| self.emit(c, n)),
            Node::Branch(branches) => {
                let mut branches = branches.into_iter().rev();
                let mut alt = self.emit(branches.next().unwrap(), next);
                for b in branches {
                    let first = self.emit(b, next);
                    alt = self.op(Op::Branch(first, alt));
                }
                alt
            }
            Node::Capture(n, inner) => {
                let end = self.op(Op::Close(n, next));
                let body = self.emit(*inner, end);
                self.op(Op::Open(n, body))
            }
            Node::Atomic(inner) => {
                self.regular = false;
                let end = self.op(Op::Commit(next));
                let first = self.emit(*inner, end);
                self.op(Op::Cut(first))
            }
            Node::Look {
                inner,
                positive,
                behind,
            } => {
                // Assertions can commit captures even on a path that later fails.
                self.regular = false;
                self.utf16_search |= behind.is_some_and(|b| !b.code_points && b.max != 0);
                let entry = self.emit(*inner, 0);
                self.op(Op::Look {
                    entry,
                    next,
                    behind,
                    positive,
                })
            }
            Node::Repeat {
                inner,
                min,
                max,
                mode,
                ..
            } => {
                if max == 0 {
                    return next;
                }
                let inner = match *inner {
                    Node::Char(class, flags) => {
                        return self.op(Op::Run {
                            class,
                            flags,
                            min,
                            max,
                            mode,
                            next,
                        });
                    }
                    // For a deterministic, zero-width capture, Java's repeated group
                    // commits nested captures but does not commit the optional outer one.
                    Node::Capture(_, body)
                        if min == 0
                            && max > 1
                            && mode != Mode::Possessive
                            && body.width() == Some((0, 0)) =>
                    {
                        *body
                    }
                    // The deterministic counted-group path commits captures in
                    // the body before the outer group tries its continuation.
                    Node::Capture(id, body)
                        if !(min == 0 && max == 1)
                            && body.deterministic()
                            && body.nested_capture() =>
                    {
                        Node::Capture(id, Box::new(Node::Atomic(body)))
                    }
                    inner => inner,
                };
                let exit = if mode == Mode::Possessive {
                    self.regular = false;
                    self.op(Op::Commit(next))
                } else {
                    next
                };
                let first = if min == 0 && max == 1 {
                    let body = self.emit(inner, exit);
                    if mode == Mode::Reluctant {
                        self.op(Op::Branch(exit, body))
                    } else {
                        self.op(Op::Branch(body, exit))
                    }
                } else {
                    if max != INF || min > 1 {
                        self.regular = false
                    }
                    let slot = self.slots;
                    self.slots += 2;
                    let entry = self.op(Op::Accept);
                    let nullable = inner.width().is_none_or(|(low, _)| low == 0);
                    let body = self.emit(inner, entry);
                    if nullable {
                        self.nullable_parent.resize(self.code.len(), NONE);
                        for guard in &mut self.nullable_parent[entry + 1..] {
                            if *guard == NONE {
                                *guard = slot + 1;
                            }
                        }
                    }
                    self.code[entry] = Op::Loop {
                        slot,
                        min,
                        max,
                        mode,
                        body,
                        next: exit,
                    };
                    self.op(Op::Init(slot, entry))
                };
                if mode == Mode::Possessive {
                    self.op(Op::Cut(first))
                } else {
                    first
                }
            }
        }
    }

    /// The first Matcher.find() on a fresh matcher. A zero-width match,
    /// including one at the end of the input, also succeeds.
    pub fn find(&self, name: &str) -> JResult<bool> {
        if self.utf16_search && name.as_bytes().iter().any(|&b| b >= 0xf0) {
            // Each entry is Character.codePointAt(name, utf16_offset).
            // A lookbehind may begin at the low half of a surrogate pair.
            let mut units = Vec::with_capacity(name.len());
            for c in name.chars() {
                units.push(u32::from(c));
                if c.len_utf16() == 2 {
                    units.push(0xdc00 | (u32::from(c) & 0x3ff));
                }
            }
            return self.find_until::<true>(&units, |_, _| true);
        }
        let input: Vec<u32> = name.chars().map(u32::from).collect();
        self.find_until::<false>(&input, |_, _| true)
    }

    /// Repeated Matcher.find() for ASCII input. The callback receives
    /// Java start() and end() offsets, with end exclusive.
    pub fn find_all_ascii(&self, name: &[u8], mut visit: impl FnMut(usize, usize)) -> JResult<()> {
        if !name.is_ascii() {
            return Err(JavaException::new(
                "java.lang.IllegalArgumentException",
                "find_all_ascii requires ASCII input",
            ));
        }
        let input: Vec<u32> = name.iter().copied().map(u32::from).collect();
        self.find_until::<false>(&input, |start, end| {
            visit(start, end);
            false
        })?;
        Ok(())
    }

    // Keep the full input for lookbehind and anchors. Offsets are exposed
    // to callers only for ASCII, where both representations coincide.
    fn find_until<const UTF16: bool>(
        &self,
        input: &[u32],
        mut stop: impl FnMut(usize, usize) -> bool,
    ) -> JResult<bool> {
        let mut vm = Matcher {
            pattern: self,
            input,
            slots: vec![NONE; self.slots],
            undo: Vec::new(),
            last: 0,
            error: None,
        };
        let (mut last, mut start) = (0, 0);
        while start <= input.len() {
            vm.slots.fill(NONE);
            vm.undo.clear();
            vm.last = last;
            let found = vm.run::<UTF16>(start, false, last);
            if let Some(error) = vm.error.take() {
                return Err(error);
            }
            if found {
                if stop(start, vm.last) {
                    return Ok(true);
                }
                last = vm.last;
                start = last + usize::from(start == last);
            } else {
                if start == input.len() {
                    break;
                }
                start = advance::<UTF16>(input, start);
            }
        }
        Ok(false)
    }

    /// Replace non-overlapping matches with a literal string. Picard uses
    /// this for the constant BAI suffix, including when the supplied
    /// extension itself contains regex operators.
    pub fn replace_all_literal(&self, name: &str, replacement: &str) -> JResult<String> {
        self.replace_impl(name, replacement, true)
    }

    /// Apply Java replacement syntax only when a match is found.
    pub fn replace_all(&self, name: &str, replacement: &str) -> JResult<String> {
        self.replace_impl(name, replacement, false)
    }
    fn expand<'a>(
        &self,
        out: &mut String,
        replacement: &str,
        capture: impl Fn(usize) -> &'a str,
    ) -> JResult<()> {
        let invalid = |msg: &str| JavaException::new("java.lang.IllegalArgumentException", msg);
        let mut chars = replacement.chars().peekable();
        while let Some(c) = chars.next() {
            match c {
                '\\' => out.push(
                    chars
                        .next()
                        .ok_or_else(|| invalid("character to be escaped is missing"))?,
                ),
                '$' => {
                    let next = chars.next().ok_or_else(|| {
                        invalid("Illegal group reference: group index is missing")
                    })?;
                    let index = if next == '{' {
                        let mut name = String::new();
                        while chars.peek().is_some_and(char::is_ascii_alphanumeric) {
                            name.push(chars.next().unwrap());
                        }
                        if name.is_empty() {
                            return Err(invalid("named capturing group has 0 length name"));
                        }
                        if chars.next() != Some('}') {
                            return Err(invalid("named capturing group is missing trailing '}'"));
                        }
                        if name.as_bytes()[0].is_ascii_digit() {
                            return Err(invalid(&format!(
                                "capturing group name {{{name}}} starts with digit character"
                            )));
                        }
                        *self
                            .names
                            .get(&name)
                            .ok_or_else(|| invalid(&format!("No group with name {{{name}}}")))?
                    } else {
                        let mut n = next
                            .to_digit(10)
                            .ok_or_else(|| invalid("Illegal group reference"))?
                            as usize;
                        while let Some(d) = chars.peek().and_then(|d| d.to_digit(10)) {
                            let candidate = n * 10 + d as usize;
                            if candidate >= self.groups {
                                break;
                            }
                            n = candidate;
                            chars.next();
                        }
                        if n >= self.groups {
                            return Err(JavaException::new(
                                "java.lang.IndexOutOfBoundsException",
                                format!("No group {n}"),
                            ));
                        }
                        n
                    };
                    out.push_str(capture(index));
                }
                _ => out.push(c),
            }
        }
        Ok(())
    }
    fn replace_impl(&self, name: &str, replacement: &str, literal: bool) -> JResult<String> {
        let input: Vec<u32> = name.chars().map(u32::from).collect();
        let offsets: Vec<usize> = name
            .char_indices()
            .map(|(i, _)| i)
            .chain(std::iter::once(name.len()))
            .collect();
        let mut output = String::with_capacity(name.len());
        let (mut copied, mut start) = (0, 0);
        while start <= input.len() {
            let mut vm = Matcher {
                pattern: self,
                input: &input,
                slots: vec![NONE; self.slots],
                undo: Vec::new(),
                last: copied,
                error: None,
            };
            let found = vm.run::<false>(start, false, copied);
            if let Some(error) = vm.error {
                return Err(error);
            }
            if !found {
                start += 1;
                continue;
            }
            output.push_str(&name[offsets[copied]..offsets[start]]);
            if literal {
                output.push_str(replacement);
            } else {
                self.expand(&mut output, replacement, |group| {
                    if group == 0 {
                        return &name[offsets[start]..offsets[vm.last]];
                    }
                    let (a, b) = (vm.slots[group * 3], vm.slots[group * 3 + 1]);
                    if a == NONE {
                        ""
                    } else {
                        &name[offsets[a]..offsets[b]]
                    }
                })?;
            }
            copied = vm.last;
            start = copied + usize::from(copied == start);
        }
        output.push_str(&name[offsets[copied]..]);
        Ok(output)
    }

    /// Match the whole input. Slot zero holds the input, and a group that
    /// did not participate is None, unlike a group that matched an empty span.
    pub fn matches(&self, name: &str) -> JResult<Option<Vec<Option<JStr>>>> {
        let input: Vec<u32> = name.chars().map(u32::from).collect();
        let mut vm = Matcher {
            pattern: self,
            input: &input,
            slots: vec![NONE; self.slots],
            undo: Vec::new(),
            last: 0,
            error: None,
        };
        let success = vm.run::<false>(0, true, 0);
        if let Some(error) = vm.error {
            return Err(error);
        }
        if !success {
            return Ok(None);
        }
        let mut out = Vec::with_capacity(self.groups);
        out.push(Some(JStr::from(name)));
        let ascii = name.len() == input.len();
        for group in 1..self.groups {
            let a = vm.slots[group * 3];
            let b = vm.slots[group * 3 + 1];
            out.push(if a == NONE {
                None
            } else if ascii {
                Some(JStr::from(&name[a..b]))
            } else {
                Some(JStr::from(
                    input[a..b]
                        .iter()
                        .filter_map(|&v| char::from_u32(v))
                        .collect::<String>(),
                ))
            });
        }
        Ok(Some(out))
    }
}

// In the UTF-16 view a high surrogate holds the pair's code point, and
// the next slot holds the low surrogate that codePointAt would see there.
fn advance<const UTF16: bool>(s: &[u32], i: usize) -> usize {
    i + 1 + usize::from(UTF16 && s[i] > 0xffff)
}
fn retreat<const UTF16: bool>(s: &[u32], i: usize) -> usize {
    i - 1 - usize::from(UTF16 && i >= 2 && s[i - 2] > 0xffff)
}
fn retreat_by(s: &[u32], mut pos: usize, count: usize) -> usize {
    if count >= pos {
        return 0;
    }
    for _ in 0..count {
        if pos == 0 {
            break;
        }
        pos = retreat::<true>(s, pos);
    }
    pos
}

// JDK 17 CIBackRef performs one comparison per UTF-16 unit in the
// captured span, advancing each cursor by one code point. With paired
// surrogates it can read past the end even after its initial length check.
fn ci_backref(s: &[u32], mut pos: usize, mut start: usize, end: usize, f: u8) -> JResult<bool> {
    let at = |i: usize| {
        s.get(i).copied().ok_or_else(|| {
            JavaException::new(
                "java.lang.StringIndexOutOfBoundsException",
                format!("index {i}, length {}", s.len()),
            )
        })
    };
    let units = end - start;
    for _ in 0..units {
        if !equal(at(pos)?, at(start)?, f) {
            return Ok(false);
        }
        pos = advance::<true>(s, pos);
        start = advance::<true>(s, start);
    }
    Ok(true)
}

fn boundary_word(input: &[u32], at: usize, unicode: bool) -> bool {
    let Some(&c) = input.get(at) else {
        return false;
    };
    if unicode {
        return word(c, true);
    }
    let is_base = |v| letter(category(v)) || category(v) == 9;
    if c == 95 || is_base(c) {
        return true;
    }
    // The default Java word boundary recognizes letters outside ASCII, even
    // though the default \w class does not. Combining marks need a base.
    category(c) == 6
        && input[..at]
            .iter()
            .rev()
            .find(|&&v| category(v) != 6)
            .is_some_and(|&v| is_base(v))
}
fn anchor<const UTF16: bool>(
    b: Boundary,
    f: u8,
    s: &[u32],
    at: usize,
    previous_end: usize,
) -> bool {
    let d = f & D != 0;
    let crlf = !d && at > 0 && s.get(at) == Some(&10) && s[at - 1] == 13;
    match b {
        Boundary::PreviousEnd => at == previous_end,
        Boundary::BeginInput => at == 0,
        Boundary::EndInput => at == s.len(),
        Boundary::Start => {
            if f & M == 0 {
                at == 0
            } else {
                at < s.len() && (at == 0 || line(s[at - 1], d) && !crlf)
            }
        }
        Boundary::End | Boundary::FinalTerminator => {
            if at == s.len() {
                return true;
            }
            if crlf || !line(s[at], d) {
                return false;
            }
            matches!(b, Boundary::End) && f & M != 0
                || at + 1 == s.len()
                || !d && at + 2 == s.len() && s[at] == 13 && s[at + 1] == 10
        }
        Boundary::Word(positive) => {
            let before = at > 0
                && !(UTF16 && s[at - 1] > 0xffff)
                && boundary_word(s, retreat::<UTF16>(s, at), f & UCLASS != 0);
            positive == (before != boundary_word(s, at, f & UCLASS != 0))
        }
        Boundary::Grapheme => unreachable!("handled in the VM"),
    }
}

enum Choice {
    Cut(usize),
    Resume {
        pc: usize,
        pos: usize,
        last: usize,
        advances: bool,
        mark: usize,
    },
}
impl Choice {
    fn single(pc: usize, pos: usize, mark: usize) -> Self {
        Self::Resume {
            pc,
            pos,
            last: pos,
            advances: false,
            mark,
        }
    }
}
// An assertion has its own backtracking boundary. A lookbehind may retry
// several starting positions, but all of them must end at the same origin.
struct Assertion {
    cut: usize,
    mark: usize,
    entry: usize,
    next: usize,
    positive: bool,
    origin: usize,
    candidate: usize,
    earliest: Option<usize>,
    code_points: bool,
}

struct Matcher<'a> {
    pattern: &'a Pattern,
    input: &'a [u32],
    slots: Vec<usize>,
    undo: Vec<(usize, usize)>,
    last: usize,
    error: Option<JavaException>,
}
impl Matcher<'_> {
    fn set(&mut self, slot: usize, value: usize) {
        if self.slots[slot] != value {
            self.undo.push((slot, self.slots[slot]));
            self.slots[slot] = value;
        }
    }
    fn restore(&mut self, mark: usize) {
        while self.undo.len() > mark {
            let (i, v) = self.undo.pop().unwrap();
            self.slots[i] = v;
        }
    }
    fn run<const UTF16: bool>(
        &mut self,
        start: usize,
        require_end: bool,
        previous_end: usize,
    ) -> bool {
        let mut pc = self.pattern.entry;
        let mut pos = start;
        let mut assertions = Vec::<Assertion>::new();
        let input = self.input;
        let mut choices = Vec::new();
        let mut seen = HashSet::new();
        let mut runs = HashMap::<usize, (usize, usize)>::new();
        let mut steps = 0usize;
        'step: loop {
            let mark = self.undo.len();
            let instruction = &self.pattern.code[pc];
            steps += 1;
            // In the absence of backreferences and stateful bounds, the first
            // path to a choice has priority. A repeated state can never turn a
            // failure into success. Delay the cache for the common short reads.
            // When a nullable parent has not advanced, its next exit can
            // change both control flow and captures. In particular (a*)*
            // must record a final empty group after consuming nonempty input.
            let memoize = steps > 512
                && self.pattern.regular
                && self
                    .pattern
                    .nullable_parent
                    .get(pc)
                    .is_none_or(|&slot| slot == NONE || self.slots[slot] != pos);
            let repeated = memoize
                && match *instruction {
                    Op::Run { .. } | Op::Branch(..) => !seen.insert((pc, pos)),
                    // A stalled loop exits unconditionally. Do not use that exit
                    // to prune a later visit where the body is still an option.
                    Op::Loop { slot, min, .. }
                        if self.slots[slot] >= min && self.slots[slot + 1] != pos =>
                    {
                        !seen.insert((pc, pos))
                    }
                    _ => false,
                };
            if !repeated {
                match *instruction {
                    Op::Accept => {
                        if let Some(a) = assertions.last() {
                            if a.earliest.is_none() || pos == a.origin {
                                // LookBehindEndNode only compares the position
                                // against lookbehindTo, unlike a lookahead end.
                                if a.earliest.is_none() {
                                    self.last = pos;
                                }
                                pos = a.origin;
                                self.undo.truncate(a.mark);
                                choices.truncate(a.cut);
                                pc = a.next;
                                if assertions.pop().unwrap().positive {
                                    continue;
                                }
                            }
                        } else if !require_end || pos == input.len() {
                            self.last = pos;
                            return true;
                        }
                    }
                    Op::Char(ref class, f, next) => {
                        if pos < input.len() && class.test(input[pos], f) {
                            pos = advance::<UTF16>(input, pos);
                            pc = next;
                            continue;
                        }
                    }
                    Op::Run {
                        ref class,
                        flags,
                        min,
                        max,
                        mode,
                        next,
                    } => {
                        let mut low = pos.saturating_add(min);
                        let mut limit = Some(if UTF16 {
                            input.len()
                        } else {
                            input.len().min(pos.saturating_add(max))
                        });
                        // For an unbounded run, any suffix starting in a range
                        // already visited can only offer a subset of its endpoints.
                        // Keep one interval per instruction to avoid quadratic
                        // rescanning on a failed nested repeat such as (a+)+b.
                        // A reluctant run may have untried longer endpoints.
                        // A zero-width run can close and reopen the same group.
                        let cache = memoize && max == INF && min > 0 && mode == Mode::Greedy;
                        let mut covered = None;
                        if cache
                            && let Some(&(first, last)) = runs.get(&pc)
                            && low <= last
                        {
                            covered = Some(last);
                            limit = first.checked_sub(1);
                        }
                        if let Some(limit) = limit
                            && low <= limit
                        {
                            let mut end = pos;
                            let mut consumed = 0;
                            while end < limit
                                && (!UTF16 || consumed < max)
                                && class.test(input[end], flags)
                            {
                                end = advance::<UTF16>(input, end);
                                if UTF16 {
                                    consumed += 1;
                                    if consumed == min {
                                        low = end;
                                    }
                                }
                            }
                            if low <= end && (!UTF16 || consumed >= min) {
                                if cache {
                                    let last = if end == limit {
                                        covered.unwrap_or(end)
                                    } else {
                                        end
                                    };
                                    runs.insert(pc, (low, last));
                                }
                                let at = pos;
                                pos = if mode == Mode::Reluctant { low } else { end };
                                if pos > at && !(mode == Mode::Greedy && max == INF && min <= 1) {
                                    self.last = pos
                                }
                                if low < end && mode != Mode::Possessive {
                                    let (candidate, last) = if mode == Mode::Reluctant {
                                        (advance::<UTF16>(input, low), end)
                                    } else {
                                        (retreat::<UTF16>(input, end).max(low), low)
                                    };
                                    choices.push(Choice::Resume {
                                        pc: next,
                                        pos: candidate,
                                        advances: mode == Mode::Reluctant,
                                        last,
                                        mark,
                                    });
                                }
                                pc = next;
                                continue;
                            }
                        }
                    }
                    Op::LineBreak(next) => {
                        if pos < input.len()
                            && matches!(input[pos], 10..=13 | 0x85 | 0x2028 | 0x2029)
                        {
                            if input[pos] == 13 && input.get(pos + 1) == Some(&10) {
                                choices.push(Choice::single(next, pos + 1, mark));
                                pos += 1;
                            }
                            pos += 1;
                            pc = next;
                            continue;
                        }
                    }
                    Op::Cluster(next) => {
                        if pos < input.len() {
                            pos = next_grapheme::<UTF16>(input, pos);
                            pc = next;
                            continue;
                        }
                    }
                    Op::Anchor(Boundary::Grapheme, _, next) => {
                        // Java tests the boundary after the last independently
                        // completed submatch, not always after position zero.
                        if pos == 0 || pos == input.len() {
                            pc = next;
                            continue;
                        }
                        // There is no grapheme boundary within a pair.
                        if !UTF16 || input[pos - 1] <= 0xffff {
                            if self.last >= input.len() {
                                let len: usize = if UTF16 {
                                    input.len()
                                } else {
                                    input.iter().map(|&c| if c > 0xffff { 2 } else { 1 }).sum()
                                };
                                self.error = Some(JavaException::new(
                                    "java.lang.StringIndexOutOfBoundsException",
                                    format!("String index out of range: {len}"),
                                ));
                                return false;
                            }
                            if next_grapheme::<UTF16>(input, self.last) <= pos {
                                pc = next;
                                continue;
                            }
                        }
                    }
                    Op::Anchor(b, f, next) => {
                        if anchor::<UTF16>(b, f, input, pos, previous_end) {
                            pc = next;
                            continue;
                        }
                    }
                    Op::Backref(n, f, next) => {
                        if n < self.pattern.groups {
                            let a = self.slots[n * 3];
                            let b = self.slots[n * 3 + 1];
                            if a != NONE && b - a <= input.len() - pos {
                                let same = if UTF16 && f & I != 0 {
                                    match ci_backref(input, pos, a, b, f) {
                                        Ok(same) => same,
                                        Err(e) => {
                                            self.error = Some(e);
                                            return false;
                                        }
                                    }
                                } else {
                                    input[a..b]
                                        .iter()
                                        .zip(&input[pos..])
                                        .all(|(&x, &y)| equal(x, y, f))
                                };
                                if same {
                                    pos += b - a;
                                    pc = next;
                                    continue;
                                }
                            }
                        }
                    }
                    Op::Branch(first, other) => {
                        choices.push(Choice::single(other, pos, mark));
                        pc = first;
                        continue;
                    }
                    Op::Open(n, next) => {
                        self.set(3 * n + 2, pos);
                        pc = next;
                        continue;
                    }
                    Op::Close(n, next) => {
                        // Save both endpoints as a pair. An inner atomic operation
                        // can commit a newer value of just one of them.
                        self.undo.push((3 * n, self.slots[3 * n]));
                        self.undo.push((3 * n + 1, self.slots[3 * n + 1]));
                        self.slots[3 * n] = self.slots[3 * n + 2];
                        self.slots[3 * n + 1] = pos;
                        pc = next;
                        continue;
                    }
                    Op::Cut(next) => {
                        choices.push(Choice::Cut(mark));
                        pc = next;
                        continue;
                    }
                    Op::Commit(next) => {
                        while let Some(choice) = choices.pop() {
                            if let Choice::Cut(first) = choice {
                                // Java keeps captures from the successful submatch,
                                // even if an outer alternative is tried later.
                                self.undo.truncate(first);
                                break;
                            }
                        }
                        self.last = pos;
                        pc = next;
                        continue;
                    }
                    Op::Init(slot, next) => {
                        self.set(slot, 0);
                        self.set(slot + 1, NONE);
                        pc = next;
                        continue;
                    }
                    Op::Loop {
                        slot,
                        min,
                        max,
                        mode,
                        body,
                        next,
                    } => {
                        let count = self.slots[slot];
                        if count >= max || pos == self.slots[slot + 1] {
                            pc = next;
                            continue;
                        }
                        self.set(slot, count + 1);
                        self.set(slot + 1, pos);
                        if count < min {
                            pc = body;
                        } else if mode == Mode::Reluctant {
                            choices.push(Choice::single(body, pos, self.undo.len()));
                            pc = next;
                        } else {
                            choices.push(Choice::single(next, pos, mark));
                            pc = body;
                        }
                        continue;
                    }
                    Op::Look {
                        entry,
                        next,
                        behind,
                        positive,
                    } => {
                        if behind.is_some_and(|b| pos < b.min || b.min > b.max) {
                            if !positive {
                                pc = next;
                                continue;
                            }
                        } else {
                            let code_points = UTF16 && behind.is_some_and(|b| b.code_points);
                            let back = |n| {
                                if code_points {
                                    retreat_by(input, pos, n)
                                } else {
                                    pos.saturating_sub(n)
                                }
                            };
                            let candidate = behind.map_or(pos, |b| back(b.min));
                            let earliest = behind.map(|b| back(b.max));
                            assertions.push(Assertion {
                                cut: choices.len(),
                                mark,
                                entry,
                                next,
                                positive,
                                origin: pos,
                                candidate,
                                earliest,
                                code_points,
                            });
                            pos = candidate;
                            pc = entry;
                            continue;
                        }
                    }
                }
            }
            loop {
                if let Some(a) = assertions.last_mut()
                    && choices.len() == a.cut
                {
                    self.restore(a.mark);
                    if a.earliest.is_some_and(|min| a.candidate > min) {
                        a.candidate = if UTF16 && a.code_points {
                            retreat::<true>(input, a.candidate)
                        } else {
                            a.candidate - 1
                        };
                        pos = a.candidate;
                        pc = a.entry;
                        continue 'step;
                    }
                    pos = a.origin;
                    pc = a.next;
                    if !assertions.pop().unwrap().positive {
                        continue 'step;
                    }
                    continue;
                }
                match choices.pop() {
                    Some(Choice::Cut(_)) => continue,
                    Some(Choice::Resume {
                        pc: retry,
                        pos: at,
                        advances,
                        last,
                        mark,
                    }) => {
                        self.restore(mark);
                        if at != last {
                            let following = if at < last {
                                advance::<UTF16>(input, at)
                            } else {
                                retreat::<UTF16>(input, at).max(last)
                            };
                            choices.push(Choice::Resume {
                                pc: retry,
                                pos: following,
                                advances,
                                last,
                                mark,
                            });
                        }
                        pc = retry;
                        pos = at;
                        if advances {
                            self.last = pos
                        }
                        break;
                    }
                    None => return false,
                }
            }
        }
    }
}

// Java 17 extended grapheme clusters. CLUSTERS records CR, LF, ZWJ,
// extending characters, prepends, controls, and extended pictographs.
fn hangul(c: u32) -> u8 {
    match c {
        0x1100..=0x115f | 0xa960..=0xa97c => 1,
        0x1160..=0x11a7 | 0xd7b0..=0xd7c6 => 2,
        0x11a8..=0x11ff | 0xd7cb..=0xd7fb => 3,
        0xac00..=0xd7a3 if (c - 0xac00).is_multiple_of(28) => 4,
        0xac00..=0xd7a3 => 5,
        _ => 0,
    }
}
fn next_grapheme<const UTF16: bool>(s: &[u32], start: usize) -> usize {
    let mut end = advance::<UTF16>(s, start);
    let mut previous = lookup(data::CLUSTERS, s[start]);
    let mut ep = previous == 7;
    let regional = |c| matches!(c, 0x1f1e6..=0x1f1ff);
    let mut indicators = usize::from(regional(s[start]));
    while end < s.len() {
        let ch = s[end];
        let kind = lookup(data::CLUSTERS, ch);
        if previous == 1 && kind == 2 {
            return end + 1;
        }
        if matches!(previous, 1 | 2 | 6) || matches!(kind, 1 | 2 | 6) {
            break;
        }
        let syllable = (hangul(s[retreat::<UTF16>(s, end)]), hangul(ch));
        if !(matches!(syllable, (1, 1 | 2 | 4 | 5) | (2 | 4, 2 | 3) | (3 | 5, 3))
            || matches!(kind, 3 | 4)
            || previous == 5
            || ep && previous == 3 && kind == 7
            || indicators % 2 == 1 && regional(ch))
        {
            break;
        }
        if kind == 7 {
            ep = true
        } else if !matches!(kind, 3 | 4) {
            ep = false
        }
        indicators = if regional(ch) { indicators + 1 } else { 0 };
        previous = kind;
        end = advance::<UTF16>(s, end);
    }
    end
}
fn named_character(name: &str) -> Option<u32> {
    let target = name.trim_matches(|c| c <= ' ').to_ascii_uppercase();
    // Character.getName uses the Unicode block name plus a hexadecimal code
    // point for assigned characters that have no explicit name.
    let algorithmic = target.rsplit_once(' ').and_then(|(prefix, hex)| {
        let cp = u32::from_str_radix(hex, 16).ok()?;
        if cp > 0x10ffff || category(cp) == 0 || hex != format!("{cp:X}") {
            return None;
        }
        let id = lookup(data::BLOCKS, cp);
        data::BLOCK_NAMES
            .iter()
            .any(|&(key, v)| v == id && key.replace('_', " ") == prefix)
            .then_some(cp)
    });
    let mut value = String::new();
    for &(base, run) in data::NAMES {
        value.clear();
        for (i, entry) in run.split('|').enumerate() {
            // One printable byte stores the common prefix length. Names are ASCII.
            value.truncate((entry.as_bytes()[0] - b'!') as usize);
            value.push_str(&entry[1..]);
            let cp = base + i as u32;
            if value == target {
                return Some(cp);
            }
            if algorithmic == Some(cp) {
                return None;
            }
        }
    }
    algorithmic
}

#[cfg(test)]
mod tests {
    #[test]
    fn replacement_groups_and_empty_captures() {
        let re = super::Pattern::compile("(?<prefix>a)(b)?").unwrap();
        assert_eq!(re.replace_all("ab a", "$0:$2:$1").unwrap(), "ab:b:a a::a");
        assert_eq!(re.replace_all("ab", r"\$1${prefix}").unwrap(), "$1a");
        assert_eq!(re.replace_all("x", "$").unwrap(), "x");
        assert_eq!(
            re.replace_all("a", "$3").unwrap_err().class,
            "java.lang.IndexOutOfBoundsException"
        );
    }

    #[test]
    fn literal_replacements_respect_match_positions() {
        let replace = |expr: &str, name: &str| {
            super::Pattern::compile(expr)
                .unwrap()
                .replace_all_literal(name, ".bai")
                .unwrap()
        };
        assert_eq!(replace(".bam$", "q.bam"), "q.bai");
        assert_eq!(replace(".*$", "a.gz"), ".bai.bai");
        assert_eq!(replace("$", "abc"), "abc.bai");
        assert_eq!(replace("a|z$", "az"), ".bai.bai");
        assert_eq!(replace(r"\Gx", "xx-x"), ".bai.bai-x");
    }

    use super::Pattern;

    fn matches(pattern: &str, s: &str) -> bool {
        Pattern::compile(pattern)
            .unwrap()
            .matches(s)
            .unwrap()
            .is_some()
    }

    #[test]
    fn aliases_preserve_hyphens_and_identifier_spelling() {
        for block in [
            "Latin-1 Supplement",
            "LATIN_1_SUPPLEMENT",
            "latin-1supplement",
        ] {
            assert!(matches(&format!(r"\p{{In{block}}}"), "é"));
        }
        for block in ["Latin-1_Supplement", "Greek_and_Coptic", "Latin1Supplement"] {
            assert_eq!(
                Pattern::compile(&format!(r"\p{{In{block}}}"))
                    .unwrap_err()
                    .class,
                "java.util.regex.PatternSyntaxException"
            );
        }
        assert!(matches(r"\p{InGreek and Coptic}", "λ"));
        assert!(matches(
            r"\p{InCJK Unified Ideographs Extension A}",
            "\u{3400}"
        ));
    }

    #[test]
    fn character_properties_keep_their_own_domains() {
        for name in ["ASCII", "IsASCII", "L1"] {
            assert!(!matches(&format!(r"(?iu)\p{{{name}}}"), "İ"));
        }
        assert!(matches(r"\p{Cf}", "\u{ad}"));
        assert!(matches(r"\p{C}", "\u{200d}"));
        assert!(matches(r"(?U)\d+", "١３"));
        assert!(!matches(r"(?U)\p{gc=Digit}", "١"));
        assert!(matches(r"\p{IsjavaLetter}", "京"));
        assert!(matches(r"[\d&&[^0]]+", "123"));
        assert!(!matches(r"[\d&&[^0]]+", "103"));
    }

    #[test]
    fn captures_include_group_zero_and_preserve_unmatched_groups() {
        let re = Pattern::compile(r"(?:(?<tile>\d+):)?(\d+):(\d+)(?:/\2)?").unwrap();
        let captures = re.matches("23:47/23").unwrap().unwrap();
        assert_eq!(captures[0].as_ref().unwrap().to_string_lossy(), "23:47/23");
        assert!(captures[1].is_none());
        assert_eq!(captures[2].as_ref().unwrap().to_string_lossy(), "23");
        assert_eq!(captures[3].as_ref().unwrap().to_string_lossy(), "47");
        assert!(re.matches("23:47/47").unwrap().is_none());
        assert!(re.matches("bad23:47").unwrap().is_none());
    }

    #[test]
    fn backtracking_and_lookaround() {
        assert!(matches(r"(?=(\w+):)\1:(?<=:)([0-9]+)", "lane:789"));
        assert!(matches(r"(?:ab|a)b", "ab"));
        assert!(!matches(r"(?>ab|a)b", "ab"));
        assert!(matches(r"\d+\d", "123"));
        assert!(!matches(r"\d++\d", "123"));
        assert!(matches(r"\X", "a\u{301}"));
        assert!(matches(r"\N{GREEK SMALL LETTER LAMDA}", "λ"));
    }

    #[test]
    fn repeated_empty_capture_survives_backtracking_cache() {
        let prefix = "x".repeat(520);
        let regex = Pattern::compile(&(prefix.clone() + "(?:(a*){1,}.*)")).unwrap();
        let groups = regex.matches(&(prefix + "a")).unwrap().unwrap();
        assert!(groups[1].as_ref().unwrap().isEmpty());
    }
}
