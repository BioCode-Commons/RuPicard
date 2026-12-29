//! Port of `picard/analysis/artifacts/Transition.java` (owner: T13).

use crate::helpers::exceptions;
use ruhtsjdk::htsjdk::samtools::util::SequenceUtil;
use rupicard_jdk::java::lang::{j_str::JStr, throwable::JResult};
use std::{fmt, sync::RwLock};

#[repr(u8)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub enum Transition {
    AtoA,
    AtoC,
    AtoG,
    AtoT,
    CtoA,
    CtoC,
    CtoG,
    CtoT,
    GtoA,
    GtoC,
    GtoG,
    GtoT,
    TtoA,
    TtoC,
    TtoG,
    TtoT,
}

/// Java's public field `base` is not final. Picard assigns it in the constructor only, so here it
/// is a function of the constant.
#[repr(u8)]
#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub enum Base {
    A,
    C,
    G,
    T,
}

const BASES: [char; 4] = ['A', 'C', 'G', 'T'];

fn lookup<T: Copy>(
    class: &str,
    values: &[T],
    name: fn(T) -> &'static str,
    key: Option<&str>,
) -> JResult<T> {
    let key =
        key.ok_or_else(|| exceptions::error("java.lang.NullPointerException", "Name is null"))?;
    values
        .iter()
        .copied()
        .find(|&v| name(v) == key)
        .ok_or_else(|| {
            exceptions::error(
                "java.lang.IllegalArgumentException",
                format!("No enum constant picard.analysis.artifacts.{class}.{key}"),
            )
        })
}

#[allow(non_snake_case)]
impl Base {
    const fn new(base: char) -> Self {
        match base {
            'A' => Self::A,
            'C' => Self::C,
            'G' => Self::G,
            'T' => Self::T,
            _ => unreachable!(),
        }
    }

    const ALL: [Self; 4] = [
        Self::new('A'),
        Self::new('C'),
        Self::new('G'),
        Self::new('T'),
    ];

    pub const fn values() -> &'static [Self] {
        &Self::ALL
    }

    pub const fn name(self) -> &'static str {
        ["A", "C", "G", "T"][self as usize]
    }
    pub const fn ordinal(self) -> i32 {
        self as i32
    }

    pub const fn base(self) -> i8 {
        b"ACGT"[self as usize] as i8
    }

    pub fn valueOf(name: &str) -> JResult<Self> {
        Self::value_of_nullable(Some(name))
    }
    pub fn value_of_nullable(name: Option<&str>) -> JResult<Self> {
        lookup("Transition.Base", Self::values(), Self::name, name)
    }
    pub fn toString(self) -> String {
        self.name().into()
    }
}

impl fmt::Display for Base {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

static ALT_VALUES: RwLock<[Option<Transition>; 12]> = RwLock::new({
    use Transition::*;
    [
        Some(AtoC),
        Some(AtoG),
        Some(AtoT),
        Some(CtoA),
        Some(CtoG),
        Some(CtoT),
        Some(GtoA),
        Some(GtoC),
        Some(GtoT),
        Some(TtoA),
        Some(TtoC),
        Some(TtoG),
    ]
});

/// `baseIndexMap`. Java fills the array when the class is initialized, and nothing changes it.
static BASE_INDEX_MAP: [i32; 256] = {
    let mut map = [-1; 256];
    let mut i = 0;
    while i < Base::ALL.len() {
        map[Base::ALL[i].base() as usize] = Base::ALL[i].ordinal();
        i += 1;
    }
    map
};

fn find(reference: usize, call: usize) -> Option<Transition> {
    let base = |unit: usize| {
        let index = usize::try_from(*BASE_INDEX_MAP.get(unit)?).ok()?;
        BASES.get(index).copied()
    };
    Some(Transition::new(base(reference)?, base(call)?))
}

#[allow(non_snake_case)]
impl Transition {
    const ALL: [Self; 16] = [
        Self::AtoA,
        Self::AtoC,
        Self::AtoG,
        Self::AtoT,
        Self::CtoA,
        Self::CtoC,
        Self::CtoG,
        Self::CtoT,
        Self::GtoA,
        Self::GtoC,
        Self::GtoG,
        Self::GtoT,
        Self::TtoA,
        Self::TtoC,
        Self::TtoG,
        Self::TtoT,
    ];

    // The position of a value gives its two bases, 4 * ref + call.
    const fn new(reference: char, call: char) -> Self {
        Self::ALL[4 * Base::new(reference) as usize + Base::new(call) as usize]
    }

    pub fn values() -> JResult<&'static [Self]> {
        Ok(&Self::ALL)
    }
    pub const fn ordinal(self) -> i32 {
        self as i32
    }
    pub const fn name(self) -> &'static str {
        [
            "AtoA", "AtoC", "AtoG", "AtoT", "CtoA", "CtoC", "CtoG", "CtoT", "GtoA", "GtoC", "GtoG",
            "GtoT", "TtoA", "TtoC", "TtoG", "TtoT",
        ][self as usize]
    }

    pub fn valueOf(name: &str) -> JResult<Self> {
        Self::value_of_nullable(Some(name))
    }
    pub fn value_of_nullable(name: Option<&str>) -> JResult<Self> {
        lookup("Transition", Self::values()?, Self::name, name)
    }

    #[inline]
    pub const fn baseIndexMap() -> &'static [i32; 256] {
        &BASE_INDEX_MAP
    }

    pub fn transitionOf(reference: char, call: char) -> JResult<Self> {
        find(reference as usize, call as usize).ok_or_else(|| {
            let message = format!(
                "Base params should be one of {{A, C, T, G}} but ref={reference} and call={call}"
            );
            exceptions::error("java.lang.IllegalArgumentException", message)
        })
    }

    /// Java char overload retaining isolated surrogate units in diagnostics.
    pub fn transition_of_units(reference: u16, call: u16) -> JResult<Self> {
        find(usize::from(reference), usize::from(call)).ok_or_else(|| {
            let mut message = JStr::from("Base params should be one of {A, C, T, G} but ref=");
            message.push_unit(reference);
            message.push_str(" and call=");
            message.push_unit(call);
            exceptions::illegal_argument(message)
        })
    }

    // Java exposes the actual nullable array, so mutations are visible to
    // subsequent calls. They never change values() or either index map.
    pub fn altValues() -> JResult<&'static RwLock<[Option<Self>; 12]>> {
        Ok(&ALT_VALUES)
    }

    pub fn complement(self) -> JResult<Self> {
        Self::transitionOf(
            char::from(SequenceUtil::complement(self.r#ref() as u8)),
            char::from(SequenceUtil::complement(self.call() as u8)),
        )
    }

    pub const fn r#ref(self) -> char {
        BASES[self as usize / 4]
    }
    pub const fn call(self) -> char {
        BASES[self as usize % 4]
    }
    pub fn toString(self) -> String {
        self.to_string()
    }
}

impl fmt::Display for Transition {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}>{}", self.r#ref(), self.call())
    }
}

#[cfg(test)]
mod tests {
    use super::{Base, Transition};

    #[test]
    fn all_base_pairs_round_trip_in_declaration_order() {
        let alphabet = ['A', 'C', 'G', 'T'];
        let transitions = Transition::values().unwrap();
        assert_eq!(transitions.len(), 16);
        for (ordinal, &value) in transitions.iter().enumerate() {
            assert_eq!(value.ordinal(), ordinal as i32);
            let (r, c) = (alphabet[ordinal / 4], alphabet[ordinal % 4]);
            assert_eq!((value.r#ref(), value.call()), (r, c));
            assert_eq!(Transition::transitionOf(r, c).unwrap(), value);
            assert_eq!(Transition::valueOf(value.name()).unwrap(), value);
            assert_eq!(value.toString(), format!("{r}>{c}"));
            assert_eq!(value.complement().unwrap(), transitions[15 - ordinal]);
        }
    }

    #[test]
    fn index_map_and_alternates_have_java_layout() {
        let map = Transition::baseIndexMap();
        for (byte, &index) in map.iter().enumerate() {
            let expected = b"ACGT".iter().position(|&b| byte == usize::from(b));
            assert_eq!(index, expected.map_or(-1, |i| i as i32));
        }
        let a = Transition::altValues().unwrap();
        assert!(std::ptr::eq(a, Transition::altValues().unwrap()));
        let expected: Vec<_> = Transition::values()
            .unwrap()
            .iter()
            .copied()
            .filter(|t| t.r#ref() != t.call())
            .map(Some)
            .collect();
        assert_eq!(a.read().unwrap().as_slice(), expected);
    }

    #[test]
    fn invalid_names_and_utf16_parameters_are_not_normalized() {
        assert_eq!(
            Base::value_of_nullable(None).unwrap_err().class,
            "java.lang.NullPointerException"
        );
        assert_eq!(
            Transition::transitionOf('a', 'N').unwrap_err().to_string(),
            "java.lang.IllegalArgumentException: Base params should be one of {A, C, T, G} but ref=a and call=N"
        );
        let msg = Transition::transition_of_units(0xd800, 0xdfff)
            .unwrap_err()
            .message
            .unwrap();
        assert!(msg.as_units().contains(&0xd800));
        assert_eq!(msg.as_units().last(), Some(&0xdfff));
    }
}
