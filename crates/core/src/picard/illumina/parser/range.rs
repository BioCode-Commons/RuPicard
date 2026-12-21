//! Port of `picard/illumina/parser/Range.java` (owner: T33A).

use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::any::Any;

/// Inclusive range. Picard accepts negative positions and uses signed int arithmetic.
#[derive(Clone, Copy, Debug)]
pub struct Range {
    pub start: i32,
    pub end: i32,
    pub length: i32,
}

impl Range {
    pub fn new(start: i32, end: i32) -> JResult<Self> {
        if end < start {
            return Err(JavaException {
                class: "picard.PicardException",
                message: Some(format!("Nonsensical Range({start}, {end})").into()),
            });
        }
        Ok(Self {
            start,
            end,
            length: end.wrapping_sub(start).wrapping_add(1),
        })
    }

    pub fn equals(&self, object: Option<&dyn Any>) -> bool {
        object
            .and_then(|v| v.downcast_ref::<Self>())
            .is_some_and(|that| self.start == that.start && self.end == that.end)
    }

    /// The original casts Math.pow to int, including saturation on overflow.
    pub fn hash_code(&self) -> i32 {
        f64::from(self.start).powf(f64::from(self.end)) as i32
    }

    pub fn to_string_java(&self) -> String {
        format!("Range({}, {}, {})", self.start, self.end, self.length)
    }
}
