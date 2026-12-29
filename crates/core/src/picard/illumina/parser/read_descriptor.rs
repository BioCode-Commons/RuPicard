//! Port of `picard/illumina/parser/ReadDescriptor.java` (owner: T33A).

use super::read_type::ReadType;
use crate::helpers::exceptions::null;
use rupicard_jdk::java::lang::throwable::JResult;
use std::any::Any;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReadDescriptor {
    pub length: i32,
    pub read_type: Option<ReadType>,
}

impl ReadDescriptor {
    pub fn new(length: i32, read_type: Option<ReadType>) -> Self {
        Self { length, read_type }
    }

    pub fn to_string_java(&self) -> JResult<String> {
        let ty = self.read_type.ok_or_else(|| null(
           "Cannot invoke \"picard.illumina.parser.ReadType.name()\" because \"this.type\" is null",
        ))?;
        Ok(format!("{}{}", self.length, ty.name()))
    }

    /// Picard calls getClass on the argument, so equals(null) throws.
    pub fn equals(&self, other: Option<&dyn Any>) -> JResult<bool> {
        let other = other
            .ok_or_else(|| null("Cannot invoke \"Object.getClass()\" because \"other\" is null"))?;
        Ok(other.downcast_ref::<Self>() == Some(self))
    }

    pub fn hash_code(&self) -> JResult<i32> {
        let ty = self.read_type.ok_or_else(|| null(
           "Cannot invoke \"picard.illumina.parser.ReadType.ordinal()\" because \"this.type\" is null",
        ))?;
        Ok((31 * ty.ordinal()).wrapping_add(379_i32.wrapping_mul(self.length)))
    }
}
