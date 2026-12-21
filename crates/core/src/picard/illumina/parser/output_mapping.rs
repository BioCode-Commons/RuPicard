//! Port of `picard/illumina/parser/OutputMapping.java` (owner: T33A).
// Copyright (c) 2012 The Broad Institute. See licenses/picard-LICENSE.txt.

use super::read_structure::{ReadStructure, SharedInts, SharedRanges, Substructure};
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::any::Any;

#[derive(Debug)]
pub struct OutputMapping {
    cycle_to_output_index: Vec<Option<TwoDIndex>>,
    output_substructure: Substructure,
    output_read_structure: ReadStructure,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TwoDIndex {
    pub major_index: i32,
    pub minor_index: i32,
}

impl TwoDIndex {
    pub fn new(major_index: i32, minor_index: i32) -> Self {
        Self {
            major_index,
            minor_index,
        }
    }

    pub fn to_string_java(&self) -> String {
        format!(
            "TwoDIndex(majorIndex == {}, minorIndex == {})",
            self.major_index, self.minor_index
        )
    }

    pub fn equals(&self, that_obj: Option<&dyn Any>) -> bool {
        that_obj.and_then(|value| value.downcast_ref::<Self>()) == Some(self)
    }
}

fn exception(class: &'static str, message: impl Into<String>) -> JavaException {
    let message: String = message.into();
    JavaException {
        class,
        message: Some(message.into()),
    }
}

fn out_of_bounds(index: i32, length: usize) -> JavaException {
    exception(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}

impl OutputMapping {
    pub fn new(read_structure: Option<&ReadStructure>) -> JResult<Self> {
        let read_structure = read_structure.ok_or_else(|| {
            exception(
                "java.lang.NullPointerException",
                r#"Cannot read field "nonSkips" because "readStructure" is null"#,
            )
        })?;
        // The substructure retains the original array handles. Both the lookup
        // table and the structure without skips are snapshots taken in this order.
        let output_substructure = read_structure.non_skips.clone();
        let cycle_to_output_index = Self::make_cycle_to_output_index_array(read_structure)?;
        let output_read_structure = output_substructure.to_read_structure()?;
        Ok(Self {
            cycle_to_output_index,
            output_substructure,
            output_read_structure,
        })
    }

    pub fn num_output_reads(&self) -> i32 {
        self.output_substructure.length()
    }

    pub fn get_output_cycles(&self) -> JResult<Vec<i32>> {
        self.output_substructure.get_cycles()
    }

    pub fn get_output_read_lengths(&self) -> SharedInts {
        self.output_substructure.get_descriptor_lengths()
    }

    pub fn get_total_output_cycles(&self) -> i32 {
        self.output_substructure.get_total_cycles()
    }

    pub fn get_cycle_index_ranges(&self) -> SharedRanges {
        self.output_substructure.get_cycle_index_ranges()
    }

    pub fn get_output_descriptors(&self) -> &Substructure {
        &self.output_substructure
    }

    pub fn get_output_read_structure(&self) -> &ReadStructure {
        &self.output_read_structure
    }

    /// Cycle zero and skipped cycles are valid array positions with null entries.
    pub fn get_output_index_for_cycle(&self, cycle: i32) -> JResult<Option<&TwoDIndex>> {
        usize::try_from(cycle)
            .ok()
            .and_then(|i| self.cycle_to_output_index.get(i))
            .map(Option::as_ref)
            .ok_or_else(|| out_of_bounds(cycle, self.cycle_to_output_index.len()))
    }

    fn make_cycle_to_output_index_array(
        read_structure: &ReadStructure,
    ) -> JResult<Vec<Option<TwoDIndex>>> {
        let total_cycles = read_structure.total_cycles;
        let size = total_cycles.wrapping_add(1);
        let len = usize::try_from(size)
            .map_err(|_| exception("java.lang.NegativeArraySizeException", size.to_string()))?;
        if size >= i32::MAX - 1 {
            return Err(exception(
                "java.lang.OutOfMemoryError",
                "Requested array size exceeds VM limit",
            ));
        }
        let mut table = Vec::new();
        table
            .try_reserve_exact(len)
            .map_err(|_| exception("java.lang.OutOfMemoryError", "Java heap space"))?;
        table.resize(len, None);

        let cycles = read_structure.non_skips.get_cycles()?;
        let lengths = read_structure.non_skips.get_descriptor_lengths();
        let lengths = lengths.borrow();
        let mut output_cycle_index = 0;
        let mut major = 0;
        let mut minor = 0_i32;
        for (cycle, entry) in table.iter_mut().enumerate().skip(1) {
            if output_cycle_index == cycles.len() {
                break;
            }
            if cycles[output_cycle_index] == cycle as i32 {
                let length = lengths
                    .get(major)
                    .ok_or_else(|| out_of_bounds(major as i32, lengths.len()))?;
                // Picard advances by exactly one descriptor, even if a caller
                // has since modified several entries of the shared lengths array.
                if minor >= *length {
                    minor = 0;
                    major += 1;
                }
                *entry = Some(TwoDIndex::new(major as i32, minor));
                minor = minor.wrapping_add(1);
                output_cycle_index += 1;
            }
        }

        if output_cycle_index != cycles.len() {
            let values = cycles
                .iter()
                .map(i32::to_string)
                .collect::<Vec<_>>()
                .join(", ");
            return Err(exception(
                "picard.PicardException",
                format!(
                    "Error in read structure outputCycles ({values}) and total cycles ({total_cycles}) OutputCycleIndex({output_cycle_index})"
                ),
            ));
        }
        Ok(table)
    }
}
