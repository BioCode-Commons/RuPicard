//! Port of `picard/illumina/parser/ReadStructure.java` (owner: T33A).

use super::{range::Range, read_descriptor::ReadDescriptor, read_type::ReadType};
use ruhtsjdk::htsjdk::samtools::util::CoordMath;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::any::Any;
use std::cell::{Ref, RefCell};
use std::rc::Rc;

pub type SharedDescriptors = Rc<RefCell<Vec<Option<ReadDescriptor>>>>;
pub type SharedInts = Rc<RefCell<Vec<i32>>>;
pub type SharedRanges = Rc<RefCell<Vec<Option<Range>>>>;

/// Java exposes an unmodifiable view of the caller's descriptor list.
/// The cycle counts and range arrays are computed once at construction.
#[derive(Clone, Debug)]
pub struct ReadStructure {
    descriptors: SharedDescriptors,
    pub total_cycles: i32,
    pub read_lengths: SharedInts,
    pub sample_barcodes: Substructure,
    pub templates: Substructure,
    pub molecular_barcode: Substructure,
    pub skips: Substructure,
    pub non_skips: Substructure,
}

fn exception(class: &'static str, message: impl Into<String>) -> JavaException {
    let message: String = message.into();
    JavaException {
        class,
        message: Some(message.into()),
    }
}

fn null(message: &str) -> JavaException {
    exception("java.lang.NullPointerException", message)
}

fn array_bounds(index: i32, length: usize) -> JavaException {
    exception(
        "java.lang.ArrayIndexOutOfBoundsException",
        format!("Index {index} out of bounds for length {length}"),
    )
}

fn list_get<T: Copy>(list: &[T], index: i32) -> JResult<T> {
    list.get(index as usize).copied().ok_or_else(|| {
        exception(
            "java.lang.IndexOutOfBoundsException",
            format!("Index {index} out of bounds for length {}", list.len()),
        )
    })
}

impl ReadStructure {
    pub const PARAMETER_DOC: &'static str = concat!(
        "A description of the logical structure of clusters in an Illumina Run, i.e. a description of the structure IlluminaBasecallsToSam ",
        "assumes the  data to be in. It should consist of integer/character pairs describing the number of cycles and the type of those ",
        "cycles (B for Sample Barcode, M for molecular barcode, T for Template, and S for skip).  E.g. If the input data consists of 80 ",
        "base clusters and we provide a read structure of \"28T8M8B8S28T\" then the sequence may be split up into four reads:\n",
        "* read one with 28 cycles (bases) of template\n",
        "* read two with 8 cycles (bases) of molecular barcode (ex. unique molecular barcode)\n",
        "* read three with 8 cycles (bases) of sample barcode\n",
        "* 8 cycles (bases) skipped.\n",
        "* read four with 28 cycles (bases) of template\n",
        "The skipped cycles would NOT be included in an output SAM/BAM file or in read groups therein.",
    );
    const FORMAT: &'static str = concat!(
        "Read structure must be formatted as follows: ",
        "<number of bases><type><number of bases><type>...<number of bases> where number of bases is a ",
        "positive (NON-ZERO) integer and type is one of the following characters ",
        "T,B,M,S",
        " (e.g. 76T8B68T would denote a paired-end run with a 76 base first end an 8 base barcode followed by a 68 base second end).",
    );

    pub fn from_descriptors(collection: Option<SharedDescriptors>) -> JResult<Self> {
        let descriptors = collection.ok_or_else(|| {
            null("Cannot invoke \"java.util.List.isEmpty()\" because \"collection\" is null")
        })?;
        let source = descriptors.borrow();
        if source.is_empty() {
            return Err(exception(
                "java.lang.IllegalArgumentException",
                "ReadStructure does not support 0 length clusters!",
            ));
        }
        let mut all_ranges = Vec::with_capacity(source.len());
        let mut lengths = Vec::with_capacity(source.len());
        let mut total_cycles = 0_i32;
        let mut groups: [Vec<Option<i32>>; 4] = std::array::from_fn(|_| Vec::new());
        let mut non_skip_indices = Vec::new();
        for (index, descriptor) in source.iter().enumerate() {
            let descriptor = descriptor
                .ok_or_else(|| null("Cannot read field \"length\" because \"desc\" is null"))?;
            let length = descriptor.length;
            if length <= 0 {
                return Err(exception(
                    "java.lang.IllegalArgumentException",
                    format!(
                        "ReadStructure only supports ReadDescriptor lengths > 0, found({length})"
                    ),
                ));
            }
            let end = CoordMath::getEnd(total_cycles, length);
            all_ranges.push(Some(Range::new(total_cycles, end)?));
            lengths.push(length);
            total_cycles = total_cycles.wrapping_add(length);
            let kind = descriptor.read_type.ok_or_else(|| null(
                "Cannot invoke \"picard.illumina.parser.ReadType.ordinal()\" because \"desc.type\" is null",
            ))?;
            groups[kind.ordinal() as usize].push(Some(index as i32));
            if kind != ReadType::S {
                non_skip_indices.push(Some(index as i32));
            }
        }
        drop(source);
        let subset = |indices: &[Option<i32>]| {
            Substructure::from_indices(&descriptors, Some(indices), Some(&all_ranges))
        };
        let [templates, barcodes, molecular, skips] = groups;
        Ok(Self {
            total_cycles,
            read_lengths: Rc::new(RefCell::new(lengths)),
            sample_barcodes: subset(&barcodes)?,
            templates: subset(&templates)?,
            skips: subset(&skips)?,
            molecular_barcode: subset(&molecular)?,
            non_skips: subset(&non_skip_indices)?,
            descriptors,
        })
    }

    pub fn parse(read_structure: Option<&str>) -> JResult<Self> {
        Self::from_descriptors(Some(Self::read_structure_string_to_descriptors(
            read_structure,
        )?))
    }

    pub fn get_num_descriptors(&self) -> i32 {
        self.descriptors.borrow().len() as i32
    }

    pub fn descriptors(&self) -> Ref<'_, [Option<ReadDescriptor>]> {
        Ref::map(self.descriptors.borrow(), Vec::as_slice)
    }

    pub fn to_string_java(&self) -> JResult<String> {
        let mut result = String::new();
        for item in self.descriptors().iter() {
            let rd = item.ok_or_else(|| null(
                "Cannot invoke \"picard.illumina.parser.ReadDescriptor.toString()\" because \"rd\" is null",
            ))?;
            result.push_str(&rd.to_string_java()?);
        }
        Ok(result)
    }

    fn read_structure_string_to_descriptors(text: Option<&str>) -> JResult<SharedDescriptors> {
        let text = text.ok_or_else(|| {
            null("Cannot invoke \"java.lang.CharSequence.length()\" because \"this.text\" is null")
        })?;
        let invalid = || {
            exception(
                "java.lang.IllegalArgumentException",
                format!(
                    "{text} cannot be parsed as a ReadStructure! {}",
                    Self::FORMAT
                ),
            )
        };
        // Validate the entire input before parsing a number. A malformed suffix
        // takes precedence over an earlier out-of-range integer.
        let mut pieces = Vec::new();
        let mut start = 0;
        for (i, byte) in text.bytes().enumerate() {
            let kind = match byte {
                b'0'..=b'9' => continue,
                b'T' => ReadType::T,
                b'B' => ReadType::B,
                b'M' => ReadType::M,
                b'S' => ReadType::S,
                _ => return Err(invalid()),
            };
            if start == i {
                return Err(invalid());
            }
            pieces.push((&text[start..i], kind));
            start = i + 1;
        }
        if pieces.is_empty() || start != text.len() {
            return Err(invalid());
        }
        let mut descriptors = Vec::with_capacity(pieces.len());
        for (digits, kind) in pieces {
            let length = digits.parse::<i32>().map_err(|_| {
                exception(
                    "java.lang.NumberFormatException",
                    format!("For input string: \"{digits}\""),
                )
            })?;
            descriptors.push(Some(ReadDescriptor::new(length, Some(kind))));
        }
        Ok(Rc::new(RefCell::new(descriptors)))
    }

    pub fn equals(&self, other: Option<&dyn Any>) -> JResult<bool> {
        let other = other.ok_or_else(|| {
            null("Cannot invoke \"Object.getClass()\" because \"thatObj\" is null")
        })?;
        let Some(that) = other.downcast_ref::<Self>() else {
            return Ok(false);
        };
        if std::ptr::eq(self, that) {
            return Ok(true);
        }
        let left = self.descriptors();
        let right = that.descriptors();
        if left.len() != right.len() {
            return Ok(false);
        }
        for (x, y) in left.iter().zip(right.iter()) {
            let x = x.as_ref().ok_or_else(|| null(
                "Cannot invoke \"picard.illumina.parser.ReadDescriptor.equals(Object)\" because the return value of \"java.util.List.get(int)\" is null",
            ))?;
            if !x.equals(y.as_ref().map(|v| v as &dyn Any))? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    pub fn hash_code(&self) -> JResult<i32> {
        let descriptors = self.descriptors();
        let hash = |item: Option<ReadDescriptor>| {
            item.ok_or_else(|| null(
            "Cannot invoke \"picard.illumina.parser.ReadDescriptor.hashCode()\" because the return value of \"java.util.List.get(int)\" is null",
        ))?.hash_code()
        };
        let mut result = hash(list_get(&descriptors, 0)?)?;
        for &descriptor in &descriptors[1..] {
            result = result.wrapping_mul(hash(descriptor)?);
        }
        Ok(result)
    }

    pub fn has_sample_barcode(&self) -> bool {
        !self.sample_barcodes.is_empty()
    }
}

#[derive(Clone, Debug)]
pub struct Substructure {
    descriptors: SharedDescriptors,
    num_descriptors: i32,
    descriptor_indices: SharedInts,
    descriptor_lengths: SharedInts,
    cycle_index_ranges: SharedRanges,
    total_cycles: i32,
}

impl Substructure {
    pub fn new(
        parent: &ReadStructure,
        descriptor_indices: Option<&[Option<i32>]>,
        all_ranges: Option<&[Option<Range>]>,
    ) -> JResult<Self> {
        Self::from_indices(&parent.descriptors, descriptor_indices, all_ranges)
    }

    fn from_indices(
        descriptors: &SharedDescriptors,
        descriptor_indices: Option<&[Option<i32>]>,
        all_ranges: Option<&[Option<Range>]>,
    ) -> JResult<Self> {
        let indices = descriptor_indices.ok_or_else(|| {
            null("Cannot invoke \"java.util.List.size()\" because \"descriptorIndices\" is null")
        })?;
        let mut positions = Vec::with_capacity(indices.len());
        let mut lengths = Vec::with_capacity(indices.len());
        let mut ranges = Vec::with_capacity(indices.len());
        let source = descriptors.borrow();
        // Picard reads all descriptor lengths before touching the range list.
        for &index in indices {
            let pos = index.ok_or_else(|| null(
                "Cannot invoke \"java.lang.Integer.intValue()\" because the return value of \"java.util.List.get(int)\" is null",
            ))?;
            let rd = list_get(&source, pos)?.ok_or_else(|| null(
                "Cannot read field \"length\" because the return value of \"java.util.List.get(int)\" is null",
            ))?;
            positions.push(pos);
            lengths.push(rd.length);
        }
        for &pos in &positions {
            let all = all_ranges.ok_or_else(|| {
                null("Cannot invoke \"java.util.List.get(int)\" because \"allRanges\" is null")
            })?;
            ranges.push(list_get(all, pos)?);
        }
        let total_cycles = lengths.iter().copied().fold(0_i32, i32::wrapping_add);
        Ok(Self {
            descriptors: descriptors.clone(),
            num_descriptors: indices.len() as i32,
            descriptor_indices: Rc::new(RefCell::new(positions)),
            descriptor_lengths: Rc::new(RefCell::new(lengths)),
            cycle_index_ranges: Rc::new(RefCell::new(ranges)),
            total_cycles,
        })
    }

    pub fn get(&self, index: i32) -> JResult<Option<ReadDescriptor>> {
        indexed_descriptor(&self.descriptors, &self.descriptor_indices, index)
    }

    pub fn is_empty(&self) -> bool {
        self.num_descriptors == 0
    }

    pub fn length(&self) -> i32 {
        self.num_descriptors
    }

    pub fn get_total_cycles(&self) -> i32 {
        self.total_cycles
    }

    pub fn get_indices(&self) -> SharedInts {
        self.descriptor_indices.clone()
    }

    pub fn get_descriptor_lengths(&self) -> SharedInts {
        self.descriptor_lengths.clone()
    }

    pub fn get_cycle_index_ranges(&self) -> SharedRanges {
        self.cycle_index_ranges.clone()
    }

    pub fn iterator(&self) -> IndexedIterator {
        IndexedIterator::new(self.descriptors.clone(), self.descriptor_indices.clone())
    }

    pub fn get_cycles(&self) -> JResult<Vec<i32>> {
        let length = usize::try_from(self.total_cycles).map_err(|_| {
            exception(
                "java.lang.NegativeArraySizeException",
                self.total_cycles.to_string(),
            )
        })?;
        if self.total_cycles >= i32::MAX - 1 {
            return Err(exception(
                "java.lang.OutOfMemoryError",
                "Requested array size exceeds VM limit",
            ));
        }
        let mut cycles = Vec::new();
        cycles
            .try_reserve_exact(length)
            .map_err(|_| exception("java.lang.OutOfMemoryError", "Java heap space"))?;
        for range in self.cycle_index_ranges.borrow().iter() {
            let range = range
                .ok_or_else(|| null("Cannot read field \"start\" because \"range\" is null"))?;
            let mut i = range.start;
            while i <= range.end {
                if cycles.len() == length {
                    return Err(array_bounds(self.total_cycles, length));
                }
                cycles.push(i.wrapping_add(1));
                i = i.wrapping_add(1);
            }
        }
        // Callers can replace a range with a shorter one. The tail of the
        // freshly allocated Java array then remains zero.
        cycles.resize(length, 0);
        Ok(cycles)
    }

    pub fn to_read_structure(&self) -> JResult<ReadStructure> {
        let mut descriptors = Vec::with_capacity(self.num_descriptors as usize);
        let mut it = self.iterator();
        while it.has_next() {
            descriptors.push(it.next_java()?);
        }
        ReadStructure::from_descriptors(Some(Rc::new(RefCell::new(descriptors))))
    }
}

fn indexed_descriptor(
    descriptors: &SharedDescriptors,
    indices: &SharedInts,
    index: i32,
) -> JResult<Option<ReadDescriptor>> {
    let positions = indices.borrow();
    let pos = positions
        .get(index as usize)
        .copied()
        .ok_or_else(|| array_bounds(index, positions.len()))?;
    list_get(&descriptors.borrow(), pos)
}

#[derive(Debug)]
pub struct IndexedIterator {
    descriptors: SharedDescriptors,
    indices: SharedInts,
    index: i32,
}

impl IndexedIterator {
    fn new(descriptors: SharedDescriptors, indices: SharedInts) -> Self {
        Self {
            descriptors,
            indices,
            index: 0,
        }
    }

    pub fn has_next(&self) -> bool {
        self.index < self.indices.borrow().len() as i32
    }

    pub fn next_java(&mut self) -> JResult<Option<ReadDescriptor>> {
        // Java's indices[index++] increments even if the array access fails.
        let pos = self.index;
        self.index = self.index.wrapping_add(1);
        indexed_descriptor(&self.descriptors, &self.indices, pos)
    }

    pub fn remove(&self) -> JResult<()> {
        Err(JavaException {
            class: "java.lang.UnsupportedOperationException",
            message: None,
        })
    }
}
