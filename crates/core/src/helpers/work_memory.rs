//! How much the collections hold that Picard sizes from the JVM heap.
//!
//! `helpers::jvm_heap` says which numbers Picard would derive. They stay the
//! only source of what is printed or checked. The collections themselves are
//! sized by the same formulas for the working memory, which is 1 GiB or the
//! value of `RUPICARD_WORK_MEMORY`, but never more than the heap.
//!
//! A larger default saves time only if a whole input then fits into memory, and
//! little even so. A smaller one needs more temporary files, and all files of a
//! collection are open at once.
use super::jvm_heap::{max_memory, parse_size};
use ruhtsjdk::htsjdk::samtools::util::{
    SortingCollection, SortingCollectionCodec, SortingError, parallelism::java_processors,
};
use std::sync::OnceLock;

const DEFAULT: i64 = 1 << 30;
const SMALLEST: i64 = 16 << 20;

/// Fewer entries than this save no memory worth mentioning.
const FEW_ENTRIES: i32 = 1 << 16;

/// Usually a process may have 1024 files open.
const FILES_BEFORE_DOUBLING: u32 = 256;

/// Rejects a `RUPICARD_WORK_MEMORY` that is not a size or below 16 MiB.
pub fn check() -> Result<(), String> {
    requested().map(drop)
}

/// The value of `RUPICARD_WORK_MEMORY`, if there is one.
pub(super) fn requested() -> Result<Option<i64>, String> {
    let value = std::env::var_os("RUPICARD_WORK_MEMORY").unwrap_or_default();
    if value.is_empty() {
        return Ok(None);
    }
    let text = value.to_string_lossy();
    match parse_size(&text).map(|size| size as i64) {
        Some(size) if size >= SMALLEST => Ok(Some(size)),
        Some(_) => Err(format!(
            "RUPICARD_WORK_MEMORY={text} is too small. The minimum is 16m."
        )),
        None => Err(format!("Invalid size: RUPICARD_WORK_MEMORY={text}")),
    }
}

fn limit() -> i64 {
    static VALUE: OnceLock<i64> = OnceLock::new();
    *VALUE.get_or_init(|| match requested() {
        Ok(size) => size.unwrap_or(DEFAULT).min(max_memory()),
        Err(message) => panic!("{message}"),
    })
}

// Equivalence: EQP-RUN-LENGTH
/// The number of entries that a sorting collection holds before it writes them
/// to a temporary file. `formula` is Picard's, for `Runtime.maxMemory()`.
///
/// The result never exceeds Picard's number and is positive only if that is, so
/// an invalid limit fails as in Picard.
pub(crate) fn run_length(formula: impl Fn(i64) -> i32) -> i32 {
    formula(limit()).max(FEW_ENTRIES).min(formula(max_memory()))
}

// Equivalence: EQP-RUN-LENGTH
/// Like `run_length`, for entries that can differ although they compare equal. On three or
/// more processors their order depends on the length of the runs, in Picard as here, so
/// Picard's number is used there.
///
/// HTSJDK sorts a run with `Arrays.parallelSort`. By experiment that keeps the order of equal
/// entries if the common pool has a parallelism of 1 (rule P1 in docs/parallel_sort.md of
/// `java_behavior`), and it has that on one or two processors (`-XX:ActiveProcessorCount`).
pub(crate) fn run_length_for_ties(formula: impl Fn(i64) -> i32) -> i32 {
    if java_processors() > 2 {
        formula(max_memory())
    } else {
        run_length(formula)
    }
}

// Equivalence: EQP-RUN-LENGTH
/// Decides when a sorting collection writes a run. The length of the runs
/// doubles after every 256 files, up to Picard's.
#[derive(Clone)]
pub(crate) struct RunLength {
    /// Picard's run length. Create the collection with it.
    pub(crate) limit: i32,
    length: i32,
    held: i32,
    files: u32,
}

impl RunLength {
    pub(crate) fn new(formula: impl Fn(i64) -> i32) -> Self {
        Self::with_length(formula(max_memory()), run_length(formula))
    }

    /// With `run_length_for_ties`.
    pub(crate) fn for_ties(formula: impl Fn(i64) -> i32) -> Self {
        Self::with_length(formula(max_memory()), run_length_for_ties(formula))
    }

    pub(crate) fn with_length(limit: i32, length: i32) -> Self {
        Self {
            limit,
            length,
            held: 0,
            files: 0,
        }
    }

    /// The same lengths for a new collection.
    pub(crate) fn restart(&self) -> Self {
        Self {
            held: 0,
            files: 0,
            ..self.clone()
        }
    }

    /// Adds an entry, after writing the collected ones if the run is complete.
    pub(crate) fn add<T, C: SortingCollectionCodec<T>, F: Fn(&T, &T) -> i32>(
        &mut self,
        collection: &mut SortingCollection<T, C, F>,
        entry: T,
    ) -> Result<(), SortingError> {
        if self.held == self.length {
            collection.spillToDisk()?;
            self.held = 0;
            self.files += 1;
            if self.files.is_multiple_of(FILES_BEFORE_DOUBLING) {
                self.length = self.length.saturating_mul(2).min(self.limit);
            }
        }
        self.held += 1;
        collection.add(entry)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{self, Read, Write};

    #[test]
    fn length_follows_the_formula_for_the_working_memory() {
        let heap = max_memory();
        assert_eq!(
            run_length(|bytes| (bytes / 64) as i32),
            (limit() / 64) as i32
        );
        // Picard's number is small, zero, or wrapped to a negative one.
        for java in [1000, 1, 0, -7] {
            assert_eq!(run_length(|_| java), java);
        }
        // Rounded down to zero for the working memory, but not for the heap.
        assert_eq!(run_length(|bytes| i32::from(bytes == heap) * 1000), 1000);
    }

    #[derive(Clone)]
    struct Bytes;
    impl SortingCollectionCodec<u8> for Bytes {
        fn encode(&mut self, value: &u8, stream: &mut dyn Write) -> io::Result<()> {
            stream.write_all(&[*value])
        }
        fn decode(&mut self, stream: &mut dyn Read) -> io::Result<Option<u8>> {
            let mut byte = [0];
            Ok((stream.read(&mut byte)? == 1).then_some(byte[0]))
        }
    }

    #[test]
    fn length_doubles_after_256_files_up_to_the_limit() {
        let mut runs = RunLength::with_length(5, 2);
        let mut collection = SortingCollection::newInstance(
            Bytes,
            |a: &u8, b: &u8| i32::from(*a) - i32::from(*b),
            runs.limit,
        )
        .unwrap();
        let mut expected = Vec::new();
        for i in 0..256 * (2 + 4) + 5 * 3 + 1 {
            let value = (i % 251) as u8;
            runs.add(&mut collection, value).unwrap();
            expected.push(value);
        }
        assert_eq!((runs.files, runs.length, runs.held), (256 * 2 + 3, 5, 1));
        expected.sort();
        let sorted: Result<Vec<_>, _> = collection.iterator().unwrap().collect();
        assert_eq!(sorted.unwrap(), expected);
        collection.cleanup();
    }
}
