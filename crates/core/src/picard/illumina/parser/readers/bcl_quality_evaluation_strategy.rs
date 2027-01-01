//! Port of `picard/illumina/parser/readers/BclQualityEvaluationStrategy.java` (owner: T33A).

use crate::picard::util::graph_utils::map_order;
use rupicard_jdk::java::lang::throwable::{JResult, JavaException};
use std::sync::{
    Mutex, OnceLock,
    atomic::{AtomicI32, Ordering},
};

/// The anonymous DefaultingMap factory. Each missing key gets its own counter.
pub struct QualityCountFactory;

impl QualityCountFactory {
    pub fn make(_key: Option<i8>) -> AtomicI32 {
        AtomicI32::new(0)
    }
}

/// A detached, unmodifiable copy in the iteration order of the returned HashMap.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PoorQualityFrequencies(Vec<(i8, i32)>);

impl PoorQualityFrequencies {
    pub fn iter(&self) -> std::slice::Iter<'_, (i8, i32)> {
        self.0.iter()
    }
}

impl<'a> IntoIterator for &'a PoorQualityFrequencies {
    type Item = &'a (i8, i32);
    type IntoIter = std::slice::Iter<'a, (i8, i32)>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

const LOW_KEYS: usize =
    (BclQualityEvaluationStrategy::ILLUMINA_ALLEGED_MINIMUM_QUALITY - i8::MIN as i32) as usize;

#[derive(Debug)]
pub struct BclQualityEvaluationStrategy {
    minimum_revised_quality: i32,
    // A Java Byte has the hash code of its sign-extended int value.
    // The map only sees the signed keys MIN_VALUE through 1.
    first_seen: Mutex<Vec<i32>>,
    counters: [OnceLock<AtomicI32>; LOW_KEYS],
}

#[allow(non_snake_case)]
impl BclQualityEvaluationStrategy {
    pub const ILLUMINA_ALLEGED_MINIMUM_QUALITY: i32 = 2;

    pub fn new(minimum_revised_quality: i32) -> Self {
        Self {
            minimum_revised_quality,
            first_seen: Mutex::new(Vec::new()),
            counters: [const { OnceLock::new() }; LOW_KEYS],
        }
    }

    pub fn generateRevisedQuality(quality: i8) -> i8 {
        quality.max(1)
    }

    fn counter(&self, quality: i8) -> &AtomicI32 {
        let cell = &self.counters[(i32::from(quality) - i32::from(i8::MIN)) as usize];
        if let Some(c) = cell.get() {
            return c;
        }
        let mut keys = self.first_seen.lock().unwrap_or_else(|e| e.into_inner());
        cell.get_or_init(|| {
            keys.push(i32::from(quality));
            QualityCountFactory::make(Some(quality))
        })
    }

    pub fn reviseAndConditionallyLogQuality(&self, quality: i8) -> i8 {
        let revised = Self::generateRevisedQuality(quality);
        if i32::from(quality) < Self::ILLUMINA_ALLEGED_MINIMUM_QUALITY {
            // AtomicInteger.incrementAndGet wraps in signed 32-bit arithmetic.
            self.counter(quality).fetch_add(1, Ordering::SeqCst);
        }
        revised
    }

    fn entries(&self) -> impl Iterator<Item = (i8, &AtomicI32)> {
        let keys = self
            .first_seen
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .clone();
        map_order(&keys).into_iter().map(move |i| {
            let key = keys[i] as i8;
            (key, self.counter(key))
        })
    }

    pub fn assertMinimumQualities(&self) -> JResult<()> {
        let mut errors = Vec::new();
        for (quality, count) in self.entries() {
            if i32::from(Self::generateRevisedQuality(quality)) < self.minimum_revised_quality {
                let n = count.load(Ordering::SeqCst);
                errors.push(format!("quality {quality} observed {n} times"));
            }
        }
        if errors.is_empty() {
            return Ok(());
        }
        Err(JavaException {
            class: "picard.PicardException",
            message: Some(
                format!(
                    "Found BCL qualities that fell beneath minimum threshold of {}: {}.",
                    self.minimum_revised_quality,
                    errors.join("; ")
                )
                .into(),
            ),
        })
    }

    pub fn getPoorQualityFrequencies(&self) -> PoorQualityFrequencies {
        // Java inserts each observed value into a fresh HashMap before wrapping it.
        let mut keys = Vec::new();
        let mut entries = Vec::new();
        for (quality, count) in self.entries() {
            keys.push(i32::from(quality));
            entries.push((quality, count.load(Ordering::SeqCst)));
        }
        PoorQualityFrequencies(map_order(&keys).into_iter().map(|i| entries[i]).collect())
    }
}
