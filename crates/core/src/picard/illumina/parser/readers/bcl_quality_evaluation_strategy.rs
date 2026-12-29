//! Port of `picard/illumina/parser/readers/BclQualityEvaluationStrategy.java` (owner: T33A).

use crate::helpers::exceptions;
use crate::picard::util::graph_utils::map_order;
use rupicard_jdk::java::lang::throwable::JResult;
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
    pub fn get(&self, key: i8) -> Option<i32> {
        self.0.iter().find(|(k, _)| *k == key).map(|&(_, n)| n)
    }

    pub fn len(&self) -> usize {
        self.0.len()
    }

    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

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
            self.logQuality(quality, 1);
        }
        revised
    }

    /// Count `n` observations of a quality below the alleged minimum.
    pub fn logQuality(&self, quality: i8, n: i32) {
        self.counter(quality).fetch_add(n, Ordering::SeqCst);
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
        Err(exceptions::error(
            "picard.PicardException",
            format!(
                "Found BCL qualities that fell beneath minimum threshold of {}: {}.",
                self.minimum_revised_quality,
                errors.join("; ")
            ),
        ))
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_signed_bytes_use_the_observed_quality_as_the_key() {
        let strategy = BclQualityEvaluationStrategy::new(1);
        for q in i8::MIN..=i8::MAX {
            assert_eq!(strategy.reviseAndConditionallyLogQuality(q), q.max(1));
        }
        let snapshot = strategy.getPoorQualityFrequencies();
        assert_eq!(snapshot.len(), 130);
        for q in i8::MIN..=i8::MAX {
            assert_eq!(snapshot.get(q), (q < 2).then_some(1));
        }
        strategy.assertMinimumQualities().unwrap();
    }

    #[test]
    fn the_threshold_does_not_change_the_logging_cutoff() {
        let strategy = BclQualityEvaluationStrategy::new(i32::MAX);
        strategy.reviseAndConditionallyLogQuality(2);
        assert!(strategy.getPoorQualityFrequencies().is_empty());
        strategy.assertMinimumQualities().unwrap();
        for q in [-1, 0, 1, -1] {
            strategy.reviseAndConditionallyLogQuality(q);
        }
        let err = strategy.assertMinimumQualities().unwrap_err();
        assert_eq!(err.class, "picard.PicardException");
        assert_eq!(
            err.message.unwrap().to_string(),
            concat!(
                "Found BCL qualities that fell beneath minimum threshold of 2147483647: ",
                "quality -1 observed 2 times; quality 0 observed 1 times; quality 1 observed 1 times."
            )
        );
    }

    #[test]
    fn the_ninth_collision_splits_the_chain_and_prior_snapshots_stay_fixed() {
        let strategy = BclQualityEvaluationStrategy::new(2);
        for q in [-17, -1, 0, -33, -49, -65, -81, -97] {
            strategy.reviseAndConditionallyLogQuality(q);
        }
        let first = strategy.getPoorQualityFrequencies();
        strategy.reviseAndConditionallyLogQuality(-113);
        strategy.reviseAndConditionallyLogQuality(-1);
        let second = strategy.getPoorQualityFrequencies();
        let keys = |m: &PoorQualityFrequencies| m.iter().map(|&(k, _)| k).collect::<Vec<_>>();
        assert_eq!(keys(&first), [-17, -1, 0, -33, -49, -65, -81, -97]);
        assert_eq!(keys(&second), [-1, 0, -33, -65, -97, -17, -49, -81, -113]);
        assert_eq!(first.get(-1), Some(1));
        assert_eq!(second.get(-1), Some(2));
    }

    #[test]
    fn counts_wrap_as_signed_java_integers() {
        let strategy = BclQualityEvaluationStrategy::new(2);
        strategy.counter(0).store(i32::MAX, Ordering::SeqCst);
        strategy.reviseAndConditionallyLogQuality(0);
        assert_eq!(strategy.getPoorQualityFrequencies().get(0), Some(i32::MIN));
        let message = strategy
            .assertMinimumQualities()
            .unwrap_err()
            .message
            .unwrap();
        assert!(
            message
                .to_string()
                .ends_with("quality 0 observed -2147483648 times.")
        );
        let factory_count = QualityCountFactory::make(None);
        assert_eq!(factory_count.load(Ordering::SeqCst), 0);
    }

    #[test]
    fn shared_readers_insert_a_key_once_without_losing_increments() {
        let strategy = BclQualityEvaluationStrategy::new(2);
        let start = std::sync::Barrier::new(8);
        std::thread::scope(|scope| {
            for _ in 0..8 {
                scope.spawn(|| {
                    start.wait();
                    for _ in 0..2_000 {
                        strategy.reviseAndConditionallyLogQuality(-128);
                        strategy.reviseAndConditionallyLogQuality(1);
                    }
                });
            }
        });
        let snapshot = strategy.getPoorQualityFrequencies();
        assert_eq!(snapshot.len(), 2);
        assert_eq!(snapshot.get(-128), Some(16_000));
        assert_eq!(snapshot.get(1), Some(16_000));
    }
}
