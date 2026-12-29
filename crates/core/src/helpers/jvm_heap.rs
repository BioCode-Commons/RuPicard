//! The JVM heap that a run is equivalent to.
//!
//! Picard sizes its buffers with `Runtime.maxMemory()`, and
//! EstimateLibraryComplexity writes the result into its metrics file. There is
//! no heap here, so this module answers what a JVM started in the same place
//! would answer. `RUPICARD_MAX_HEAP` takes the role of `-Xmx`; an empty value
//! counts as unset.
//!
//! The value is only for what can be observed. `helpers::work_memory` says how
//! much the collections really hold.
//!
//! The rules follow the documented Java 17 options `MaxRAM`, `MaxRAMPercentage`,
//! `MinRAMPercentage`, `NewRatio`, `SurvivorRatio` and `G1HeapRegionSize`.
//! Rounding, the collector choice and the limit for compressed pointers come
//! from runs of Temurin 17.0.21.1; the tests hold observed values.
//!
//! Not modelled: control groups of version 1, `-XX` flags, `JAVA_TOOL_OPTIONS`,
//! processors that are allowed but offline, and heap sizes with which no JVM
//! starts, such as 100t.
use super::{exceptions::error, work_memory};
use ruhtsjdk::htsjdk::samtools::util::heap_limit::{self, Limits};
use rupicard_jdk::java::lang::throwable::JavaException;
use std::{fs, sync::OnceLock};

const KIB: u64 = 1 << 10;
const MIB: u64 = 1 << 20;
const GIB: u64 = 1 << 30;

/// The properties of the process that the JVM consults at startup.
struct Host {
    /// Physical memory, or the memory limit of the control group if lower.
    memory: u64,
    /// `ulimit -v`, if set.
    address_space: Option<u64>,
    processors: u64,
}

/// `Runtime.getRuntime().maxMemory()` for this process.
///
/// # Panics
/// If `RUPICARD_MAX_HEAP` is invalid. The command line calls [`check`] first.
pub fn max_memory() -> i64 {
    static VALUE: OnceLock<i64> = OnceLock::new();
    *VALUE.get_or_init(|| match requested() {
        Ok(heap) => usable(heap, &Host::current()) as i64,
        Err(message) => panic!("{message}"),
    })
}

/// Makes RuHTSJDK fail as a JVM does if a damaged file states sizes for which this heap has no
/// room.
///
/// Measured with `-Xmx` from 64 MiB to 2 GiB: the largest size of a BGZF member that Picard accepts
/// is 12 to 20 MiB below the heap. With one processor, it is the size of the old generation, less up
/// to 9 MiB for small heaps. Several arrays together can fill the heap there too. With more
/// processors, several large ones can fail in Picard before that.
///
/// Also bounds the reference contigs that stay in memory for CRAM files, where Java keeps them until
/// a garbage collection: 7/8 of the heap, and at most the value of `RUPICARD_WORK_MEMORY`.
pub fn limit_stated_sizes() {
    heap_limit::request(|| {
        // The command line has called `check`.
        let requested = requested().unwrap_or_default();
        let host = Host::current();
        let heap = usable(requested, &host);
        let work_memory = work_memory::requested().ok().flatten();
        // A human genome has to fit if the heap is 4 GiB, as in Picard.
        let reuse = heap / 8 * 7;
        Limits {
            array: largest_array(requested, &host),
            heap,
            reuse: work_memory.map_or(reuse, |size| reuse.min(size as u64)),
        }
    });
}

fn largest_array(requested: Option<u64>, host: &Host) -> u64 {
    if is_serial(host) {
        // The young generation is 1/3 of the heap, and too small.
        let heap = requested.unwrap_or_else(|| default_heap(host, true));
        let heap = heap.next_multiple_of(2 * MIB);
        heap - heap / 3 / (64 * KIB) * (64 * KIB)
    } else {
        usable(requested, host).saturating_sub(12 * MIB)
    }
}

/// Fails as a JVM does whose heap cannot hold `bytes` for each DNA word of this length.
///
/// Two commands create all contexts of CONTEXT_SIZE bases on each side of a base. There are four
/// times as many with each further base, so for 7 bases the smallest heap that is enough for
/// Picard exceeds 100 GB. Without this check a run would go on until the memory of the machine is
/// used up. The callers have measured `bytes` with the largest `-Xmx` that was not enough for Picard,
/// and take about 4% less. So a run that Picard completes is never refused, but close to the limit
/// Picard can fail where this goes on.
pub fn reserve_words(length: i32, bytes: f64) -> Result<(), JavaException> {
    // The JVM refuses an array of this length whatever the size of the heap is.
    let message = if length == i32::MAX {
        "Requested array size exceeds VM limit"
    } else if 4f64.powi(length) * bytes > max_memory() as f64 {
        "Java heap space"
    } else {
        return Ok(());
    };
    Err(error("java.lang.OutOfMemoryError", message))
}

/// Fails as a JVM does whose heap cannot hold `count` elements of so many bytes.
pub fn reserve(count: i32, bytes: usize) -> Result<(), JavaException> {
    if i64::from(count).saturating_mul(bytes as i64) > max_memory() {
        return Err(error("java.lang.OutOfMemoryError", "Java heap space"));
    }
    Ok(())
}

/// The length of an array that Java makes for so many elements of `bytes` bytes, or its error.
pub fn array_length(length: i32, bytes: usize) -> Result<usize, JavaException> {
    let n = usize::try_from(length)
        .map_err(|_| error("java.lang.NegativeArraySizeException", length.to_string()))?;
    // HotSpot refuses arrays of the two largest sizes without trying.
    if length > i32::MAX - 2 {
        return Err(error(
            "java.lang.OutOfMemoryError",
            "Requested array size exceeds VM limit",
        ));
    }
    reserve(length, bytes)?;
    Ok(n)
}

/// Rejects a `RUPICARD_MAX_HEAP` that `java -Xmx` would reject.
pub fn check() -> Result<(), String> {
    requested().map(drop)
}

fn requested() -> Result<Option<u64>, String> {
    let Some(value) = std::env::var_os("RUPICARD_MAX_HEAP") else {
        return Ok(None);
    };
    if value.is_empty() {
        return Ok(None);
    }
    let text = value.to_string_lossy();
    match parse_size(&text) {
        None | Some(0) => Err(format!(
            "Invalid maximum heap size: RUPICARD_MAX_HEAP={text}"
        )),
        Some(n) if n < 2 * MIB => Err("RUPICARD_MAX_HEAP: Too small maximum heap".into()),
        size => Ok(size),
    }
}

/// The operand of `-Xmx` in bytes: decimal or `0x` digits and an optional unit.
pub(super) fn parse_size(text: &str) -> Option<u64> {
    let (number, unit) = match text.char_indices().next_back()? {
        (i, 'k' | 'K') => (&text[..i], KIB),
        (i, 'm' | 'M') => (&text[..i], MIB),
        (i, 'g' | 'G') => (&text[..i], GIB),
        (i, 't' | 'T') => (&text[..i], KIB * GIB),
        _ => (text, 1),
    };
    let hexadecimal = number
        .strip_prefix("0x")
        .or_else(|| number.strip_prefix("0X"));
    let (digits, radix) = match hexadecimal {
        Some(hex) => (hex, 16),
        None => (number, 10),
    };
    // The integer parser would also accept a sign.
    if !digits.starts_with(|c: char| c.is_digit(radix)) {
        return None;
    }
    let bytes = u64::from_str_radix(digits, radix).ok()?.checked_mul(unit)?;
    // Keep the rounded result within a Java long.
    (bytes <= i64::MAX as u64 - 32 * MIB).then_some(bytes)
}

/// A machine with one processor or little memory gets the serial collector.
fn is_serial(host: &Host) -> bool {
    host.processors < 2 || host.memory < 1792 * MIB
}

/// The part of the heap that `maxMemory()` reports.
fn usable(requested: Option<u64>, host: &Host) -> u64 {
    let serial = is_serial(host);
    let heap = requested
        .unwrap_or_else(|| default_heap(host, serial))
        .next_multiple_of(2 * MIB);
    if serial {
        // One of the two survivor spaces is always empty and not counted. The
        // young generation is 1/3 of the heap, a survivor space 1/10 of that.
        heap - heap / 30 / (64 * KIB) * (64 * KIB)
    } else {
        // G1 aims at 2048 regions of 1 to 32 MiB.
        let region = heap.div_ceil(2048).next_power_of_two();
        heap.next_multiple_of(region.clamp(MIB, 32 * MIB))
    }
}

fn default_heap(host: &Host, serial: bool) -> u64 {
    let memory = host.memory.min(128 * GIB);
    // A quarter of the memory, or up to 126 MiB if that is at most a half.
    let mut heap = (memory / 4).max((memory / 2).min(126 * MIB));
    if let Some(space) = host.address_space {
        heap = heap.min(space / 2);
    }
    // The largest default heap that compressed object pointers can address.
    heap.min(if serial { 30718 } else { 30688 } * MIB)
}

impl Host {
    fn current() -> Self {
        let field = |path: &str, name: &str| -> Option<String> {
            fs::read_to_string(path)
                .ok()?
                .lines()
                .find_map(|line| Some(line.strip_prefix(name)?.trim().to_owned()))
        };
        // Like the JVM, look at the control group of the process and not at its
        // ancestors. Only version 2 of the interface is read.
        let group = field("/proc/self/cgroup", "0::").unwrap_or_default();
        let limit = |name: &str| {
            fs::read_to_string(format!("/sys/fs/cgroup{group}/{name}"))
                .or_else(|_| fs::read_to_string(format!("/sys/fs/cgroup/{name}")))
                .ok()
        };
        let physical = field("/proc/meminfo", "MemTotal:")
            .and_then(|s| s.strip_suffix(" kB")?.parse::<u64>().ok())
            .map_or(4 * GIB, |kib| kib * KIB);
        let memory = limit("memory.max")
            .and_then(|s| s.trim().parse().ok())
            .map_or(physical, |max| physical.min(max));
        let address_space = field("/proc/self/limits", "Max address space")
            .and_then(|s| s.split_whitespace().next()?.parse().ok());
        let allowed = field("/proc/self/status", "Cpus_allowed_list:")
            .and_then(|list| count_processors(&list))
            .unwrap_or(1);
        let quota = limit("cpu.max").and_then(|s| {
            let (quota, period) = s.trim().split_once(' ')?;
            Some(quota.parse::<u64>().ok()?.div_ceil(period.parse().ok()?))
        });
        Self {
            memory,
            address_space,
            processors: quota.map_or(allowed, |n| allowed.min(n)),
        }
    }
}

/// Counts a kernel list such as `0-3,8`.
fn count_processors(list: &str) -> Option<u64> {
    list.split(',')
        .map(|part| {
            let (first, last) = part.split_once('-').unwrap_or((part, part));
            Some(last.parse::<u64>().ok()? - first.parse::<u64>().ok()? + 1)
        })
        .sum()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn default_for(memory: u64, processors: u64) -> u64 {
        let host = Host {
            memory,
            address_space: None,
            processors,
        };
        usable(None, &host)
    }

    // Observed: `systemd-run --scope -p MemoryMax=<n>M taskset -c <cpus> java`.
    #[test]
    fn default_heap_matches_observed_jvms() {
        for (mib, expected) in [
            (150, 77070336),
            (200, 101384192),
            (250, 127729664),
            (400, 127729664),
            (512, 129761280),
            (1000, 253427712),
            (1791, 454164480),
            (1792, 469762048),
            (3333, 874512384),
            (10001, 2623537152),
            (33 << 10, 8858370048),
            (70001, 18354274304),
            (119 << 10, 31943819264),
            (120 << 10, 32178700288),
            (170 << 10, 32178700288),
        ] {
            assert_eq!(default_for(mib * MIB, 4), expected, "{mib} MiB");
        }
        for (mib, expected) in [
            (1 << 10, 259522560),
            (3333, 845414400),
            (8 << 10, 2075918336),
            (121 << 10, 31136546816),
        ] {
            assert_eq!(default_for(mib * MIB, 1), expected, "{mib} MiB, serial");
        }
        let limited = Host {
            memory: 197473900 * KIB,
            address_space: Some(20000001 * KIB),
            processors: 4,
        };
        assert_eq!(usable(None, &limited), 10242490368);
    }

    // Observed: `taskset -c <cpus> java -Xmx<text>`.
    #[test]
    fn requested_heap_matches_observed_jvms() {
        for (text, g1, serial) in [
            ("5000k", 6291456, 6094848),
            ("1g", 1073741824, 1037959168),
            ("0x40000000", 1073741824, 1037959168),
            ("0X40000000", 1073741824, 1037959168),
            ("1501m", 1574961152, 1522466816),
            ("3g", 3221225472, 3113877504),
            ("3333m", 3495952384, 3379429376),
            ("12345m", 12952010752, 12514230272),
            ("32g", 34359738368, 33214431232),
            ("50001m", 52445577216, 50683248640),
        ] {
            for (processors, expected) in [(4, g1), (1, serial)] {
                let host = Host {
                    memory: 128 * GIB,
                    address_space: None,
                    processors,
                };
                assert_eq!(usable(parse_size(text), &host), expected, "{text}");
            }
        }
        for text in [
            "",
            "g",
            "-1",
            "+1g",
            " 1g",
            "1.5g",
            "1kb",
            "1g1",
            "0Xg",
            "99999999t",
        ] {
            assert_eq!(parse_size(text), None, "{text}");
        }
    }

    // Observed: the largest accepted size of a damaged BGZF member, with one and four processors.
    #[test]
    fn arrays_that_picard_allocates_are_never_refused() {
        for (mib, g1, serial) in [
            (64, 53395328, 36239360),
            (256, 252645376, 178186944),
            (1024, 1061146432, 715849088),
        ] {
            for (processors, accepted) in [(4, g1), (1, serial)] {
                let host = Host {
                    memory: 128 * GIB,
                    address_space: None,
                    processors,
                };
                let limit = largest_array(Some(mib * MIB), &host);
                assert!((accepted..accepted + 9 * MIB).contains(&limit), "{mib} MiB");
            }
        }
    }

    #[test]
    fn words_must_fit_the_heap() {
        // 4^-1 words come from a negative CONTEXT_SIZE, which fails later.
        for length in [-1, 1, 7] {
            assert_eq!(reserve_words(length, 125.0), Ok(()));
        }
        // More than 128 GiB, and no default heap exceeds 32 GiB.
        for (length, message) in [
            (15, "Java heap space"),
            (i32::MAX - 2, "Java heap space"),
            (i32::MAX, "Requested array size exceeds VM limit"),
        ] {
            assert_eq!(
                reserve_words(length, 128.0).unwrap_err().to_string(),
                format!("java.lang.OutOfMemoryError: {message}")
            );
        }
    }

    #[test]
    fn processor_lists() {
        assert_eq!(count_processors("0-3,8,10-11"), Some(7));
        assert_eq!(count_processors(""), None);
    }
}
