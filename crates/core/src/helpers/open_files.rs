//! The number of files that this process can have open.
//!
//! A JVM raises its limit to the hard limit when it starts (the documented option
//! `MaxFDLimit`, which is on by default). Picard relies on this: a command can need
//! one open file for each sequencing cycle and each thread.
use rustix::process::{Resource, Rlimit, getrlimit, setrlimit};

// Equivalence: EQP-OPEN-FILES
/// Raise the limit as a JVM does. If the system refuses, the limit stays.
pub fn raise_limit() {
    let Rlimit { current, maximum } = getrlimit(Resource::Nofile);
    if current != maximum {
        let current = maximum;
        let _ = setrlimit(Resource::Nofile, Rlimit { current, maximum });
    }
}

// Equivalence: EQP-OPEN-FILES
/// How many more files can be open, less a few that nobody accounts for.
pub fn available() -> usize {
    const SPARE: usize = 8;
    let Some(limit) = getrlimit(Resource::Nofile).current else {
        return usize::MAX;
    };
    // Without this directory, assume a number that is larger than usual.
    let open = std::fs::read_dir("/dev/fd").map_or(64, Iterator::count);
    usize::try_from(limit)
        .unwrap_or(usize::MAX)
        .saturating_sub(open + SPARE)
}

// Equivalence: EQP-OPEN-FILES
/// The number of workers, at most `wanted`, that can each have `files` files open.
/// It is at least one, which fails like Picard with one thread if that is too much.
pub fn workers(wanted: usize, files: usize) -> usize {
    wanted.min(available() / files.max(1)).max(1)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn workers_share_the_limit() {
        // Other tests open files at the same time, so there are only bounds.
        raise_limit();
        let limit = getrlimit(Resource::Nofile);
        assert_eq!(limit.current, limit.maximum);
        assert_eq!(workers(1, usize::MAX), 1);
        assert_eq!(workers(8, usize::MAX), 1);
        assert_eq!(workers(8, 0), 8);
        if let Some(limit) = limit.current {
            let half = limit as usize / 2;
            assert!(available() < limit as usize);
            assert_eq!(workers(8, half), 1);
        }
    }
}
