//! Regular-file input validation before touching BGZF streams.
//!
//! A path is first located with `O_PATH` (which follows symbolic links without
//! opening FIFOs or device nodes), verified to resolve outside `/dev` (except
//! regular files under `/dev/shm`), `/proc`, and `/sys`, and then opened for
//! reading through that same file descriptor so no other file can be swapped in.

use std::fs::{File, OpenOptions};
use std::io::{self, Read};
use std::os::fd::AsRawFd;
use std::os::unix::fs::{MetadataExt, OpenOptionsExt};
use std::path::{Component, Path, PathBuf};

/// `CramHeader.MAGIC`: what `SamStreams.isCRAMFile` compares the first bytes with.
const CRAM_MAGIC: [u8; 4] = *b"CRAM";

/// Directories whose entries are never plain file inputs.
const SPECIAL_ROOTS: [&str; 3] = ["/dev", "/proc", "/sys"];

// open(2) flags, the same on x86_64 and aarch64 Linux; std adds O_CLOEXEC.
const O_NONBLOCK: i32 = 0o4000;
const O_NOATIME: i32 = 0o1_000_000;
const O_PATH: i32 = 0o10_000_000;

/// Links followed before giving up, as the kernel does.
const MAX_LINKS: usize = 40;

fn is_special_root(p: &Path) -> bool {
    SPECIAL_ROOTS.iter().any(|r| p.starts_with(r)) && !p.starts_with("/dev/shm")
}

/// Opens a path with `O_PATH`: links are followed, the file itself is not opened.
fn locate(p: &Path) -> io::Result<File> {
    OpenOptions::new().read(true).custom_flags(O_PATH).open(p)
}

fn fd_path(f: &File) -> PathBuf {
    PathBuf::from(format!("/proc/self/fd/{}", f.as_raw_fd()))
}

fn unknown(e: io::Error) -> String {
    format!("cannot be examined: {e}")
}

/// Follow links one component at a time. Ordinary shared-memory files
/// remain subject to the regular-file and file-identity checks below.
/// Return the path without links, or None if a step does not exist.
fn resolve(p: &Path, cwd: Option<&Path>) -> Result<Option<PathBuf>, String> {
    let absolute = match cwd {
        _ if p.is_absolute() => p.to_path_buf(),
        Some(d) if d.is_absolute() => d.join(p),
        _ => return Err("is relative to an unknown directory".to_string()),
    };
    let steps = |p: &Path| -> Vec<PathBuf> {
        p.components()
            .rev()
            .filter(|c| !matches!(c, Component::RootDir | Component::CurDir))
            .map(|c| PathBuf::from(c.as_os_str()))
            .collect()
    };
    let mut todo = steps(&absolute); // the next step is the last
    let mut at = PathBuf::from("/");
    let mut links = 0;
    while let Some(step) = todo.pop() {
        if step.as_os_str() == ".." {
            at.pop();
            continue;
        }
        let next = at.join(&step);
        // Permit the /dev component only on the way to /dev/shm. Check
        // again after every link and parent component, including escapes.
        let entering_shm =
            next == Path::new("/dev") && todo.last().is_some_and(|c| c == Path::new("shm"));
        if !entering_shm && is_special_root(&next) {
            return Err(format!("leads to {}", next.display()));
        }
        let m = match std::fs::symlink_metadata(&next) {
            Ok(m) => m,
            Err(e) if e.kind() == io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(unknown(e)),
        };
        if !m.is_symlink() {
            at = next;
            continue;
        }
        links += 1;
        if links > MAX_LINKS {
            return Err("has too many links".to_string());
        }
        let target = std::fs::read_link(&next).map_err(unknown)?;
        if target.is_absolute() {
            at = PathBuf::from("/");
        }
        todo.extend(steps(&target));
    }
    Ok(Some(at))
}

/// Refuses a located file unless it is a regular file and the one that [`resolve`] found.
fn regular(f: &File, resolved: &Path) -> Result<(), String> {
    if !f.metadata().map_err(unknown)?.is_file() {
        return Err("is not a regular file".to_string());
    }
    if std::fs::read_link(fd_path(f)).map_err(unknown)? != resolved {
        return Err("changed while it was examined".to_string());
    }
    Ok(())
}

/// Opens a located regular file for reading, as that same file.
fn open_located(f: &File) -> Result<File, String> {
    let open = |flags: i32| {
        OpenOptions::new()
            .read(true)
            .custom_flags(O_NONBLOCK | flags)
            .open(fd_path(f))
    };
    // O_NOATIME is refused (EPERM) for a file of another user
    let r = match open(O_NOATIME) {
        Err(e) if e.kind() == io::ErrorKind::PermissionDenied => open(0),
        r => r,
    };
    let r = r.map_err(|e| format!("cannot be opened: {e}"))?;
    let (a, b) = match (f.metadata(), r.metadata()) {
        (Ok(a), Ok(b)) => (a, b),
        _ => return Err("cannot be examined".to_string()),
    };
    if !b.is_file() {
        return Err("changed while it was examined".to_string());
    }
    if (a.dev(), a.ino()) != (b.dev(), b.ino()) {
        return Err("changed while it was examined (different inode)".to_string());
    }
    Ok(r)
}

/// Validates that `p` resolves to a readable regular file (and optionally is not CRAM).
pub fn check_input(p: &Path, cwd: Option<&Path>, cram: bool) -> Result<(), String> {
    let Some(resolved) = resolve(p, cwd)? else {
        return Err("does not exist".to_string());
    };
    let located = locate(p).map_err(unknown)?;
    regular(&located, &resolved)?;
    let f = open_located(&located)?;
    if cram {
        let mut head = Vec::with_capacity(CRAM_MAGIC.len());
        (&f).take(CRAM_MAGIC.len() as u64)
            .read_to_end(&mut head)
            .map_err(|e| format!("cannot be read: {e}"))?;
        if head == CRAM_MAGIC {
            return Err("is CRAM".to_string());
        }
    }
    Ok(())
}

#[cfg(test)]
#[test]
fn sharing_memory_does_not_open_device_paths() {
    for name in [
        "/dev",
        "/dev/null",
        "/dev/shmX",
        "/dev/shm/../null",
        "/proc/self",
        "/sys",
    ] {
        assert!(resolve(Path::new(name), None).is_err(), "{name}");
    }
    assert_eq!(
        resolve(Path::new("/dev/shm/rupicard-nonexistent-sample.bam"), None),
        Ok(None)
    );
    assert_eq!(
        resolve(
            Path::new("rupicard-nonexistent-sample.bam"),
            Some(Path::new("/dev/shm"))
        ),
        Ok(None)
    );
}

#[cfg(test)]
#[test]
fn follow_links_under_shm_but_recheck_the_target() {
    let shm = Path::new("/dev/shm");
    if !shm.is_dir() {
        return;
    }
    let dir = shm.join(format!("rupicard-shm-test-{}", std::process::id()));
    std::fs::create_dir(&dir).unwrap();
    let link = dir.join("link");
    std::os::unix::fs::symlink("/dev/null", &link).unwrap();
    let result = resolve(&link, None);
    std::fs::remove_file(link).unwrap();
    std::fs::remove_dir(dir).unwrap();
    assert!(result.is_err());
}
