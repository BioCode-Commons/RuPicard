//! The launcher's entry point: `target/release/rupicard` (P0-LAUNCH, L30).
//!
//! This is the one file of the workspace allowed `unsafe` (lead ruling L30,
//! user-approved; docs/SCOPE.md names it, and scripts/deps_check.py and
//! scripts/build_check.py allow it by this exact path). Why it is needed: std's
//! runtime start-up (`lang_start`, run before an ordinary `main`) sets SIGPIPE
//! to ignored and reopens closed descriptors 0-2 on /dev/null, and
//! `std::process::Command::exec` resets SIGPIPE and the signal mask. The stock
//! route must hand java exactly the state the launcher was started with, so
//! this file is `#![no_main]` (glibc calls the C `main` below directly; std's
//! start-up never runs) and execs java with a raw `execve` and the process's
//! original environment pointer.
//!
//! Its unsafe operations, the complete list (a gate check refuses any other):
//! 1. `#[unsafe(no_mangle)]` on the C entry point `main`;
//! 2. the `unsafe extern "C"` declaration of `execve` (unistd.h);
//! 3. reading `argv[i]` (i < argc) and `envp[i]` (up to its NULL) as C strings;
//! 4. the `execve` call.
//!
//! Everything else (the decision, printing, the refusal record) is safe code
//! in `rupicard::launch`, which never touches signals and never reopens a
//! descriptor; it is handed copies of the arguments and environment.
#![no_main]
#![allow(unsafe_code)]

use std::ffi::{CStr, CString, OsString, c_char, c_int};
use std::os::unix::ffi::{OsStrExt, OsStringExt};

use rupicard::launch::{self, Outcome};

// SAFETY: this is execve's C signature (unistd.h: int execve(const char
// *pathname, char *const argv[], char *const envp[])); glibc defines it.
unsafe extern "C" {
    fn execve(path: *const c_char, argv: *const *const c_char, envp: *const *const c_char)
    -> c_int;
}

/// A NULL-terminated array of C strings, copied into owned memory.
fn c_strings(ptrs: impl Iterator<Item = *const c_char>) -> Vec<Vec<u8>> {
    ptrs.map(|p| {
        // SAFETY: every pointer comes from the argv or envp array the C runtime
        // passed to `main`: each is a valid NUL-terminated string that lives
        // for the whole process, and is read once here and copied.
        unsafe { CStr::from_ptr(p) }.to_bytes().to_vec()
    })
    .collect()
}

/// The C entry point (glibc's `__libc_start_main` calls it; std's start-up
/// does not run). Returns the exit status, or does not return (exec).
// SAFETY: exporting `main` unmangled is what makes this the program's entry
// point; no other symbol of the program is named `main` (`#![no_main]`).
#[unsafe(no_mangle)]
extern "C" fn main(argc: c_int, argv: *const *const c_char, envp: *const *const c_char) -> c_int {
    let n = usize::try_from(argc).unwrap_or(0);
    let args = c_strings((0..n).map(|i| {
        // SAFETY: the C runtime guarantees argv has argc valid entries
        // (followed by NULL); i < argc.
        unsafe { *argv.add(i) }
    }));
    let mut env_ptrs = Vec::new();
    if !envp.is_null() {
        let mut i = 0;
        loop {
            // SAFETY: envp is the NULL-terminated environment array the C
            // runtime passed to `main`; reading stops at its NULL.
            let p = unsafe { *envp.add(i) };
            if p.is_null() {
                break;
            }
            env_ptrs.push(p);
            i += 1;
        }
    }
    let env = c_strings(env_ptrs.into_iter());
    let args: Vec<OsString> = args.into_iter().skip(1).map(OsString::from_vec).collect();
    match launch::run(&args, &env, launch::closed_std_fds()) {
        Outcome::Exit(code) => code,
        Outcome::Exec { path, argv: words } => {
            // Arguments come from C strings or the pins (TOML strings without
            // NUL), so none contains an interior NUL.
            let Ok(c_path) = CString::new(path.as_os_str().as_bytes()) else {
                return launch::EXIT_INTERNAL;
            };
            let c_words: Vec<CString> = words
                .iter()
                .filter_map(|w| CString::new(w.as_bytes()).ok())
                .collect();
            if c_words.len() != words.len() {
                return launch::EXIT_INTERNAL;
            }
            let mut c_argv: Vec<*const c_char> = c_words.iter().map(|w| w.as_ptr()).collect();
            c_argv.push(std::ptr::null());
            // SAFETY: c_path and every c_argv entry are NUL-terminated strings
            // owned by c_path and c_words, alive across the call; c_argv ends
            // with NULL; envp is the process's own environment array, passed on
            // unchanged. execve returns only on failure.
            unsafe { execve(c_path.as_ptr(), c_argv.as_ptr(), envp) };
            launch::exec_failed(&path, std::io::Error::last_os_error())
        }
    }
}
