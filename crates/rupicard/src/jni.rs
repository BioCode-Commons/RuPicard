//! The core library's JNI entry (lead ruling L34, user-approved; docs/BOUNDARY.md).
//!
//! `Boot.main` loads this library with `System.load` and calls its one native
//! method, `private static native long run()`. This file is that method and
//! the transport under it: every call the core makes into Java goes through
//! `Boot.call(int, int, long, ByteBuffer, ByteBuffer)` on the thread that
//! entered `run`. Java never calls Rust. The rest of the core sees only the
//! safe [`Transport`] trait, byte slices and handles.
//!
//! This is one of the workspace's two files allowed `unsafe` (the other is
//! `src/bin/rupicard.rs`, L30). The gate (scripts/deps_check.py) enforces it by
//! exact path and by this exact list of sites, each under a `// SAFETY:`
//! comment:
//!
//! 1. `#[unsafe(no_mangle)]` on the export `Java_org_rupicard_boot_Boot_run`;
//! 2. `GetStaticMethodID` (function-table index 113), for `Boot.call`;
//! 3. `CallStaticLongMethodA` (134), the call itself;
//! 4. `ExceptionCheck` (228), after every call that can raise;
//! 5. `ExceptionClear` (17), when `Boot.call` is missing, raised although it
//!    never should, or a buffer could not be made: the transport then closes;
//! 6. `NewDirectByteBuffer` (229), over memory this file owns;
//! 7. `DeleteLocalRef` (23), for those buffers after each call.
//!
//! The function table is written by hand from the public JNI specification's
//! table of function indices; no JNI header or JDK source is used, and the
//! library does not link libjvm (the JVM hands over the `JNIEnv`).

#![allow(unsafe_code)]

use crate::launch::EXIT_INTERNAL;
use crate::native::{self, Outcome};
use rupicard_boundary::channel::Transport;
use std::ffi::{CStr, c_char, c_void};
use std::mem::{offset_of, size_of};
use std::panic::{AssertUnwindSafe, catch_unwind};

/// A JNI reference (`jobject`, `jclass`).
type Obj = *mut c_void;
/// A `jmethodID`.
type MethodId = *mut c_void;
/// A `JNIEnv *`: a pointer to the pointer to the function table.
type Env = *mut *const Table;

/// The leading part of the JNI function table (`JNINativeInterface`), up to
/// index 229. Only the slots this file uses are typed; the others are
/// placeholders of pointer size. The layout is checked below.
///
/// The slots are typed as plain `extern "system" fn` pointers so that the
/// gate's site list names the calls rather than the types: a function can
/// only be reached by reading the table through the raw `JNIEnv`, which is
/// itself an unsafe operation, and every such read is one of the documented
/// sites, each of which calls the function it reads with valid arguments.
#[repr(C)]
struct Table {
    _slots_0_16: [*const c_void; 17],
    /// 17: `void ExceptionClear(JNIEnv *env)`.
    exception_clear: extern "system" fn(Env),
    _slots_18_22: [*const c_void; 5],
    /// 23: `void DeleteLocalRef(JNIEnv *env, jobject localRef)`.
    delete_local_ref: extern "system" fn(Env, Obj),
    _slots_24_112: [*const c_void; 89],
    /// 113: `jmethodID GetStaticMethodID(JNIEnv *env, jclass clazz, const char *name, const char *sig)`.
    get_static_method_id: extern "system" fn(Env, Obj, *const c_char, *const c_char) -> MethodId,
    _slots_114_133: [*const c_void; 20],
    /// 134: `jlong CallStaticLongMethodA(JNIEnv *env, jclass clazz, jmethodID methodID, const jvalue *args)`.
    call_static_long_method_a: extern "system" fn(Env, Obj, MethodId, *const JValue) -> i64,
    _slots_135_227: [*const c_void; 93],
    /// 228: `jboolean ExceptionCheck(JNIEnv *env)`.
    exception_check: extern "system" fn(Env) -> u8,
    /// 229: `jobject NewDirectByteBuffer(JNIEnv *env, void *address, jlong capacity)`.
    new_direct_byte_buffer: extern "system" fn(Env, *mut c_void, i64) -> Obj,
}

const SLOT: usize = size_of::<*const c_void>();
const _: () = {
    assert!(offset_of!(Table, exception_clear) == 17 * SLOT);
    assert!(offset_of!(Table, delete_local_ref) == 23 * SLOT);
    assert!(offset_of!(Table, get_static_method_id) == 113 * SLOT);
    assert!(offset_of!(Table, call_static_long_method_a) == 134 * SLOT);
    assert!(offset_of!(Table, exception_check) == 228 * SLOT);
    assert!(offset_of!(Table, new_direct_byte_buffer) == 229 * SLOT);
    assert!(size_of::<Table>() == 230 * SLOT);
};

/// A `jvalue`: the argument array of the `Call<Type>MethodA` functions.
#[repr(C)]
#[derive(Clone, Copy)]
#[allow(dead_code)] // written here, read by the JVM
union JValue {
    i: i32,
    j: i64,
    l: Obj,
}

/// Name and descriptor of the one Java method the core calls.
const CALL_NAME: &CStr = c"call";
const CALL_SIG: &CStr = c"(IIJLjava/nio/ByteBuffer;Ljava/nio/ByteBuffer;)J";

// SAFETY: the JVM calls this as the native method `Boot.run()` (a static
// method: the arguments are the JNIEnv of the calling thread and Boot's
// class). The symbol name is unique to that method, and the function's
// signature is the JNI signature of `static long run()`.
#[unsafe(no_mangle)]
#[allow(non_snake_case)] // the JNI name of Boot.run
extern "system" fn Java_org_rupicard_boot_Boot_run(env: Env, class: Obj) -> i64 {
    // A transport without Boot.call is closed from the start: the run then
    // ends as an internal error at its first call (exit 70).
    let jvm = Jvm::new(env, class);
    match catch_unwind(AssertUnwindSafe(|| native::entry(jvm))) {
        Ok(o) => o.encode(),
        // The panic message is already on stderr (the default hook).
        Err(_) => Outcome::Exit(EXIT_INTERNAL).encode(),
    }
}

/// The transport over `Boot.call`, valid on the thread that entered `run`
/// and only during that call (it holds the thread's JNIEnv and the local
/// reference to Boot's class; the raw pointers also keep it on this thread).
struct Jvm {
    env: Env,
    class: Obj,
    call: MethodId,
    /// The request, copied into memory Java may see as a ByteBuffer.
    req: Vec<u8>,
    /// Set once Java raised out of a JNI function: no further call is made.
    failed: Option<String>,
}

impl Jvm {
    /// Looks up `Boot.call`. When it is missing, the Java error is cleared and
    /// the transport is closed: every call fails without reaching the JVM.
    fn new(env: Env, class: Obj) -> Jvm {
        // SAFETY: `env` is the JNIEnv the JVM passed to the native method on
        // this thread and `class` the class of that method (a valid local
        // reference for its duration); name and signature are NUL-terminated
        // modified-UTF-8 constants.
        let call = unsafe {
            ((**env).get_static_method_id)(env, class, CALL_NAME.as_ptr(), CALL_SIG.as_ptr())
        };
        let mut jvm = Jvm {
            env,
            class,
            call,
            req: Vec::new(),
            failed: None,
        };
        if call.is_null() {
            jvm.fail(format!(
                "Boot has no static method {}{} (a boot jar failure)",
                CALL_NAME.to_string_lossy(),
                CALL_SIG.to_string_lossy()
            ));
        }
        jvm
    }

    /// True when a Java exception is pending.
    fn raised(&self) -> bool {
        // SAFETY: `self.env` is this thread's JNIEnv (see `Jvm`);
        // ExceptionCheck may be called with an exception pending.
        let pending = unsafe { ((**self.env).exception_check)(self.env) };
        pending != 0
    }

    /// Clears the pending exception, if any, and refuses every later call.
    fn fail(&mut self, msg: String) -> String {
        // SAFETY: `self.env` is this thread's JNIEnv; ExceptionClear may be
        // called with an exception pending.
        unsafe { ((**self.env).exception_clear)(self.env) };
        self.failed = Some(msg.clone());
        msg
    }

    /// A direct ByteBuffer over `len` bytes at `at`; null when Java raised.
    fn buffer(&self, at: *mut u8, len: usize) -> Obj {
        let Ok(cap) = i64::try_from(len) else {
            return std::ptr::null_mut();
        };
        // SAFETY: `self.env` is this thread's JNIEnv. The memory at `at` is
        // `len` bytes of a Rust allocation that the caller holds mutably for
        // the whole Java call and that outlives the buffer's use: the buffer's
        // local reference is deleted before the caller releases the memory,
        // and Boot.call keeps no reference to its buffers after it returns.
        unsafe { ((**self.env).new_direct_byte_buffer)(self.env, at.cast(), cap) }
    }

    /// Deletes a local reference made by [`Jvm::buffer`].
    fn delete(&self, r: Obj) {
        if !r.is_null() {
            // SAFETY: `self.env` is this thread's JNIEnv and `r` a local
            // reference it made in this native frame, deleted once;
            // DeleteLocalRef may be called with an exception pending.
            unsafe { ((**self.env).delete_local_ref)(self.env, r) };
        }
    }
}

impl Transport for Jvm {
    fn call(
        &mut self,
        service: u8,
        op: u8,
        handle: i64,
        req: &[u8],
        resp: &mut [u8],
    ) -> Result<i64, String> {
        if let Some(m) = &self.failed {
            return Err(format!("the JVM transport is closed: {m}"));
        }
        self.req.clear();
        self.req.extend_from_slice(req);
        let (at, len) = (self.req.as_mut_ptr(), self.req.len());
        let rb = self.buffer(at, len);
        let sb = if rb.is_null() {
            std::ptr::null_mut()
        } else {
            self.buffer(resp.as_mut_ptr(), resp.len())
        };
        if rb.is_null() || sb.is_null() {
            self.delete(rb);
            let pending = self.raised();
            let msg = format!(
                "NewDirectByteBuffer failed for a {}-byte request or a {}-byte response",
                req.len(),
                resp.len()
            );
            return Err(if pending {
                self.fail(msg)
            } else {
                self.failed = Some(msg.clone());
                msg
            });
        }
        let args = [
            JValue {
                i: i32::from(service),
            },
            JValue { i: i32::from(op) },
            JValue { j: handle },
            JValue { l: rb },
            JValue { l: sb },
        ];
        // SAFETY: `self.env` is this thread's JNIEnv, `self.class` Boot's
        // class and `self.call` its static method
        // `call(IIJLjava/nio/ByteBuffer;Ljava/nio/ByteBuffer;)J`, looked up on
        // that class; `args` holds exactly its five arguments in order (two
        // ints, a long, two direct ByteBuffers made above) and lives across
        // the call. No exception is pending: every earlier one was cleared.
        let word = unsafe {
            ((**self.env).call_static_long_method_a)(self.env, self.class, self.call, args.as_ptr())
        };
        let threw = self.raised();
        self.delete(rb);
        self.delete(sb);
        if threw {
            return Err(self.fail(format!(
                "Boot.call raised a Throwable in {service}.{op} (a boot jar failure)"
            )));
        }
        Ok(word)
    }
}

#[cfg(test)]
mod tests {
    //! The fail-closed paths over a fake JNIEnv: a function table of safe
    //! fakes that log every call and simulate a missing `Boot.call`, a
    //! raising call and a failed buffer. No JVM, no unsafe code.

    use super::*;
    use std::cell::RefCell;
    use std::ptr::NonNull;

    #[derive(Default)]
    struct Fake {
        log: Vec<&'static str>,
        pending: bool,
        no_method: bool,
        raise: bool,
        fail_buffer: Option<usize>,
        buffers: usize,
        word: i64,
    }

    thread_local! {
        static FAKE: RefCell<Fake> = RefCell::new(Fake::default());
    }

    fn with<R>(f: impl FnOnce(&mut Fake) -> R) -> R {
        FAKE.with(|x| f(&mut x.borrow_mut()))
    }

    fn some() -> *mut c_void {
        NonNull::<c_void>::dangling().as_ptr()
    }

    // The fakes never panic (a panic cannot leave an extern "system" fn):
    // a call made while an exception is pending is logged instead.
    fn note(f: &mut Fake, name: &'static str, allowed_pending: bool) {
        if f.pending && !allowed_pending {
            f.log.push("CALLED-WITH-PENDING-EXCEPTION");
        }
        f.log.push(name);
    }

    extern "system" fn exception_clear(_: Env) {
        with(|f| {
            note(f, "ExceptionClear", true);
            f.pending = false;
        });
    }
    extern "system" fn delete_local_ref(_: Env, _: Obj) {
        with(|f| note(f, "DeleteLocalRef", true));
    }
    extern "system" fn get_static_method_id(
        _: Env,
        _: Obj,
        _: *const c_char,
        _: *const c_char,
    ) -> MethodId {
        with(|f| {
            note(f, "GetStaticMethodID", false);
            if f.no_method {
                f.pending = true;
                std::ptr::null_mut()
            } else {
                some()
            }
        })
    }
    extern "system" fn call_static_long_method_a(
        _: Env,
        _: Obj,
        m: MethodId,
        _: *const JValue,
    ) -> i64 {
        with(|f| {
            note(f, "CallStaticLongMethodA", false);
            if m.is_null() {
                f.log.push("CALLED-WITH-NULL-METHOD");
            }
            if f.raise {
                f.pending = true;
                0
            } else {
                f.word
            }
        })
    }
    extern "system" fn exception_check(_: Env) -> u8 {
        with(|f| {
            note(f, "ExceptionCheck", true);
            u8::from(f.pending)
        })
    }
    extern "system" fn new_direct_byte_buffer(_: Env, _: *mut c_void, _: i64) -> Obj {
        with(|f| {
            note(f, "NewDirectByteBuffer", false);
            let i = f.buffers;
            f.buffers += 1;
            if f.fail_buffer == Some(i) {
                f.pending = true;
                std::ptr::null_mut()
            } else {
                some()
            }
        })
    }

    fn table() -> Table {
        Table {
            _slots_0_16: [std::ptr::null(); 17],
            exception_clear,
            _slots_18_22: [std::ptr::null(); 5],
            delete_local_ref,
            _slots_24_112: [std::ptr::null(); 89],
            get_static_method_id,
            _slots_114_133: [std::ptr::null(); 20],
            call_static_long_method_a,
            _slots_135_227: [std::ptr::null(); 93],
            exception_check,
            new_direct_byte_buffer,
        }
    }

    /// Sets up the fake, makes the transport, calls it twice; returns the two
    /// results and the JNI log.
    fn twice(fake: Fake) -> (Result<i64, String>, Result<i64, String>, Vec<&'static str>) {
        with(|f| *f = fake);
        let t = table();
        let mut tp: *const Table = &t;
        let env: Env = &mut tp;
        let mut jvm = Jvm::new(env, some());
        let mut resp = vec![0u8; 64];
        let a = jvm.call(0, 1, 0, &[0, 0, 0, 0], &mut resp);
        let b = jvm.call(0, 2, 0, &[0, 0, 0, 0], &mut resp);
        (a, b, with(|f| std::mem::take(&mut f.log)))
    }

    const CALL: [&str; 6] = [
        "NewDirectByteBuffer",
        "NewDirectByteBuffer",
        "CallStaticLongMethodA",
        "ExceptionCheck",
        "DeleteLocalRef",
        "DeleteLocalRef",
    ];

    #[test]
    fn control_a_working_jvm_answers_every_call() {
        let (a, b, log) = twice(Fake {
            word: 0x42,
            ..Fake::default()
        });
        assert_eq!((a, b), (Ok(0x42), Ok(0x42)));
        let mut want = vec!["GetStaticMethodID"];
        want.extend(CALL);
        want.extend(CALL);
        assert_eq!(log, want);
    }

    #[test]
    fn a_missing_boot_call_closes_the_transport_before_any_call() {
        let (a, b, log) = twice(Fake {
            no_method: true,
            ..Fake::default()
        });
        let a = a.unwrap_err();
        assert!(
            a.contains(
                "Boot has no static method call(IIJLjava/nio/ByteBuffer;Ljava/nio/ByteBuffer;)J"
            ),
            "{a}"
        );
        assert!(b.unwrap_err().contains("the JVM transport is closed"));
        assert_eq!(log, ["GetStaticMethodID", "ExceptionClear"]);
    }

    #[test]
    fn a_raising_boot_call_is_cleared_and_closes_the_transport() {
        let (a, b, log) = twice(Fake {
            raise: true,
            ..Fake::default()
        });
        assert!(
            a.unwrap_err()
                .contains("Boot.call raised a Throwable in 0.1 (a boot jar failure)")
        );
        assert!(b.unwrap_err().contains("the JVM transport is closed"));
        let mut want = vec!["GetStaticMethodID"];
        want.extend(CALL);
        want.push("ExceptionClear");
        assert_eq!(log, want);
    }

    #[test]
    fn a_failed_buffer_is_cleared_and_closes_the_transport() {
        // the response buffer (the second) fails: the request buffer is deleted
        let (a, b, log) = twice(Fake {
            fail_buffer: Some(1),
            ..Fake::default()
        });
        assert!(a.unwrap_err().contains("NewDirectByteBuffer failed"));
        assert!(b.unwrap_err().contains("the JVM transport is closed"));
        assert_eq!(
            log,
            [
                "GetStaticMethodID",
                "NewDirectByteBuffer",
                "NewDirectByteBuffer",
                "DeleteLocalRef",
                "ExceptionCheck",
                "ExceptionClear"
            ]
        );
        // the request buffer (the first) fails: the response buffer is never made
        let (a, _, log) = twice(Fake {
            fail_buffer: Some(0),
            ..Fake::default()
        });
        assert!(a.unwrap_err().contains("NewDirectByteBuffer failed"));
        assert_eq!(
            log,
            [
                "GetStaticMethodID",
                "NewDirectByteBuffer",
                "ExceptionCheck",
                "ExceptionClear"
            ]
        );
    }

    /// The three failures; a buffer fails as the request's and the response's.
    fn failures() -> [(&'static str, Fake); 4] {
        let f = Fake::default;
        [
            (
                "no method",
                Fake {
                    no_method: true,
                    ..f()
                },
            ),
            ("raise", Fake { raise: true, ..f() }),
            (
                "request buffer",
                Fake {
                    fail_buffer: Some(0),
                    ..f()
                },
            ),
            (
                "response buffer",
                Fake {
                    fail_buffer: Some(1),
                    ..f()
                },
            ),
        ]
    }

    /// At most one attempt reached the JVM, nothing ran with an exception
    /// pending or without the method, and the exception was cleared last.
    fn closed_cleanly(name: &str, log: &[&str]) {
        assert!(
            !log.iter().any(|l| l.starts_with("CALLED-")),
            "{name}: {log:?}"
        );
        let calls = log.iter().filter(|l| **l == "CallStaticLongMethodA");
        assert!(calls.count() <= 1, "{name}: {log:?}");
        assert_eq!(log.last(), Some(&"ExceptionClear"), "{name}: {log:?}");
    }

    #[test]
    fn each_failure_ends_the_run_with_exit_70() {
        for (name, fake) in failures() {
            with(|f| *f = fake);
            let t = table();
            let mut tp: *const Table = &t;
            let env: Env = &mut tp;
            let o = Java_org_rupicard_boot_Boot_run(env, some());
            let log = with(|f| std::mem::take(&mut f.log));
            assert_eq!(o, Outcome::Exit(EXIT_INTERNAL).encode(), "{name}: {log:?}");
            closed_cleanly(name, &log);
        }
    }

    #[test]
    fn each_failure_at_the_handshake_leaves_no_file() {
        // the run is asked for a record in an empty directory, which must
        // still be empty afterwards
        let dir = std::env::temp_dir().join(format!("rupicard-jni-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut setup = native::Setup::in_process().unwrap();
        setup.env = vec![
            (
                crate::provenance::ENV_OUT.into(),
                dir.join("provenance.json").into(),
            ),
            (crate::provenance::ENV_NONCE.into(), "0".repeat(32).into()),
        ];
        for (name, fake) in failures() {
            with(|f| *f = fake);
            let t = table();
            let mut tp: *const Table = &t;
            let env: Env = &mut tp;
            let o = native::run(Jvm::new(env, some()), &setup);
            let log = with(|f| std::mem::take(&mut f.log));
            assert_eq!(o.encode(), Outcome::Exit(EXIT_INTERNAL).encode(), "{name}");
            closed_cleanly(name, &log);
            let left: Vec<_> = std::fs::read_dir(&dir)
                .unwrap()
                .map(|e| e.unwrap().file_name())
                .collect();
            assert!(left.is_empty(), "{name}: files left behind: {left:?}");
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
