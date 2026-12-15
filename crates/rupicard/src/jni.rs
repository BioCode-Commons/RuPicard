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
//! 5. `ExceptionClear` (17), when `Boot.call` raised although it never should;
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
    let Some(jvm) = Jvm::new(env, class) else {
        // NoSuchMethodError is pending: the JVM raises it from Boot.run().
        return 0;
    };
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
    /// Looks up `Boot.call`. None when it is missing, with the Java error left
    /// pending.
    fn new(env: Env, class: Obj) -> Option<Jvm> {
        // SAFETY: `env` is the JNIEnv the JVM passed to the native method on
        // this thread and `class` the class of that method (a valid local
        // reference for its duration); name and signature are NUL-terminated
        // modified-UTF-8 constants.
        let call = unsafe {
            ((**env).get_static_method_id)(env, class, CALL_NAME.as_ptr(), CALL_SIG.as_ptr())
        };
        if call.is_null() {
            return None;
        }
        Some(Jvm {
            env,
            class,
            call,
            req: Vec::new(),
            failed: None,
        })
    }

    /// True when a Java exception is pending.
    fn raised(&self) -> bool {
        // SAFETY: `self.env` is this thread's JNIEnv (see `Jvm`);
        // ExceptionCheck may be called with an exception pending.
        let pending = unsafe { ((**self.env).exception_check)(self.env) };
        pending != 0
    }

    /// Clears the pending exception and refuses every later call.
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
