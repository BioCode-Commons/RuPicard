#!/usr/bin/env python3
"""Dependency gate (D-SCOPE): `vt deps check`.

  scripts/deps_check.py [check]

Takes no options: it always checks the repository it lives in. Tests drive the
same logic through run() with fixture inputs; the gate entry point cannot.

It runs, offline and without touching the lock file,
  cargo metadata --locked --offline --all-features --format-version 1
  cargo tree --locked --offline --all-features -e all --target all
                                                      (and per-kind views)
and fails when (the sole exception is the exact private L468 graph below):
  - any crate name, dependency name or alias, library name or `links` value
    contains a denylisted token (absolute: the allowlist cannot override it);
  - a workspace member or path package is not one of the approved members in
    layout/members.tsv (package name and canonical manifest path);
  - a package comes from git, a path outside the approved members, or any
    source other than its allowlisted registry source;
  - a registry package is not allowlisted with its exact name, version,
    source and Cargo.lock checksum, or is used in a kind (normal, build, dev)
    its entry does not permit;
  - a registry package with a `links` key or a build script has no `native`
    reason in its entry;
  - a build.rs exists in the workspace (on disk or as a custom-build target)
    without a [[build_script]] entry with a reason and its sha256, or its
    literal instructions link a denylisted native library, read a response
    file, or name a crate-capable or absolute rustc-link-search directory;
  - [patch] or [replace] appears in any Cargo.toml;
  - the preflight of scripts/gate_env.py refuses the environment: compiler or
    flag overrides from the caller, any unapproved .cargo/config* in or above
    the repository, a toolchain other than the pinned one (this runs before
    the first cargo call; cargo itself then runs under env -i);
  - a workspace member declares a feature other than `default`, a non-empty
    `default`, or an optional dependency (an implicit feature): lead ruling
    L14, so the default and all-features builds are every configuration;
  - an approved member does not inherit the workspace lints with
    unsafe_code = "forbid", or is not edition 2024 (so no `extern` block can
    link a native library). The one exception (lead rulings L30 and L34,
    user-approved) is UNSAFE_PACKAGE, which must declare exactly
    UNSAFE_PACKAGE_LINTS (unsafe_code = "deny") so that its two files
    UNSAFE_FILES (UNSAFE_FILE, L30, and JNI_FILE, L34) can allow it;
  - `unsafe` (the keyword, outside comments and strings) appears in any .rs
    file of an approved member other than UNSAFE_FILES; a target root (lib,
    bin, proc-macro source) other than UNSAFE_FILE and CORE_LIB_ROOT lacks
    the inner attribute #![forbid(unsafe_code)] (in UNSAFE_PACKAGE its build
    script too); CORE_LIB_ROOT (the generated library root of UNSAFE_PACKAGE,
    L34) lacks #![deny(unsafe_code)] or #[forbid(unsafe_code)] on a module
    other than `jni`, or names unsafe_code on `mod jni`; any other file than
    UNSAFE_FILES and CORE_LIB_ROOT names unsafe_code in a lint attribute
    other than forbid; a file of UNSAFE_FILES lacks #![allow(unsafe_code)]
    (UNSAFE_FILE also #![no_main]), names unsafe_code under another level, has
    an unsafe site that is not on its documented list or more often than the
    list has it, or an unsafe site without a `// SAFETY:` comment directly
    above it;
  - a member target is not a lib or bin (or an approved build script; the
    library of UNSAFE_PACKAGE is rlib + cdylib, L34), is not
    edition 2024, or its source is not the member's generated src/lib.rs, a
    module row with a binary role, or the member's approved build.rs; a
    proc-macro target needs a `macro` row in layout/modules.tsv;
  - a [[native_lib]] entry names a denylisted library (every compression and
    format library), or has an invalid search directory;
  - cargo tree and cargo metadata disagree on the dependency graph.
"""
import hashlib
import json
import os
import re
import sys
import tomllib

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import gate_env  # noqa: E402
import rust_lex  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
ALLOWLIST = "deps-allowlist.toml"
MEMBERS = "layout/members.tsv"
MIN_REASON = 10
KINDS = ("normal", "build", "dev")

# Hard denylist (lead decision, 2026-12-15). A crate is denied when its whole
# name or any of its '-'/'_'-separated tokens is in DENY_TOKENS, or its name is
# in DENY_EXACT. Compared lower-case.
DENY_TOKENS = frozenset("""
sam bam cram vcf bcf bgzf bgzip fasta fastq fai tabix tribble htsjdk hts htslib noodles bio picard gatk
twobit bigwig
flate2 deflate libdeflate libdeflater zlib libz miniz gzip zopfli cloudflare-zlib
""".split())
DENY_EXACT = frozenset("""
libz-sys libz-ng-sys zlib-rs libz-rs-sys miniz_oxide rust-htslib rust-bio bio-types
""".split())
# Native libraries (`links` values, rustc-link-lib names, [[native_lib]]
# entries, -l flags, ELF NEEDED entries) that are never approvable: every
# general-purpose compression library and every sequencing-format library.
# A normalised name (see native_name) is refused when it is in DENY_NATIVE,
# when one of its '-', '_', '.' or '+' separated tokens is, or when it starts
# with one of DENY_NATIVE_STEMS (brotlidec, lz4hc, curl-gnutls, ...). Checked
# in addition to the crate token denylist.
DENY_NATIVE = frozenset("""
z zlib libz z-ng zlib-ng deflate libdeflate isal igzip hts htslib bgzf
lzma liblzma xz lz4 zstd bz2 bzip2 brotli brotlidec brotlienc brotlicommon snappy
lzo lzo2 minizip archive curl
""".split())
DENY_NATIVE_STEMS = ("zlib", "deflate", "libdeflate", "isal", "igzip", "hts", "bgzf", "lzma", "xz", "lz4",
                     "zstd", "bz2", "bzip2", "brotli", "snappy", "lzo", "minizip", "curl")
CRATES_IO = "registry+https://github.com/rust-lang/crates.io-index"
# A build-script instruction inside a string literal: cargo:KEY=VALUE or cargo::KEY=VALUE.
BUILD_INSTR_RE = re.compile(r"(?:^|[^\w-])rustc-([a-z-]+)=(\S*)")


# Lead ruling L30 (user-approved): the one file of the workspace allowed `unsafe`,
# named by exact path (docs/SCOPE.md), its package, and that package's lints.
UNSAFE_FILE = "crates/rupicard/src/bin/rupicard.rs"
UNSAFE_PACKAGE = "rupicard"
UNSAFE_PACKAGE_DIR = "crates/rupicard"
UNSAFE_PACKAGE_LINTS = {"rust": {"unsafe_code": "deny"}}
# The documented unsafe operations of UNSAFE_FILE (its module documentation lists
# them), as token sequences: comments and white space do not count, string
# literals appear as their bodies. Any other unsafe site fails the check.
UNSAFE_SITES = (
    "# [ unsafe ( no_mangle ) ]",
    "unsafe extern C { fn execve ( path : * const c_char , argv : * const * const c_char , "
    "envp : * const * const c_char ) -> c_int ; }",
    "unsafe { CStr :: from_ptr ( p ) }",
    "unsafe { * argv . add ( i ) }",
    "unsafe { * envp . add ( i ) }",
    "unsafe { execve ( c_path . as_ptr ( ) , c_argv . as_ptr ( ) , envp ) }",
)
# Lead ruling L34 (user-approved): the second file allowed `unsafe`, the core
# library's JNI entry, with its documented sites (its module documentation
# lists them): the export, and the JNIEnv function-table calls
# GetStaticMethodID, ExceptionCheck, ExceptionClear, NewDirectByteBuffer,
# DeleteLocalRef and CallStaticLongMethodA, each once.
JNI_FILE = "crates/rupicard/src/jni.rs"
JNI_SITES = (
    "# [ unsafe ( no_mangle ) ]",
    "unsafe { ( ( * * env ) . get_static_method_id ) ( env , class , CALL_NAME . as_ptr ( ) , "
    "CALL_SIG . as_ptr ( ) ) }",
    "unsafe { ( ( * * self . env ) . exception_check ) ( self . env ) }",
    "unsafe { ( ( * * self . env ) . exception_clear ) ( self . env ) }",
    "unsafe { ( ( * * self . env ) . new_direct_byte_buffer ) ( self . env , at . cast ( ) , cap ) }",
    "unsafe { ( ( * * self . env ) . delete_local_ref ) ( self . env , r ) }",
    "unsafe { ( ( * * self . env ) . call_static_long_method_a ) ( self . env , self . class , self . call , "
    "args . as_ptr ( ) ) }",
)
# path -> (ruling, documented sites, inner attributes the file must carry besides
# #![allow(unsafe_code)])
UNSAFE_FILES = {
    UNSAFE_FILE: ("L30", UNSAFE_SITES, ("no_main",)),
    JNI_FILE: ("L34", JNI_SITES, ()),
}
# L34: the library of UNSAFE_PACKAGE is the core library (rlib + cdylib). Its
# generated root denies unsafe code, so that the module `jni` (JNI_FILE) can
# allow it, and forbids it on every other module item.
CORE_LIB_ROOT = "crates/rupicard/src/lib.rs"
CORE_LIB_NAME = "rupicard"
CORE_LIB_CRATE_TYPES = ["rlib", "cdylib"]
JNI_MODULE = "jni"
ALLOWED_TEXT = "%s (L30) and %s (L34)" % (UNSAFE_FILE, JNI_FILE)


def unsafe_sites(src):
    """(first line, token text) of every unsafe site of a tokenized file: an
    #[unsafe(...)] attribute, an unsafe block, an unsafe extern block, or any
    other use of the keyword (unsafe fn, impl, trait: never documented)."""
    out = []
    toks = src.toks
    for i, t in enumerate(toks):
        if not src.is_kw(i, "unsafe"):
            continue
        if src.is_p(i - 1, "[") and src.is_p(i - 2, "#"):
            a, b = i - 2, src.match.get(i - 1, i)
        elif src.is_p(i + 1, "{"):
            a, b = i, src.match[i + 1]
        elif src.is_kw(i + 1, "extern"):
            j = i + 1
            while j < len(toks) and not src.is_p(j, "{"):
                j += 1
            a, b = i, src.match.get(j, j)
        else:
            a, b = i, min(i + 1, len(toks) - 1)
        out.append((toks[a].line, " ".join(x.value for x in toks[a:b + 1])))
    return out


def has_inner_attr(src, name, arg):
    """True if the file has the top-level inner attribute #![name(arg)] (or #![name] for arg None)."""
    for i in src.top_level():
        if src.is_p(i, "#") and src.is_p(i + 1, "!") and src.is_p(i + 2, "[") and src.is_id(i + 3, name):
            if arg is None:
                if src.is_p(i + 4, "]"):
                    return True
            elif src.is_p(i + 4, "(") and src.is_id(i + 5, arg) and src.is_p(i + 6, ")") and src.is_p(i + 7, "]"):
                return True
    return False


def lint_attr_levels(src):
    """Lint levels (allow, warn, deny, forbid, expect) under which the file names unsafe_code."""
    levels = set()
    toks = src.toks
    for i, t in enumerate(toks):
        if t.kind == "ident" and t.value == "unsafe_code":
            j = i
            while j > 0 and not src.is_p(j, "("):
                j -= 1
            if src.is_id(j - 1):
                levels.add(toks[j - 1].value)
            else:
                levels.add("?")
    return levels


def core_lib_root_errors(rel, src):
    """L34: the generated library root of UNSAFE_PACKAGE denies unsafe code and
    forbids it on every module item but `jni`, which carries no unsafe_code
    attribute (its file allows it)."""
    errs = []
    if not has_inner_attr(src, "deny", "unsafe_code"):
        errs.append("%s: the core library root must carry #![deny(unsafe_code)] (L34)" % rel)
    if has_inner_attr(src, "forbid", "unsafe_code"):
        errs.append("%s: the core library root must deny, not forbid, unsafe code (L34)" % rel)
    forbid = ["forbid", "(", "unsafe_code", ")"]
    seen = False
    for m in src.mod_items():
        names = [a for a in m["attrs"] if "unsafe_code" in a]
        if m["name"] == JNI_MODULE and len(m["path"]) == 1:
            seen = True
            if names:
                errs.append("%s:%d: mod %s must carry no unsafe_code attribute (L34)" % (rel, m["line"], JNI_MODULE))
        elif forbid not in m["attrs"]:
            errs.append("%s:%d: mod %s must carry #[forbid(unsafe_code)] (L34): only %s may allow unsafe code" % (
                rel, m["line"], m["name"], JNI_FILE))
    if not seen:
        errs.append("%s: no `mod %s` for %s (L34)" % (rel, JNI_MODULE, JNI_FILE))
    return errs


def safety_commented(lines, line):
    """True if the comment lines directly above line `line` (1-based) contain `// SAFETY:`."""
    k = line - 2
    found = False
    while k >= 0 and lines[k].strip().startswith("//"):
        if lines[k].strip().startswith("// SAFETY:"):
            found = True
        k -= 1
    return found


def unsafe_errors(real_root, member_dirs, root_files):
    """The L30 and L34 checks over the sources of the approved members.
    root_files: the repository-relative sources of every lib, bin and
    proc-macro target."""
    errs = []
    for d in sorted(member_dirs):
        for dirpath, dirnames, filenames in os.walk(d):
            dirnames[:] = sorted(x for x in dirnames if x != "target")
            for fn in sorted(filenames):
                if not fn.endswith(".rs"):
                    continue
                full = os.path.join(dirpath, fn)
                rel = os.path.relpath(full, real_root)
                try:
                    with open(full, "rb") as fh:
                        text = fh.read().decode("utf-8", "replace")
                    src = rust_lex.Source(text)
                except (OSError, rust_lex.LexError) as e:
                    errs.append("%s: cannot tokenize for the unsafe check: %s" % (rel, e))
                    continue
                sites = unsafe_sites(src)
                levels = lint_attr_levels(src)
                if rel not in UNSAFE_FILES:
                    for line, _ in sites:
                        errs.append("%s:%d: `unsafe` is allowed only in %s" % (rel, line, ALLOWED_TEXT))
                    if rel == CORE_LIB_ROOT:
                        if levels - {"forbid", "deny"}:
                            errs.append("%s: names unsafe_code under %s; the core library root only denies it and "
                                        "forbids it on modules (L34)" % (rel, "/".join(sorted(levels - {"forbid", "deny"}))))
                        errs += core_lib_root_errors(rel, src)
                        continue
                    if levels - {"forbid"}:
                        errs.append("%s: names unsafe_code under %s; only forbid is allowed outside %s" % (
                            rel, "/".join(sorted(levels - {"forbid"})), ALLOWED_TEXT))
                    if rel in root_files and not has_inner_attr(src, "forbid", "unsafe_code"):
                        errs.append("%s: a target root must carry #![forbid(unsafe_code)] (L30)" % rel)
                    continue
                ruling, documented, attrs = UNSAFE_FILES[rel]
                if "no_main" in attrs and not has_inner_attr(src, "no_main", None):
                    errs.append("%s: must be #![no_main] (%s)" % (rel, ruling))
                if not has_inner_attr(src, "allow", "unsafe_code"):
                    errs.append("%s: must carry #![allow(unsafe_code)] (%s)" % (rel, ruling))
                if levels - {"allow"}:
                    errs.append("%s: names unsafe_code under %s; the file only allows it (%s)" % (
                        rel, "/".join(sorted(levels - {"allow"})), ruling))
                lines = text.split("\n")
                left = list(documented)
                for line, site in sites:
                    if site not in documented:
                        errs.append("%s:%d: unsafe site not on the documented list (%s): %s" % (
                            rel, line, ruling, site))
                    elif site not in left:
                        errs.append("%s:%d: unsafe site more often than the documented list has it (%s): %s" % (
                            rel, line, ruling, site))
                    else:
                        left.remove(site)
                    if not safety_commented(lines, line):
                        errs.append("%s:%d: unsafe site without a `// SAFETY:` comment directly above it" % (
                            rel, line))
    for rel, (ruling, _, _) in sorted(UNSAFE_FILES.items()):
        if not os.path.isfile(os.path.join(real_root, rel)):
            errs.append("%s: the file %s names does not exist" % (rel, ruling))
    return errs


def tokens(name):
    n = name.lower()
    return [t for t in re.split(r"[-_]", n) if t]


def deny_reason(name):
    n = name.lower()
    if n in DENY_EXACT or n.replace("_", "-") in DENY_EXACT or n.replace("-", "_") in DENY_EXACT:
        return "denylisted crate"
    if n in DENY_TOKENS:
        return "denylisted crate"
    for t in tokens(n):
        if t in DENY_TOKENS:
            return "denylisted token '%s'" % t
    return None


def native_name(lib):
    """Normalise a native library as it appears in `links`, rustc-link-lib,
    -l flags, file names and ELF NEEDED entries: static=z, dylib:+verbatim=libz.so.1,
    -l:libz.a, /usr/lib/libz.so.1.3 and libz.so.1 all give 'z'."""
    n = lib.strip().lower()
    if n.startswith("-l"):
        n = n[2:]
    n = n.rsplit("=", 1)[-1]  # static=z, dylib:+verbatim=libz.so.1
    if n.startswith(":"):
        n = n[1:]
    n = n.split(":")[0]  # name:rename
    n = n.rsplit("/", 1)[-1]
    n = re.sub(r"\.so(\.[0-9]+)*$", "", n)
    n = re.sub(r"\.(a|lib|dylib|dll|rlib)$", "", n)
    if n.startswith("lib") and len(n) > 3:
        n = n[3:]
    return n


def native_deny_reason(lib):
    raw = lib.strip().lower()
    n = native_name(lib)
    cands = {n, "lib" + n, raw} | set(t for t in re.split(r"[-_.+]", n) if t)
    if cands & DENY_NATIVE or n.startswith(DENY_NATIVE_STEMS):
        return "denylisted native library '%s'" % lib
    return deny_reason(n)


def link_arg_errors(where, value):
    """Words of a linker argument that link a denylisted library or read a
    response file. The value is split at whitespace and commas, as the
    compiler driver splits -Wl,...; a library name may follow -l, -l, or
    --library as the next word, or be attached (-lz, --library=z, -l:libz.a)."""
    errs = []
    words = [w for w in re.split(r"[\s,]+", value) if w]
    for i, w in enumerate(words):
        if w.startswith("@"):
            errs.append("%s: linker response file %s is not allowed" % (where, w))
            continue
        lib = None
        if w in ("-l", "--library", "-Xlinker"):
            if w != "-Xlinker" and i + 1 < len(words):
                lib = words[i + 1]
        elif w.startswith("--library="):
            lib = w.split("=", 1)[1]
        elif w.startswith("-l") or "/" in w or re.search(r"\.(so(\.[0-9]+)*|a)$", w):
            lib = w
        if lib:
            r = native_deny_reason(lib)
            if r:
                errs.append("%s: link argument %s: %s; never approvable" % (where, w if lib == w else w + " " + lib, r))
    return errs


def link_search_errors(where, value):
    """A literal rustc-link-search: crate=, dependency= and all= (and the plain
    form, which is all=) let rustc resolve Rust crates from the directory; an
    absolute literal directory cannot be the gate's target directory. The
    authoritative check is the argument audit of scripts/build_check.py."""
    kind, path = value.split("=", 1) if "=" in value else ("all", value)
    errs = []
    if kind in ("crate", "dependency", "all"):
        errs.append("%s: rustc-link-search=%s lets rustc resolve Rust crates from a build-script directory; "
                    "only native= is reviewable" % (where, value))
    if path.startswith("/"):
        errs.append("%s: rustc-link-search=%s: an absolute directory is outside the gate's target directory" % (
            where, value))
    return errs


def build_script_errors(rel, text):
    """Early warning over the literal instructions of an approved build script.
    Computed instructions escape it; the native outcome check in
    scripts/build_check.py does not depend on it."""
    try:
        src = rust_lex.Source(text)
    except rust_lex.LexError as e:
        return ["build script %s: cannot tokenize: %s" % (rel, e)]
    errs = []
    where = "build script %s" % rel
    for lit, line in src.strings():
        for part in lit.split("\\n"):
            for m in BUILD_INSTR_RE.finditer(part):
                key, value = m.group(1), m.group(2)
                w = "%s:%d" % (where, line)
                if key == "flags":
                    errs.append("%s: rustc-flags is not allowed; use reviewable rustc-link-lib lines" % w)
                elif key == "link-lib":
                    r = native_deny_reason(value) if value else None
                    if r:
                        errs.append("%s: link instruction for %s; never approvable" % (w, r))
                elif key == "link-search":
                    errs += link_search_errors(w, value)
                elif key in ("link-arg-bin",):
                    errs += link_arg_errors(w, value.split("=", 1)[1] if "=" in value else value)
                elif key.startswith("link-arg") or key == "cdylib-link-arg":
                    errs += link_arg_errors(w, value)
    return errs


# ----------------------------------------------------------------------------- inputs

def load_allowlist(path):
    errs, crates, scripts = [], {}, {}
    try:
        with open(path, "rb") as f:
            data = tomllib.load(f)
    except (OSError, tomllib.TOMLDecodeError) as e:
        return {}, {}, ["cannot read allowlist %s: %s" % (path, e)]
    for k in data:
        if k not in ("crate", "build_script", "native_lib"):
            errs.append("allowlist: unknown top-level key '%s'" % k)
    lst = data.get("crate", [])
    if not isinstance(lst, list):
        return {}, {}, errs + ["allowlist: 'crate' must be an array of tables"]
    for i, e in enumerate(lst, 1):
        if not isinstance(e, dict):
            errs.append("allowlist entry %d: not a table" % i)
            continue
        name = e.get("name")
        if not isinstance(name, str) or not name.strip():
            errs.append("allowlist entry %d: missing name" % i)
            continue
        where = "allowlist entry '%s'" % name
        for k in e:
            if k not in ("name", "version", "source", "checksum", "kinds", "reason", "native"):
                errs.append("%s: unknown key '%s'" % (where, k))
        reason = e.get("reason")
        if not isinstance(reason, str) or len(reason.strip()) < MIN_REASON:
            errs.append("%s: no written reason (need at least %d characters)" % (where, MIN_REASON))
        if not isinstance(e.get("version"), str) or not e["version"]:
            errs.append("%s: needs an exact version" % where)
        src = e.get("source")
        if not isinstance(src, str) or not src.startswith("registry+"):
            errs.append("%s: needs a registry source string (git and path sources are never allowlisted)" % where)
        ck = e.get("checksum")
        if not isinstance(ck, str) or not re.fullmatch(r"[0-9a-f]{64}", ck):
            errs.append("%s: needs the Cargo.lock checksum (64 hex digits)" % where)
        kinds = e.get("kinds")
        if (not isinstance(kinds, list) or not kinds or any(k not in KINDS for k in kinds)
                or len(set(kinds)) != len(kinds)):
            errs.append("%s: kinds must be a nonempty list drawn from %s" % (where, ", ".join(KINDS)))
        if "native" in e and (not isinstance(e["native"], str) or len(e["native"].strip()) < MIN_REASON):
            errs.append("%s: native needs a written reason (at least %d characters)" % (where, MIN_REASON))
        r = deny_reason(name)
        if r:
            errs.append("%s: refused, %s" % (where, r))
        key = (name, e.get("version"))
        if key in crates:
            errs.append("%s: duplicate" % where)
        crates[key] = e
    lst = data.get("build_script", [])
    if not isinstance(lst, list):
        return crates, {}, errs + ["allowlist: 'build_script' must be an array of tables"]
    for i, e in enumerate(lst, 1):
        if not isinstance(e, dict) or not isinstance(e.get("path"), str):
            errs.append("allowlist build_script %d: needs a path" % i)
            continue
        where = "allowlist build_script '%s'" % e["path"]
        for k in e:
            if k not in ("path", "sha256", "reason", "native"):
                errs.append("%s: unknown key '%s'" % (where, k))
        if not isinstance(e.get("reason"), str) or len(e["reason"].strip()) < MIN_REASON:
            errs.append("%s: no written reason (need at least %d characters)" % (where, MIN_REASON))
        if not isinstance(e.get("sha256"), str) or not re.fullmatch(r"[0-9a-f]{64}", e["sha256"]):
            errs.append("%s: needs the sha256 of the file" % where)
        if "native" in e and (not isinstance(e["native"], str) or len(e["native"].strip()) < MIN_REASON):
            errs.append("%s: native needs a written reason (at least %d characters)" % (where, MIN_REASON))
        if e["path"] in scripts:
            errs.append("%s: duplicate" % where)
        scripts[e["path"]] = e
    return crates, scripts, errs


def load_native_libs(path):
    """[[native_lib]] entries: native libraries the lead approved beyond the
    base list of scripts/build_check.py (name, reason). Returns (names, errors)."""
    names, _, errs = load_native_entries(path)
    return names, errs


def load_native_entries(path):
    """[[native_lib]] entries with their optional `search` directory: an
    absolute, canonical directory that build scripts may pass to rustc as
    `-L native=<dir>` (S0A's JVM library directory). Only the native= kind
    is accepted there (scripts/build_check.py). Returns (names, dirs, errors)."""
    try:
        with open(path, "rb") as f:
            data = tomllib.load(f)
    except (OSError, tomllib.TOMLDecodeError) as e:
        return set(), set(), ["cannot read allowlist %s: %s" % (path, e)]
    names, dirs, errs = set(), set(), []
    lst = data.get("native_lib", [])
    if not isinstance(lst, list):
        return set(), set(), ["allowlist: 'native_lib' must be an array of tables"]
    for i, e in enumerate(lst, 1):
        if not isinstance(e, dict) or not isinstance(e.get("name"), str) or not e["name"].strip():
            errs.append("allowlist native_lib %d: needs a name" % i)
            continue
        where = "allowlist native_lib '%s'" % e["name"]
        for k in e:
            if k not in ("name", "reason", "search"):
                errs.append("%s: unknown key '%s'" % (where, k))
        if not isinstance(e.get("reason"), str) or len(e["reason"].strip()) < MIN_REASON:
            errs.append("%s: no written reason (need at least %d characters)" % (where, MIN_REASON))
        r = native_deny_reason(e["name"])
        if r:
            errs.append("%s: refused, %s" % (where, r))
            continue
        if "search" in e:
            d = e["search"]
            if (not isinstance(d, str) or not d.startswith("/") or not os.path.isdir(d)
                    or os.path.realpath(d) != os.path.normpath(d) or d != os.path.normpath(d)):
                errs.append("%s: search must be an existing absolute directory without symlinks, got %r" % (where, d))
            else:
                dirs.add(d)
        names.add(native_name(e["name"]))
    return names, dirs, errs


def load_members(root):
    """layout/members.tsv: <package name> TAB <manifest path from the repository root>."""
    errs, members = [], {}
    p = os.path.join(root, MEMBERS)
    if os.path.islink(p):
        return {}, ["%s is a symlink" % MEMBERS]
    try:
        with open(p, "rb") as f:
            text = f.read().decode("utf-8")
    except (OSError, UnicodeDecodeError) as e:
        return {}, ["cannot read %s: %s" % (MEMBERS, e)]
    real_root = os.path.realpath(root)
    for n, line in enumerate(text.split("\n"), 1):
        if not line.strip() or line.startswith("#"):
            continue
        c = line.split("\t")
        if len(c) != 2 or any(x != x.strip() or not x for x in c):
            errs.append("%s:%d: bad row" % (MEMBERS, n))
            continue
        name, rel = c
        if rel.startswith("/") or ".." in rel.split("/") or not rel.endswith("/Cargo.toml"):
            errs.append("%s:%d: manifest path must be a relative path to a Cargo.toml" % (MEMBERS, n))
            continue
        full = os.path.join(real_root, rel)
        canon = os.path.realpath(full)
        if canon != full:
            errs.append("%s:%d: %s is not canonical (symlink in the path)" % (MEMBERS, n, rel))
            continue
        if not os.path.isfile(canon):
            errs.append("%s:%d: %s does not exist" % (MEMBERS, n, rel))
        if canon in members:
            errs.append("%s:%d: duplicate manifest %s" % (MEMBERS, n, rel))
        members[canon] = name
    if not members and not errs:
        errs.append("%s lists no members" % MEMBERS)
    return members, errs


def walk_manifests_and_build_scripts(root):
    manifests, scripts = [], []
    for r, ds, fs in os.walk(root, followlinks=False):
        rel = os.path.relpath(r, root)
        if rel == ".":
            ds[:] = [d for d in ds if d not in (".git", "target")]
        ds[:] = [d for d in ds if not os.path.islink(os.path.join(r, d))]
        for f in fs:
            p = os.path.join(r, f)
            if f == "Cargo.toml":
                manifests.append(p)
            elif f == "build.rs":
                scripts.append(p)
    return sorted(manifests), sorted(scripts)


DEP_TABLES = ("dependencies", "build-dependencies", "dev-dependencies", "build_dependencies", "dev_dependencies")


def feature_errors(p, mdata):
    """Lead ruling L14: a workspace crate declares no Cargo feature other than
    `default`, and `default` enables nothing (there is nothing for it to
    enable). An optional dependency creates an implicit feature, so it is
    refused too. With no feature subsets, the default and all-features
    configurations the build check compiles are every configuration there is.
    Reads both what cargo reports (p, from cargo metadata) and the member's
    own manifest (mdata)."""
    name = p["name"]
    rule = "workspace crates may declare no features other than `default` (L14)"
    feats = dict(mdata.get("features") or {}) if isinstance(mdata.get("features"), dict) else {}
    for k, v in (p.get("features") or {}).items():
        feats.setdefault(k, v)
    errs = []
    for k in sorted(feats):
        if k != "default":
            errs.append("%s: declares feature '%s'; %s" % (name, k, rule))
    if feats.get("default"):
        errs.append("%s: feature 'default' enables %s; it must be empty, since %s" % (
            name, ", ".join(map(str, feats["default"])), rule))
    optional = {d.get("rename") or d["name"] for d in p.get("dependencies", []) if d.get("optional")}
    tables = [mdata]
    tables += [t for t in (mdata.get("target") or {}).values() if isinstance(t, dict)]
    for t in tables:
        for sec in DEP_TABLES:
            for dname, spec in (t.get(sec) or {}).items():
                if isinstance(spec, dict) and spec.get("optional"):
                    optional.add(dname)
    for d in sorted(optional):
        errs.append("%s: optional dependency '%s' creates an implicit feature; %s" % (name, d, rule))
    return errs


def check_manifests(manifests):
    errs = []
    for p in manifests:
        try:
            with open(p, "rb") as f:
                data = tomllib.load(f)
        except (OSError, tomllib.TOMLDecodeError) as e:
            errs.append("%s: unreadable: %s" % (p, e))
            continue
        for key in ("patch", "replace"):
            if key in data:
                errs.append("%s: [%s] section is not allowed" % (p, key))
    return errs


def sha256_file(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


# ----------------------------------------------------------------------------- cargo

def cargo(args, root, session=None):
    """Run cargo in the controlled environment (scripts/gate_env.py)."""
    if session is None:
        return gate_env.cargo_output(root, "deps", args)
    p = session.cargo(args)
    if p.returncode != 0:
        raise RuntimeError("cargo %s failed:\n%s" % (" ".join(args), p.stderr.strip()))
    return p.stdout


def get_metadata(root, session=None):
    return json.loads(cargo(["metadata", "--locked", "--offline", "--all-features", "--format-version", "1",
                             "--manifest-path", os.path.join(root, "Cargo.toml")], root, session))


TREE_LINE = re.compile(r"^(\S+) v(\S+)(?:\s.*)?$")


def parse_tree(text):
    pkgs = set()
    for line in text.splitlines():
        m = TREE_LINE.match(line.strip())
        if m:
            pkgs.add((m.group(1), m.group(2)))
    return pkgs


def get_trees(root, session=None):
    if session is None:
        with gate_env.Session(root, "deps") as s:
            return get_trees(root, s)
    base = ["tree", "--locked", "--offline", "--target", "all", "--prefix", "none", "--format", "{p}",
            "--manifest-path", os.path.join(root, "Cargo.toml")]
    base += ["--all-features"]
    trees = {"all": parse_tree(cargo(base + ["-e", "all"], root, session))}
    for name, edges in (("normal", "normal"), ("normal+build", "normal,build"), ("any", "normal,build,dev")):
        trees[name] = parse_tree(cargo(base + ["-e", edges], root, session))
    return trees


def load_lock(root):
    p = os.path.join(root, "Cargo.lock")
    try:
        with open(p, "rb") as f:
            data = tomllib.load(f)
    except (OSError, tomllib.TOMLDecodeError) as e:
        return None, "cannot read Cargo.lock: %s" % e
    lock = {}
    for e in data.get("package", []):
        lock[(e.get("name"), e.get("version"), e.get("source"))] = e.get("checksum")
    return lock, None


def contexts(meta, member_ids):
    """Map package id -> set of kinds in which it is built (normal, build, dev)."""
    nodes = {n["id"]: n for n in (meta.get("resolve") or {}).get("nodes", [])}
    ctx = {}
    todo = [(m, "normal") for m in member_ids]
    while todo:
        pid, c = todo.pop()
        if c in ctx.setdefault(pid, set()):
            continue
        ctx[pid].add(c)
        for d in nodes.get(pid, {}).get("deps", []):
            for dk in d.get("dep_kinds", []) or [{"kind": None}]:
                k = dk.get("kind")
                if k == "dev":
                    if pid not in member_ids:
                        continue
                    nc = "dev"
                elif k == "build":
                    nc = "build" if c == "normal" else c
                else:
                    nc = c
                todo.append((d["pkg"], nc))
    return ctx


# ----------------------------------------------------------------------------- targets

def load_layout_rows(root):
    """Module rows (path -> role) and macro approvals {(path, name)} from layout/modules.tsv."""
    import gen_layout
    model, _ = gen_layout.parse_inputs(root)
    roles = {}
    for m in model["modules"]:
        try:
            roles[m["path"]] = gen_layout.classify_module_path(m["path"])[1]
        except gen_layout.GenError:
            pass
    return dict(roles=roles, macros={(m["path"], m["name"]) for m in model["macros"]})


def target_errors(p, member_dir, real_root, scripts_allow, layout_rows, seen_scripts):
    """Per-target identity of an approved member, from cargo metadata: kind,
    crate type, edition and source file."""
    errs = []
    mrel = os.path.relpath(member_dir, real_root)
    for t in p.get("targets", []):
        name = t["name"]
        where = "%s: target %s" % (p["name"], name)
        sp = os.path.realpath(t["src_path"])
        rel = os.path.relpath(sp, real_root)
        if not sp.startswith(member_dir + os.sep):
            errs.append("%s has its source outside the member: %s" % (where, t["src_path"]))
        if sp != os.path.normpath(t["src_path"]):
            errs.append("%s: source path passes through a symlink: %s" % (where, t["src_path"]))
        if t.get("edition") != "2024":
            errs.append("%s: edition %s; every target of an approved member must be edition 2024" % (
                where, t.get("edition")))
        kinds = t.get("kind", [])
        ctypes = t.get("crate_types", [])
        core_lib = (p["name"] == UNSAFE_PACKAGE and name == CORE_LIB_NAME and kinds == CORE_LIB_CRATE_TYPES
                    and ctypes == CORE_LIB_CRATE_TYPES)
        if (kinds == ["lib"] and ctypes == ["lib"]) or core_lib:
            if core_lib and rel != CORE_LIB_ROOT:
                errs.append("%s: the core library's source is %s; it must be %s (L34)" % (where, rel, CORE_LIB_ROOT))
            elif rel != mrel + "/src/lib.rs":
                errs.append("%s: library source %s; it must be the generated %s/src/lib.rs" % (where, rel, mrel))
        elif kinds == ["bin"] and ctypes == ["bin"]:
            if layout_rows["roles"].get(rel) != "bin":
                errs.append("%s: binary source %s has no module row with a binary role in layout/modules.tsv" % (
                    where, rel))
        elif kinds == ["custom-build"]:
            seen_scripts.add(rel)
            if rel != mrel + "/build.rs":
                errs.append("%s: build script %s; it must be %s/build.rs" % (where, rel, mrel))
            if rel not in scripts_allow:
                errs.append("%s: build script %s is not approved in %s" % (p["name"], rel, ALLOWLIST))
            elif p.get("links") and "native" not in scripts_allow[rel]:
                errs.append("%s: links = \"%s\"; build_script %s needs a native = \"<reason>\" field" % (
                    p["name"], p["links"], rel))
        elif kinds == ["proc-macro"]:
            if (rel, name) not in layout_rows["macros"]:
                errs.append("%s: proc-macro target needs a `macro` row in layout/modules.tsv approving %s %s" % (
                    where, rel, name))
            elif rel != mrel + "/src/lib.rs":
                errs.append("%s: library source %s; it must be the generated %s/src/lib.rs" % (where, rel, mrel))
        else:
            errs.append("%s: target kind %s (crate types %s) is not allowed; members have lib and bin targets only" % (
                where, "/".join(kinds), "/".join(ctypes)))
    return errs


# ----------------------------------------------------------------------------- check

# L468. This is a closed subgraph, not another registry allowlist. Keep all
# identities in the pinned checker, including the build-only dependencies.
RU_REV = "ea2a041f5e31bb852cc868a6c90839e7daca3d16"
RU_GIT = "git+https://github.com/BioCode-Commons/RuHTSJDK.git?rev=" + RU_REV
RU_SOURCE = RU_GIT + "#" + RU_REV
RU_CRATES = {
    ("aligned-vec", "0.6.4"): "dc890384c8602f339876ded803c97ad529f3842aba97f6392b3dba0dd171769b",
    ("allocator-api2", "0.2.22"): "57b212daf2e827b1ccdd778b7eb48ba433e58cb0e4f27b43cd6b7a608425a014",
    ("arrayvec", "0.7.9"): "47a64a0fd06e123e9e3cf3ad01432af17dcab8185e8023edcf184fe696f9675d",
    ("async-channel", "2.5.0"): "924ed96dd52d1b75e9c1a3e6275715fd320f5f9439fb5a4a11fa51f4221158d2",
    ("autocfg", "1.5.2"): "107d767ae7f210ff0fc54d5c3a5b82d419af40bac5d038cc0a8a85c1c9720d0c",
    ("base64", "0.22.1"): "72b3254f16251a8381aa12e40e3c4d2f0199f8c6508fbecb9d91f575e0fbb8c6",
    ("base64", "0.23.1"): "ac07cdecf99051d9a5238b80f35af32cdeba5b336e55d957b318b50137e18da5",
    ("bitflags", "2.13.2"): "3ded4057c258ba199e2d26386d3af3780957ecaee6c4ef4041c6b4b8b97c0b06",
    ("block-buffer", "0.10.4"): "3078c7629b62d3f0439517fa394996acacc5cbc91c5a20d8c658e77abd503a71",
    ("boa_ast", "0.22.0"): "9221b0a090572b4a118b46c5874c0781fe4bc9546b85f0a615b8bfb609ca4ed7",
    ("boa_engine", "0.22.0"): "5d6aaf7fdc4299df68adb67e1a5440a51d34630a1f5271b9698fd74bc97b60d9",
    ("boa_gc", "0.22.0"): "af82119558ab1002d1978c8459b53a3ebb506177d29a3aca37c07c1777b1d966",
    ("boa_interner", "0.22.0"): "317c631e791f5cb7d0017e43c0a758b0eaffd40c34c4c360e2a6be7752b78cd1",
    ("boa_macros", "0.22.0"): "b882fd440dc0f4b7441367cf89567bb077920356750c9a76a16c002d8ec2fa5c",
    ("boa_parser", "0.22.0"): "641e81b3c8cbb7a2140547fb3ea534e9edf210b4e8c920b5fa864a919e11fbcf",
    ("boa_string", "0.22.0"): "30bf86c2bcff5bf2547acbfc516c5d3108ca527cb131511d749bf6fbef762c0e",
    ("bumpalo", "3.20.4"): "87a0cf66fd1eb2fb7b822cb78370d82303750809bc6ba855f3f58e517d3238db",
    ("bytemuck", "1.25.2"): "95832e849adfb21180ccb6826a99da14e5d266ae5c2e668e1602cf234f153797",
    ("bytemuck_derive", "1.12.1"): "6a1f896587b6f2c069c73d2f0913e2d590c3990285cd2f0b6aa02b786b4c679c",
    ("bytes", "1.12.2"): "776dfebd015e2d8732c684a2c71003674ccb49457b539b9e82151ba38e96dd7c",
    ("bzip2", "0.6.1"): "f3a53fac24f34a81bc9954b5d6cfce0c21e18ec6959f44f56e8e90e4bb7c346c",
    ("cc", "1.14.0"): "e2c83b047f9bcb5587644e37662f4d130495e397921920a78a9f7508bb9f9fc9",
    ("cfg-if", "1.0.5"): "4e7648175b45a9a48536d676f68d918270699102aa8dab5496df06904c914600",
    ("cfg_aliases", "0.2.2"): "f079e83a288787bcd14a6aea84cee5c87a67c5a3e660c30f557a3d24761b3527",
    ("chacha20", "0.10.2"): "65c35e4b699c7e15ccbe7ee35c005e4fc0a278d22238a2857e6ce2dadeda1b06",
    ("concurrent-queue", "2.5.0"): "4ca0197aee26d1ae37445ee532fefce43251d24cc7c166799f4d46817f1d3973",
    ("constant_time_eq", "0.6.2"): "144e7f1de087984240b7816d47f698b414979faa6f40839c5b86d6bd47db57b7",
    ("cow-utils", "0.1.3"): "417bef24afe1460300965a25ff4a24b8b45ad011948302ec221e8a0a81eb2c79",
    ("cpufeatures", "0.2.17"): "59ed5838eebb26a2bb2e58f6d5b5316989ae9d08bab10e0e6d103e656d1b0280",
    ("cpufeatures", "0.3.2"): "792875f53bfca91efff5671af88fdc4e2522c9f2252002f23045316c3aaaba4f",
    ("crc32fast", "1.5.6"): "fd9ae8fcb3ea71b0b26338b4ffb13006bb175de8fd07921089a906ce7e5e6945",
    ("crossbeam-utils", "0.8.23"): "a31eee39dddec8330830986fcd7625edb5a24ec90ea038215273bbc3adb08ac6",
    ("crypto-common", "0.1.7"): "78c8292055d1c1df0cce5d180393dc8cce0abec0a7102adb6c7b1eef6016d60a",
    ("dashmap", "6.2.1"): "e6361d5c062261c78a176addb82d4c821ae42bed6089de0e12603cd25de2059c",
    ("deranged", "0.5.9"): "9e9de72ce2ad1f90dc62fa25f0f430ef85eb4b0d8fa0be4f30373bc40a21d28e",
    ("digest", "0.10.7"): "9ed9a281f7bc9b7576e61468ba615a66a5c8cfdff42420a70aa82701a3b1e292",
    ("displaydoc", "0.2.7"): "c6232dd377dcc64799954cbd3a9bb882e9cdc1308ccd87b1c098f1fb2eaf82a8",
    ("dynify", "0.1.2"): "81acb15628a3e22358bf73de5e7e62360b8a777dbcb5fc9ac7dfa9ae73723747",
    ("dynify-macros", "0.1.2"): "1ec431cd708430d5029356535259c5d645d60edd3d39c54e5eea9782d46caa7d",
    ("either", "1.19.0"): "0e9c71c2167ca323c882b99918929403426e2373ea17242ff5653e0d5e1058be",
    ("equator", "0.4.2"): "4711b213838dfee0117e3be6ac926007d7f433d7bbe33595975d4190cb07e6fc",
    ("equator-macro", "0.4.2"): "44f23cf4b44bfce11a86ace86f8a73ffdec849c9fd00a386a53d278bd9e81fb3",
    ("equivalent", "1.0.3"): "00d174d5400e5e8fd687ad1049e2f578285fa914201b1af7e8b112a4546bd826",
    ("errno", "0.3.15"): "e35d6e78f4cebb90e51d543db8fe41528851d6deeef6ef21ebd4bfdc1e784776",
    ("event-listener", "5.4.2"): "5a23add41df1562121a9393cb065eab5146a1242410f23a644851e90cfd669d2",
    ("event-listener-strategy", "0.5.4"): "8be9f3dfaaffdae2972880079a491a1a8bb7cbed0b8dd7a347f668b4150a3b93",
    ("fast-float2", "0.2.4"): "c6e8948ce679d00a02a94739ea185595dca7118ed04feb991127e443bd3d761f",
    ("fastrand", "2.5.0"): "da7c62ceae207dd37ea5b845da6a0696c799f85e97da1ab5b7910be3c1c80223",
    ("find-msvc-tools", "0.1.18"): "4bdf85a5bc8b49a7a104626cda0d7687a65acf630529b5486b88f92a0d1160c1",
    ("fixedbitset", "0.5.9"): "5905ec755cc8386d7928353e4d356d2be3e89e81e5ca01fe630a1ca4d08dc175",
    ("flate2", "1.1.11"): "626d4928326b646e70f65ed36fc7cf9f206bdb68a0019ee7c6b4709da4e084c4",
    ("foldhash", "0.2.0"): "77ce24cb58228fbb8aa041425bb1050850ac19177686ea6e0f41a70416f56fdb",
    ("form_urlencoded", "1.2.3"): "afa489199eaffb1211795df1c6236ce1ad0d41a6fa45250add73e3b02420f06e",
    ("futures-concurrency", "7.7.1"): "175cd8cca9e1d45b87f18ffa75088f2099e3c4fe5e2f83e42de112560bea8ea6",
    ("futures-core", "0.3.34"): "92d699e522242e69e3003b94ecc1f960f3a5e015aa7c5d7486e65ad01dd94f5e",
    ("futures-io", "0.3.34"): "53c0fa8157de1303bfffdaa1cc2a673bfffb60102f76b0ef4441659124373fed",
    ("futures-lite", "2.7.0"): "28aadd44bf60a243dd4f49b467a5ff30fee9e4dbaed326795d433ffa8a561730",
    ("generic-array", "0.14.7"): "85649ca51fd72272d7821adaf274ad91c288277713d9c18820d8499a7ff69e9a",
    ("getrandom", "0.2.17"): "ff2abc00be7fca6ebc474524697ae276ad847ad0a6b3faa4bcb027e9a4614ad0",
    ("getrandom", "0.4.4"): "5f75376cdd048a779756122d303fbc591883b726d51683b0d6f681990d188f3f",
    ("hashbrown", "0.14.5"): "e5274423e17b7c9fc20b6e7e208532f9b19825d82dfd615708b70edd83df41f1",
    ("hashbrown", "0.17.2"): "735eaa21a6a5ffb2e84362faaeb90c05ba8e19797ca30428478cb6ea3a4921bc",
    ("heck", "0.5.0"): "2304e00983f87ffb38b55b444b5e3b60a884b5d30c0fca7d82fe33449bbe55ea",
    ("http", "1.6.0"): "a07dc2d082802d1782faa5b3c8ac252f3a4fc89f51e76c3f37dc2d1a5b857c05",
    ("httparse", "1.10.1"): "6dbf3de79e51f3d586ab4cb9d5c3e2c14aa28ed23d180cf89b4df0454a69cc87",
    ("icu_collections", "2.3.0"): "fa68d21081c4a05d5a901a1c62add574c77048b6a1c67be3b50ce0b60d4ca513",
    ("icu_locale_core", "2.4.0"): "25d29b57c17c6528d0dc4c2141cfa2d08200465acb537a3909c8b9b8a4a984c0",
    ("icu_normalizer", "2.3.0"): "12f9cf5f235641ed274641dd81c3f28d870e276763d0797aeeab72317b1c646f",
    ("icu_normalizer_data", "2.3.0"): "1563da1ed3e0b3bf3d74c9b85917ac9c56464d2f57242270c09c9e752f8021a0",
    ("icu_properties", "2.3.0"): "7e7ca276ad3145661a65914e6daf131ca5120cd3dcee8f8f3214b8875184a148",
    ("icu_properties_data", "2.3.0"): "e590f038c1464a96894fd6d10127e90a8be4509f56ff7ecef851b15cee0b7caa",
    ("icu_provider", "2.4.0"): "413099315636c588ee8f011190b329b971a09a8fae9d157e01dcae8379468514",
    ("idna", "1.1.0"): "3b0875f23caa03898994f6ddc501886a45c7d3d62d04d2d90788d47be1b1e4de",
    ("idna_adapter", "1.2.2"): "cb68373c0d6620ef8105e855e7745e18b0d00d3bdb07fb532e434244cdb9a714",
    ("indexmap", "2.15.0"): "79f7d9f3c5adb32b20c91a75e49ba642d67cf8a0c3df7432e685f2bfefa14b78",
    ("intrusive-collections", "0.10.3"): "4275b20e6057cd7733fd8df8a5a31701e4fe44497dad0f3fa0e1c4fb971506be",
    ("itertools", "0.15.0"): "8b4baf93f58d4425749ca49a51c50ebab072c5df6994d08fed93541c331481dc",
    ("itoa", "1.0.19"): "3bd1574e617a9a6c1f8f8181bd7e841e1f20e4277607ef28945765188d6284d4",
    ("js-sys", "0.3.107"): "8dc09d2154098bbf4ef54eab6b117a3c24cbbffe94046b16ee6d6d4510584d3a",
    ("libbz2-rs-sys", "0.2.8"): "1d7ec35daa100c021d93d843dffb47767f7a042751403fccb254424fb4ba9252",
    ("libc", "0.2.191"): "65cd87c9a6d60536580b316ad985726104730a5151c99845f2490428ef91240a",
    ("libdeflate-sys", "1.27.1"): "1be553e65dd566bc924b53a099b6ada959e724965b3599d4414f8e472ef393a0",
    ("libdeflater", "1.27.1"): "5820a4ffd7233da18345b0e2e3566baaf126e05ca6a373036dd21299427ef6c9",
    ("linux-raw-sys", "0.12.1"): "32a66949e030da00e8c7d4434b251670a91556f4144941d37452769c25d58a53",
    ("litemap", "0.8.3"): "47d9d19d1d6efa0109d2f65ff4c85cddd50bd572e5a00127ab10987290bcefae",
    ("lock_api", "0.4.14"): "224399e74b87b5f3557511d98dff8b14089b3dadafcab6bb93eab67d3aace965",
    ("log", "0.4.35"): "5d15f86d12da44cd8d4ec3c73984537eb7f4cadcb9776a575a0a8a05ca11005c",
    ("lzma-rust2", "0.15.8"): "e20f57f9918e5bd7bc58c22cdd70a6afc7375d4dd9683af5f2b34bd3d2bba619",
    ("md-5", "0.10.6"): "d89e7ee0cfbedfc4da3340218492196241d89eefb6dab27de5df917a6d2e78cf",
    ("memchr", "2.8.4"): "4566d79b1fa17cb1520b5ec00f8d8865b2121b8e2e27a6ebbac504f45d86eb36",
    ("nix", "0.32.0"): "77730ed34f01f4990cb2ea67fec715ecebc6fab9a6396cf83c5529b13f581bdc",
    ("num-bigint", "0.5.1"): "93e7820bc0a80a0238e650327316f929ba18d5be054b647490a3a6a339f3e7c0",
    ("num-conv", "0.2.2"): "521739c6d2bac4aa25192232afe6841231376b2b26d4d9fae5ecf8ca5772e441",
    ("num-integer", "0.1.47"): "7ce2d95d4b3734dc35aa2f45e1aa22cd416814592a4f9d9205e11affd5b8e10b",
    ("num-traits", "0.2.19"): "071dfc062690e90b734c0b2273ce72ad0ffa95f0c74596bc250dcfd960262841",
    ("num_enum", "0.7.6"): "5d0bca838442ec211fa11de3a8b0e0e8f3a4522575b5c4c06ed722e005036f26",
    ("num_enum_derive", "0.7.6"): "680998035259dcfcafe653688bf2aa6d3e2dc05e98be6ab46afb089dc84f1df8",
    ("num_threads", "0.1.8"): "cabcc654086861f9e1bc5115258de62ef92c79b20f4615a1b0cc57c4e82027d4",
    ("once_cell", "1.21.4"): "9f7c3e4beb33f85d45ae3e3a1792185706c8e16d043238c593331cc7cd313b50",
    ("oneshot", "0.2.1"): "cfe21416a02c693fb9f980befcb230ecc70b0b3d1cc4abf88b9675c4c1457f0c",
    ("parking", "2.2.1"): "f38d5652c16fde515bb1ecef450ab0f6a219d619a7274976324d5e377f7dceba",
    ("parking_lot_core", "0.9.12"): "2621685985a2ebf1c516881c026032ac7deafcda1a2c9b7850dc81e3dfcb64c1",
    ("pastey", "0.2.3"): "2ee67f1008b1ba2321834326597b8e186293b049a023cdef258527550b9935b4",
    ("percent-encoding", "2.3.2"): "9b4f627cb1b25917193a259e49bdad08f671f8d9708acfd5fe0a8c1455d87220",
    ("phf", "0.14.0"): "010378780309880b08997fae13be7834dba947d36393bd372f2b1556deb2a2f6",
    ("phf_generator", "0.14.0"): "aeb62e0959d5a1bebc965f4d15d9e2b7cea002b6b0f5ba8cde6cc26738467100",
    ("phf_macros", "0.14.0"): "5fa8d0ca26d424d27630da600c6624696e7dec8bf7b3b492b383c5dc49e5e085",
    ("phf_shared", "0.14.0"): "c6fd9027e2d9319be6349febd1db4e8d02aa544921200c9b777720ac34a3aa89",
    ("pin-project", "1.2.0"): "a6c2123f4708bbd422630a6dae7c03f678b1ce1f1c99e4c4b3beac69c8174cc9",
    ("pin-project-internal", "1.2.0"): "358938fd6df944c1e44bb328b60fb275f13c804aac47ba26a1165d45a3f87756",
    ("pin-project-lite", "0.2.19"): "f120c8d5021b34abd2f2ffd7ee96687cbcd6c54a3e68d86b6169f4a5cd480ffe",
    ("portable-atomic", "1.15.0"): "05c8b63e8d9609db387f0324918f81d68fe27748f084ef092fb35954d0539a85",
    ("potential_utf", "0.1.6"): "d83eb9bc6d8e5cf568e7a1101d60ee05e81ed50ea106026f3d18deeb046d7661",
    ("powerfmt", "0.2.1"): "4a6394b9e965e73d0a289ee54f589087e2c676aedf60885baf52c76b771e4958",
    ("proc-macro-crate", "3.5.0"): "e67ba7e9b2b56446f1d419b1d807906278ffa1a658a8a5d8a39dcb1f5a78614f",
    ("proc-macro2", "1.0.107"): "985e7ec9bb745e6ce6535b544d84d6cd6f7ad8bd711c398938ae983b91a766d9",
    ("pxfm", "0.1.30"): "d55d956fa96f5ec02be2e13af0e20391a5aa83d6a074e3ad368959d0fab299ea",
    ("quote", "1.0.47"): "1fbf4db142a473a8d80c26bbf18454ed458bf8d26c8219c331daecfdbd079001",
    ("r-efi", "7.2.0"): "985ede7b27e96936c369ba18787c9178af0ef38d130792fc88e936242a7071c4",
    ("rand", "0.10.5"): "c3c39e495a89562f371647a166266ac5e2e5e1734a9961edbf41222eab2697d7",
    ("rand_core", "0.10.1"): "63b8176103e19a2643978565ca18b50549f6101881c443590420e4dc998a3c69",
    ("redox_syscall", "0.5.18"): "ed2bf2547551a7053d6fdfafda3f938979645c44812fbfcda098faae3f1a362d",
    ("regress", "0.12.0"): "32eef8b209c3c1c15dbad02c1f30f9539f00dc7253e0cbcdaae442a50a09d7c1",
    ("ring", "0.17.14"): "a4689e6c2294d81e88dc6261c768b63bc4fcdb852be6d1352498b114f61383b7",
    ("rustc-hash", "2.1.5"): "2af34bff64b5830c0d8e220b4e63492bc310b6abc7a97cd7dd4e28899b98ffbf",
    ("rustix", "1.1.6"): "e5e76742e5294153d4dde1207dbec5bdd81eef6fabdc0d2118babadabfd858aa",
    ("rustls", "0.23.49"): "4f50569e424c72a5b49c9f321ca3ecde65f8eb362d4e4c97d651575eb6bec11f",
    ("rustls-pki-types", "1.16.0"): "102f35f7de7b06d8c61f1cff6592f5253e0dea431c74867aad5dfd70f44663fb",
    ("rustls-webpki", "0.103.17"): "e3a0760a887c14823fca5a1c970b01d47c328c696c0c64829d1df50e8f853fd5",
    ("rustversion", "1.0.23"): "cf54715a573b99ac80df0bc206da022bcd442c974952c7b9720069370852e21f",
    ("ryu-js", "1.0.4"): "1f232fd0249f55adbe7f15bee58bbbd3d40708000b84e6482066d2ba599e08a9",
    ("scopeguard", "1.2.0"): "94143f37725109f92c262ed2cf5e59bce7498c01bcc1502d7b9afe439a4e9f49",
    ("serde", "1.0.230"): "8437a8b4601ee770ce0c773480d21c760ee62f8fd64acfa662c4ab70a984f7a9",
    ("serde_core", "1.0.230"): "10d1b8f4d9b0d838d1d99669695e4f1624eee663c864b8082bf19e9ee97d9d28",
    ("serde_derive", "1.0.230"): "b0ae7ca74a3d1f19b1f0505dd53c9be96d8f4b54175516764124da7422cfb85e",
    ("serde_json", "1.0.157"): "debc07d7854b58dfc9e9b75c1ed833dbc8fa7e5a1458fc0c7e33d217567eb9cc",
    ("sha1", "0.10.7"): "a978451301f4db1d02937a4ab3ccce137717b81826e79b7d49ffe3244a13c3b8",
    ("sha2", "0.10.9"): "a7507d819769d01a365ab707794a4084392c824f54a7a6a7862f8c3d0892b283",
    ("shlex", "2.0.1"): "f8fadd59c855ef2080decdef8ff161eb6661b86933c9d82e5ba29dc602a55aba",
    ("siphasher", "1.0.5"): "54b968a05db2b6e4775083dace666558c5ebb5fce602385006c48dfe8d68454e",
    ("small_btree", "0.1.0"): "0ba60d2df92ba73864714808ca68c059734853e6ab722b40e1cf543ebb3a057a",
    ("smallvec", "1.16.6"): "3244542535d5de959d90ec55d1b5ff0fd2bb7b1310223907d5f11932847f7b59",
    ("snap", "1.1.2"): "199905e6153d6405f9728fe44daace35f8f837bbf830bb6e85fbd5828709a886",
    ("stable_deref_trait", "1.2.1"): "6ce2be8dc25455e1f91df71bfa12ad37d7af1092ae736f3a6cd0e37bc7810596",
    ("static_assertions", "1.1.0"): "a2eb9349b6444b326872e140eb1cf5e7c522154d69e7a0ffb0fb81c06b37543f",
    ("strum", "0.28.0"): "9628de9b8791db39ceda2b119bbe13134770b56c138ec1d3af810d045c04f9bd",
    ("strum_macros", "0.28.0"): "ab85eea0270ee17587ed4156089e10b9e6880ee688791d45a905f5b1ca36f664",
    ("subtle", "2.6.1"): "13c2bddecc57b384dee18652358fb23172facb8a2c51ccc10d74c157bdea3292",
    ("syn", "2.0.119"): "872831b642d1a07999a962a351ed35b955ea2cfc8f3862091e2a240a84f17297",
    ("syn", "3.0.10"): "4ae9ccbea3a7b0b09443036490c8f34a8b1b760fd345e5c0dae0aac718faea79",
    ("synstructure", "0.14.0"): "901704edd0dfe137f1987838ee4f259e4e063c31371bdb423f7ae38ec6f77f02",
    ("tag_ptr", "0.1.0"): "c0e973b34477b7823833469eb0f5a3a60370fef7a453e02d751b59180d0a5a05",
    ("tap", "1.0.1"): "55937e1799185b12863d447f42597ed69d9928686b8d88a1df17376a097d8369",
    ("thin-vec", "0.2.21"): "d6a4b9ba8738cb4a4f399d37e266becfd475e75eb73425b87a05a2f2039ba63e",
    ("thiserror", "2.0.21"): "09e52cb86a36cede5cb101bf8908837b3e4c6e5e59fe7fd85c23fb56200d189e",
    ("thiserror-impl", "2.0.21"): "fe5197923287db20a58125f0bc85c062f7f2c892de97b18c356f9efb14b28524",
    ("time", "0.3.55"): "cdb87b95ec50ddfa440816d227a17b2ccbdda963a316a727fda0fc4334f7d134",
    ("time-core", "0.1.9"): "9e1c906769ad99c88eaa54e728060edef082f8e358ff32030cb7c7d315e81109",
    ("time-macros", "0.2.32"): "7e689342a48d2ea927c87ea50cabf8594854bf940e9310208848d680d668ed85",
    ("tinystr", "0.8.5"): "abc840c238154d58f9e86b2792261edfde565a17696e1cda1a449de27979801a",
    ("toml_datetime", "1.1.3+spec-1.1.0"): "173f25c883cd2176a2d8212155638c0a60d484a9d84546d270866f40f56b6e49",
    ("toml_edit", "0.25.21+spec-1.1.0"): "88497dab46de5bf343ec66b05c251e48c6213f3e9170c70a70a823f7abe886a4",
    ("toml_parser", "1.1.7+spec-1.1.0"): "0bb28d6e049a9766c3bd91a8326e6179f5b132dec87906bb97018ef7a2f3431a",
    ("typed-path", "0.13.0"): "9ce898823d8cd0f028662d2f349694b1af0a5cc9be83f1d213a00d3147445e1e",
    ("typenum", "1.20.1"): "b6f5e870be6c3b371b77fe0ee0bafb859fa4964b4404c27de1d380043c4dda20",
    ("unicode-ident", "1.0.27"): "a2c754d6c33795a1c324727428e5a7dedb5b06195f9890bdbcba760d3e246563",
    ("untrusted", "0.9.0"): "8ecb6da28b8a351d773b68d5825ac39017e680750f980f3a1a85cd8dd28a47c1",
    ("ureq", "2.12.1"): "02d1a66277ed75f640d608235660df48c8e3c19f3b4edb6a263315626cc3c01d",
    ("ureq", "3.6.0"): "d14ef2a0a9a4a8ae4425f87bf7e33a29dcbb7ccfa382d5becaae62dca7e588a4",
    ("ureq-proto", "0.7.2"): "cab9375d563e483ef4fa1268fbd7c0fefc0e39598920872e1e7eff4f05210b57",
    ("url", "2.5.9"): "f00cd2407bb42c0ef17be88d4cf020f5cceffd121665bac9b8b9493a369b3b1a",
    ("utf16_iter", "1.1.0"): "1c7de35d9d8757dbc1f5125dc8b51438c68b4430546a735c3a9b91aaaaf9a18a",
    ("utf8-zero", "0.8.1"): "b8c0a043c9540bae7c578c88f91dda8bd82e59ae27c21baca69c8b191aaf5a6e",
    ("utf8_iter", "1.1.0"): "af3bd9d3e571c26fcce9d033b87ea5ab061b8d2ffe9b7a5675d810d68f03edf0",
    ("utf_types", "1.0.0"): "3a3b425286980a367278453f3b6d28cdcb134b574e5a35824a6ff5eebad50bb6",
    ("version_check", "0.9.5"): "0b928f33d975fc6ad9f86c8f283853ad26bdd5b10b7f1542aa2fa15e2289105a",
    ("wasi", "0.11.1+wasi-snapshot-preview1"): "ccf3ec651a847eb01de73ccad15eb7d99f80485de043efb2f370cd654f4ea44b",
    ("wasm-bindgen", "0.2.130"): "a0181c14ddd6c7b8b0b0132a5f1ea2f32be0d893cd3ea97b6e3b28886b8a3d1c",
    ("wasm-bindgen-macro", "0.2.130"): "6e931a02a39abdbf66966fc35902b5ed58344750a70885bed4ebb3d8eaf28ed9",
    ("wasm-bindgen-macro-support", "0.2.130"): "2ca4b54280e455bd831e33a6b8e734baf432fe63fbc35c42ac14ce67a043a53a",
    ("wasm-bindgen-shared", "0.2.130"): "3b1f9c3798725016c6ee5f2f57869ec0831e8bbc0ab0310a86e787e97f41389e",
    ("webpki-roots", "0.26.11"): "521bc38abb08001b01866da9f51eb7c5d647a19260e00054a8c7fd5f9e57f7a9",
    ("webpki-roots", "1.0.12"): "7265c9301c16a8711c992c2d8da90ee77ef54b1ed51482d6dfeb00dc756b1297",
    ("windows-link", "0.2.1"): "f0805222e57f7521d6a62e36fa9163bc891acd422f971defe97d64e70d0a4fe5",
    ("windows-sys", "0.52.0"): "282be5f36a8ce781fad8c8ae18fa3f9beff57ec1b52cb3de0789201425d9a33d",
    ("windows-sys", "0.61.2"): "ae137229bcbd6cdf0f7b80a31df61766145077ddf49416a728b02cb3921ff3fc",
    ("windows-targets", "0.52.6"): "9b724f72796e036ab90c1021d4780d4d3d648aca59e491e6b98e725b84e99973",
    ("windows_aarch64_gnullvm", "0.52.6"): "32a4622180e7a0ec044bb555404c800bc9fd9ec262ec147edd5989ccd0c02cd3",
    ("windows_aarch64_msvc", "0.52.6"): "09ec2a7bb152e2252b53fa7803150007879548bc709c039df7627cabbd05d469",
    ("windows_i686_gnu", "0.52.6"): "8e9b5ad5ab802e97eb8e295ac6720e509ee4c243f69d781394014ebfe8bbfa0b",
    ("windows_i686_gnullvm", "0.52.6"): "0eee52d38c090b3caa76c563b86c3a4bd71ef1a819287c19d586d7334ae8ed66",
    ("windows_i686_msvc", "0.52.6"): "240948bc05c5e7c6dabba28bf89d89ffce3e303022809e73deaefe4f6ec56c66",
    ("windows_x86_64_gnu", "0.52.6"): "147a5c80aabfbf0c7d901cb5895d1de30ef2907eb21fbbab29ca94c5b08b1a78",
    ("windows_x86_64_gnullvm", "0.52.6"): "24d5b23dc417412679681396f2b49f3de8c1473deb516bd34410872eff51ed0d",
    ("windows_x86_64_msvc", "0.52.6"): "589f6da84c646204747d1270a2a5661ea66ed1cced2631d546fdfb155959f9ec",
    ("winnow", "1.0.5"): "8c3b93199df0ab874cdf0c6a94f0a0dc3423fe41f1cafb62b8bd7b1deb277aef",
    ("write16", "1.0.0"): "d1890f4022759daae28ed4fe62859b1236caebfc61ede2f63ed4e695f3f6d936",
    ("writeable", "0.6.4"): "3ad82d2a33cdc9674dc7465672f271e096168fcdbe0f799d9e6db8c5892679dc",
    ("yoke", "0.8.4"): "417ef3fcf6c300b7dbd25c85531a746931c02ad536f3cf4786ed1e88223340b3",
    ("yoke-derive", "0.8.4"): "ec8ebde2db3681e8c9980cc27822030e68752690ddfa9473e739aeb4dbde6d71",
    ("zerofrom", "0.1.8"): "0ec05a11813ea801ff6d75110ad09cd0824ddba17dfe17128ea0d5f68e6c5272",
    ("zerofrom-derive", "0.1.8"): "f75b4683f6c7f45248d4d64056a24298c6281e0993356d7d1b4a1a962ef10d4a",
    ("zeroize", "1.9.2"): "85ccff8a4805aba1eaa4cd4afcd49f7557dd2cf5fd79ffc37f8959466effc5aa",
    ("zeroize_derive", "1.5.0"): "3c50655cbb0fe3fc43170059e702f1ce5e19b84cec58dc87b037a09935c2f328",
    ("zerotrie", "0.2.5"): "4ea269c3bd32f0a32c321907a2ae912ba6f4649bb0fc764a15627e99a7095a3f",
    ("zerovec", "0.11.9"): "f58a2799cfe9a1670c7ea8edbd52ef8edb93cb37a7f83bf31ba9e35d9dae6a40",
    ("zerovec-derive", "0.11.7"): "c3743ddbf47738d929cd1ae2e199d40d0162979dfe31aef8ae646d2bf00bf97a",
    ("zip", "9.9.0"): "07db37dec4a7c468df4723fba4cadb4822d1d0f10dbea367100b6a6881b2a9c9",
    ("zlib-rs", "0.6.10"): "7e4ed0bf7436019eef56a2c8f4a7a7b420b63852ef94040b93a82877682feb14",
    ("zmij", "1.0.23"): "29666d0abbfad1e3dc4dcf6144730dd3a3ab225bbbdac83319345b1b44ccfc1b",
}


def ruhtsjdk_closure(root, pkgs, nodes, members, lock):
    """Only core's unaliased, unconditional normal edge may introduce this graph."""
    git = [i for i, p in pkgs.items() if (p.get("source") or "").startswith("git+")]
    if not git:
        return set(), []
    if len(git) != 1:
        return set(), ["expected only one git package"]
    rid = git[0]
    p = pkgs[rid]
    if (p["name"], p["version"], p["source"]) != ("ruhtsjdk", "0.1.0", RU_SOURCE):
        return set(), ["unexpected RuHTSJDK repository, revision or package"]
    expected = ("ruhtsjdk", "0.1.0", RU_SOURCE)
    if [k for k in lock if (k[2] or "").startswith("git+")] != [expected]:
        return set(), ["unexpected git lock entry"]
    cores = [i for i in members if pkgs[i]["name"] == "rupicard-core" and
             pkgs[i]["manifest_path"] == os.path.join(root, "crates/core/Cargo.toml")]
    if len(cores) != 1:
        return set(), ["missing core member for RuHTSJDK"]
    core = cores[0]
    decl = [(i, d) for i in members for d in pkgs[i]["dependencies"]
            if (d.get("source") or "").startswith("git+")]
    if len(decl) != 1 or decl[0][0] != core:
        return set(), ["git declaration outside core or missing"]
    d = decl[0][1]
    if (d["name"] != "ruhtsjdk" or d["source"] != RU_GIT or d["kind"] is not None
            or d.get("rename") or d.get("target") or d["optional"] or d["features"]
            or not d["uses_default_features"] or d["req"] != "*"):
        return set(), ["changed core RuHTSJDK declaration"]
    incoming = [(i, d) for i, n in nodes.items() for d in n["deps"] if d["pkg"] == rid]
    if (len(incoming) != 1 or incoming[0][0] != core or incoming[0][1]["name"] != "ruhtsjdk"
            or incoming[0][1]["dep_kinds"] != [{"kind": None, "target": None}]):
        return set(), ["only the direct core edge may reach RuHTSJDK"]

    def reachable(start, cut):
        found, todo = set(), list(start)
        while todo:
            i = todo.pop()
            if i in found or i == cut:
                continue
            found.add(i)
            todo.extend(d["pkg"] for d in nodes[i]["deps"])
        return found

    private = reachable([rid], None)
    overlap = private & reachable(members, rid)
    if overlap:
        return set(), ["RuHTSJDK-only package reached independently: " + pkgs[i]["name"]
                       for i in sorted(overlap)]
    seen = set()
    for i in private - {rid}:
        p = pkgs[i]
        key = (p["name"], p["version"])
        if p["source"] != CRATES_IO or key not in RU_CRATES or key in seen:
            return set(), ["unexpected RuHTSJDK transitive package: %s %s" % key]
        if lock.get((*key, CRATES_IO)) != RU_CRATES[key]:
            return set(), ["RuHTSJDK checksum mismatch: %s %s" % key]
        seen.add(key)
    if seen != RU_CRATES.keys():
        return set(), ["incomplete RuHTSJDK closure"]
    return private, []


def run(root, env=None, meta=None, trees=None):
    """Return a list of failures for the repository at root. meta and trees are
    test-harness overrides only; the gate entry point never passes them."""
    env = dict(os.environ if env is None else env)
    real_root = os.path.realpath(root)
    # Before anything else, and before the first cargo call: the controlled
    # environment. A refused environment stops the check here.
    errs = gate_env.preflight(root, env)
    if errs:
        return sorted(set(errs))
    members, e = load_members(root)
    errs += e
    allow, scripts_allow, e = load_allowlist(os.path.join(root, ALLOWLIST))
    errs += e
    _, e = load_native_libs(os.path.join(root, ALLOWLIST))
    errs += e
    manifests, build_files = walk_manifests_and_build_scripts(root)
    errs += check_manifests(manifests)
    lock, e = load_lock(root)
    if e:
        errs.append(e)
        lock = {}
    try:
        if meta is None or trees is None:
            with gate_env.Session(root, "deps", env) as s:
                if meta is None:
                    meta = get_metadata(root, s)
                if trees is None:
                    trees = get_trees(root, s)
    except (RuntimeError, OSError, ValueError) as ex:
        return errs + [str(ex)]

    pkgs = {p["id"]: p for p in meta["packages"]}
    ws_ids = set(meta.get("workspace_members", []))
    approved_ids, approved_dirs = set(), {}
    # members and path packages
    for pid, p in pkgs.items():
        mp = os.path.realpath(p["manifest_path"])
        is_path = p.get("source") is None
        if pid in ws_ids or is_path:
            if members.get(mp) == p["name"] and mp == os.path.normpath(p["manifest_path"]):
                approved_ids.add(pid)
                approved_dirs[pid] = os.path.dirname(mp)
            elif pid in ws_ids:
                errs.append("%s %s (%s): workspace member not approved in %s" % (
                    p["name"], p["version"], os.path.relpath(mp, real_root), MEMBERS))
            else:
                errs.append("%s %s (%s): path dependency outside the approved workspace members" % (
                    p["name"], p["version"], p["manifest_path"]))
    for mp, name in sorted(members.items()):
        if not any(os.path.realpath(pkgs[i]["manifest_path"]) == mp for i in approved_ids):
            errs.append("approved member %s (%s) is not in the cargo workspace" % (name, os.path.relpath(mp, real_root)))

    # denylist over every name cargo reports: package, library and target
    # names, and dependency names and aliases. For members every declared
    # dependency counts; for other packages only the edges cargo resolved (a
    # third-party crate's own dev-dependencies are never built).
    nodes = {n["id"]: n for n in (meta.get("resolve") or {}).get("nodes", [])}
    private, errors = ruhtsjdk_closure(real_root, pkgs, nodes, approved_ids | ws_ids, lock)
    errs += errors
    for pid, p in pkgs.items():
        if pid in private:
            continue
        names = {p["name"]}
        if pid in ws_ids:
            for d in p.get("dependencies", []):
                names.add(d["name"])
                if d.get("rename"):
                    names.add(d["rename"])
        for d in nodes.get(pid, {}).get("deps", []):
            names.add(d["name"])
            if d["pkg"] in pkgs:
                names.add(pkgs[d["pkg"]]["name"])
        for t in p.get("targets", []):
            names.add(t["name"])
        for n in sorted(names):
            r = deny_reason(n)
            if r:
                errs.append("%s: %s (in %s)" % (n, r, p["name"]))
        if p.get("links"):
            r = native_deny_reason(p["links"])
            if r:
                errs.append("%s: links = \"%s\": %s; never approvable" % (p["name"], p["links"], r))

    ctx = contexts(meta, approved_ids | ws_ids)

    # registry packages: exact identity, source, checksum, kinds, native
    for pid, p in sorted(pkgs.items()):
        if pid in private or pid in ws_ids or p.get("source") is None:
            continue
        name, ver, src = p["name"], p["version"], p["source"]
        if src.startswith("git+"):
            errs.append("%s %s: git source %s is not allowed" % (name, ver, src))
            continue
        if not src.startswith("registry+") and not src.startswith("sparse+"):
            errs.append("%s %s: source %s is not allowed" % (name, ver, src))
            continue
        e = allow.get((name, ver))
        if e is None:
            other = sorted(v for (n, v) in allow if n == name)
            if other:
                errs.append("%s: version %s differs from allowlisted %s" % (name, ver, ", ".join(map(str, other))))
            else:
                errs.append("%s %s: not on %s" % (name, ver, ALLOWLIST))
            continue
        if e.get("source") != src:
            errs.append("%s %s: source %s differs from allowlisted %s" % (name, ver, src, e.get("source")))
        ck = lock.get((name, ver, src))
        if not ck:
            errs.append("%s %s: no checksum in Cargo.lock" % (name, ver))
        elif ck != e.get("checksum"):
            errs.append("%s %s: Cargo.lock checksum %s differs from allowlisted %s" % (name, ver, ck, e.get("checksum")))
        used = ctx.get(pid, set())
        permitted = set(e.get("kinds") or [])
        if used - permitted:
            errs.append("%s %s: used as %s but the allowlist permits only %s" % (
                name, ver, ", ".join(sorted(used - permitted)), ", ".join(sorted(permitted)) or "nothing"))
        has_build = any("custom-build" in t.get("kind", []) for t in p.get("targets", []))
        if (p.get("links") or has_build) and "native" not in e:
            errs.append("%s %s: has %s; its allowlist entry needs a native = \"<reason>\" field" % (
                name, ver, "links = \"%s\"" % p["links"] if p.get("links") else "a build script"))

    # approved members: targets inside the member, build scripts approved, lints
    root_manifest = {}
    try:
        with open(os.path.join(root, "Cargo.toml"), "rb") as f:
            root_manifest = tomllib.load(f)
    except (OSError, tomllib.TOMLDecodeError):
        pass
    ws_unsafe = (root_manifest.get("workspace", {}).get("lints", {}).get("rust", {}) or {}).get("unsafe_code")
    if ws_unsafe != "forbid":
        errs.append("Cargo.toml: [workspace.lints.rust] unsafe_code must be \"forbid\"")
    seen_scripts = set()
    unsafe_roots, unsafe_dirs = set(), set()
    layout_rows = load_layout_rows(root)
    for pid in sorted(approved_ids):
        p = pkgs[pid]
        d = approved_dirs[pid]
        if p.get("edition") != "2024":
            errs.append("%s: edition %s; approved members must use edition 2024" % (p["name"], p.get("edition")))
        try:
            with open(p["manifest_path"], "rb") as f:
                mdata = tomllib.load(f)
        except (OSError, tomllib.TOMLDecodeError):
            mdata = {}
        if p["name"] == UNSAFE_PACKAGE:
            if mdata.get("lints") != UNSAFE_PACKAGE_LINTS:
                errs.append("%s: [lints] must be exactly %s (lead ruling L30), not %s" % (
                    p["name"], UNSAFE_PACKAGE_LINTS, mdata.get("lints")))
        elif mdata.get("lints", {}).get("workspace") is not True:
            errs.append("%s: must inherit the workspace lints ([lints] workspace = true)" % p["name"])
        errs += target_errors(p, d, real_root, scripts_allow, layout_rows, seen_scripts)
        for t in p.get("targets", []):
            # every lib, bin and proc-macro root; in the L30 package (deny, not forbid) its
            # build script's root as well
            kinds = set(t.get("kind", []))
            if kinds & {"lib", "rlib", "cdylib", "bin", "proc-macro"} or (
                    p["name"] == UNSAFE_PACKAGE and "custom-build" in kinds):
                unsafe_roots.add(os.path.relpath(os.path.realpath(t["src_path"]), real_root))
        unsafe_dirs.add(d)
    errs += unsafe_errors(real_root, unsafe_dirs, unsafe_roots)
    # every workspace member, approved or not: no feature subsets (L14)
    for pid in sorted(ws_ids):
        try:
            with open(pkgs[pid]["manifest_path"], "rb") as f:
                mdata = tomllib.load(f)
        except (OSError, tomllib.TOMLDecodeError):
            mdata = {}
        errs += feature_errors(pkgs[pid], mdata)
    for f in build_files:
        rel = os.path.relpath(os.path.realpath(f), real_root)
        if rel not in scripts_allow:
            errs.append("build script %s is not approved in %s" % (rel, ALLOWLIST))
        seen_scripts.add(rel)
    for rel, e in sorted(scripts_allow.items()):
        full = os.path.join(real_root, rel)
        if rel not in seen_scripts or not os.path.isfile(full):
            errs.append("allowlist build_script %s: no such build script in the workspace" % rel)
            continue
        if sha256_file(full) != e.get("sha256"):
            errs.append("allowlist build_script %s: sha256 %s differs from approved %s" % (
                rel, sha256_file(full), e.get("sha256")))
        with open(full, "rb") as fh:
            errs += build_script_errors(rel, fh.read().decode("utf-8", "replace"))

    # declared dependencies that cargo did not resolve cannot be verified
    resolved = {p["name"] for p in pkgs.values()}
    for pid in sorted(ws_ids):
        for d in pkgs[pid].get("dependencies", []):
            if d["name"] not in resolved:
                errs.append("%s: declared by %s but not in cargo metadata" % (d["name"], pkgs[pid]["name"]))

    # cross-check cargo tree against cargo metadata
    def ids_to_nv(ids):
        return {(pkgs[i]["name"], pkgs[i]["version"]) for i in ids if i in pkgs}
    all_meta = ids_to_nv(ctx)
    views = {
        "normal": ids_to_nv(i for i, c in ctx.items() if "normal" in c),
        "normal+build": ids_to_nv(i for i, c in ctx.items() if c & {"normal", "build"}),
        "any": all_meta,
        "all": all_meta,
    }
    for name, want in views.items():
        got = trees.get(name)
        if got is None:
            errs.append("cargo tree view %s missing" % name)
        elif got != want:
            errs.append("cargo tree (%s) and cargo metadata disagree: only in tree %s; only in metadata %s" % (
                name, sorted(got - want), sorted(want - got)))
    return sorted(set(errs))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv not in ([], ["check"]):
        print("usage: deps_check.py [check]   (no options: the gate checks this repository only)", file=sys.stderr)
        return 2
    errs = run(ROOT)
    if errs:
        for e in errs:
            print("deps check: FAIL: " + e, file=sys.stderr)
        return 1
    print("deps check: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
