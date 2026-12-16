#!/usr/bin/env python3
"""Dependency gate (D-SCOPE): `vt deps check`.

  scripts/deps_check.py [check]

Takes no options: it always checks the repository it lives in. Tests drive the
same logic through run() with fixture inputs; the gate entry point cannot.

It runs, offline and without touching the lock file,
  cargo metadata --locked --offline --all-features --format-version 1
  cargo tree --locked --offline --all-features -e all --target all
                                                      (and per-kind views)
and fails when:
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
    for pid, p in pkgs.items():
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
        if pid in ws_ids or p.get("source") is None:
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
