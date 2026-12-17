#!/usr/bin/env python3
"""Build gate (D-SCOPE): `vt build check`.

  scripts/build_check.py [check [--keep-binaries DIR]]

Takes no options that change what is checked. --keep-binaries DIR (the full
gate's) names an existing empty directory to receive copies of the verified
binaries, made before the session lock is released. Runs scripts/gate_env.py's preflight first (nothing runs if
it refuses), then cargo fmt --all --check once, then, for each build
configuration in CONFIGS (all features, and default features: the set the gate
compiles), in the controlled environment and a fresh gate-owned target
directory (<root>/target/gate/build-<configuration>):

  1. cargo check --workspace --all-targets -v
  2. cargo clippy --workspace --all-targets -v -- -D warnings
  3. cargo build --workspace --all-targets -v
  4. cargo rustc -p <member> --lib --crate-type staticlib -v
       -- --print native-static-libs      for every library member

Every one of these runs (all with --message-format=json) is inspected the same
way, so nothing the gate compiles escapes the checks:

  Units. Every rustc command cargo printed is reconciled with the units Cargo
  reported (compiler-artifact messages): same crate, source, test flag and
  features, the same number of times. A unit without a command, a command
  without a unit, an unparsable command, a command that is neither the pinned
  rustc (clippy: the pinned clippy-driver running it) nor a build script
  Cargo reported, a missing artifact, or a unit reported fresh that this
  session did not build, fails.

  Arguments. Every compiler command: the pinned rustc, no @response-file, no
  --sysroot, -l only for allowlisted native libraries or a verified L468
  static archive in its producer, only the codegen
  options cargo itself uses (including prefer-dynamic for the private
  proc macros, no link-arg, link-args, linker, ...), and every
  -L (plain, all=, crate=, dependency=, native=, framework=) inside the gate's
  target directory or the pinned toolchain's sysroot, except native= to a
  directory a [[native_lib]] entry approves (`search`). Workspace units also:
  no --cap-lints, no lint flag other than [workspace.lints] and cargo's own
  --force-warn=unused_crate_dependencies, --forbid=unsafe_code present (for
  the one L30 package --deny=unsafe_code instead, and then every crate root
  but deps_check.UNSAFE_FILE must carry #![forbid(unsafe_code)] in its source),
  edition 2024, crate type lib or bin (staticlib in step 4; rlib + cdylib for
  the core library, deps_check.CORE_LIB_ROOT, L34).

  Rust crate inputs. Every --extern path, and every Rust crate file (.rlib,
  .rmeta, a shared object carrying Rust metadata) in a directory a crate-capable
  -L names, must be an artifact Cargo reported in this session for an approved
  package: a workspace member or an allowlisted registry package (name,
  version, source), or a member of deps_check's exact private L468 graph.
  Private --externs require the resolved direct edge and crate name. Only
  core may name ruhtsjdk. Transitive inputs require dependency search paths
  in a unit that actually depends on them.

  Ownership after expansion. rustc's dep-info of every workspace compilation
  (<out-dir>/<crate><extra-filename>.d) is the list of source files the
  compiler actually read, after include!, #[path], cfg_attr and macro
  expansion, in that configuration. Every file listed must be a regular file
  inside the repository, reached without symlinks, owned by a row
  (layout/ownership.tsv, layout/modules.tsv) or generated, and no two of them
  may be the same file (device, inode).

  Native outcome. Every artifact Cargo reported, once per session: ELF files
  through readelf -d (NEEDED on NATIVE_BASE plus [[native_lib]] entries), nm
  and nm -D (executables must keep a symbol table); archives (rlibs and the
  static libraries) member by member: `ar t`, then nm on every member
  object, so a bundled native object is seen even when native-static-libs
  omits it; Rust metadata files by their magic. No unmangled (non-Rust)
  symbol may match SYMBOL_RE (zlib, deflate/inflate, libdeflate, ISA-L, htslib,
  BGZF, lzma, lz4, zstd, bzip2, brotli, snappy, curl) unless the pinned
  toolchain's own sysroot defines it or the L468 evidence below accounts
  for it. Check bundled archives by package, build-script output, link
  flags, member names and bytes. Check the Rust imports and linked ELF
  definitions against that evidence. Any inspection tool that fails, or an
  artifact of a kind the gate cannot inspect, fails the gate.
  native-static-libs of every static library must be on the native allowlist.

Prints `build check: artifact <bin name> <path> sha256 <hex>` for every binary
target of the default-features build, hashed while the session lock is held.
With --keep-binaries DIR, <path> is DIR/<bin name>: the binary is copied there
and the copy hashed (and compared with the original) while the lock is still
held, so a concurrent build check that replaces target/gate/ afterwards cannot
take away or swap the verified file.
"""
import collections
import hashlib
import json
import os
import re
import shlex
import shutil
import stat
import subprocess
import sys
import tempfile
import tomllib

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import deps_check  # noqa: E402
import gate_env  # noqa: E402
import gen_layout  # noqa: E402
import rust_lex  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
# The build configurations the gate compiles (lead decision, round 3).
CONFIGS = (("all-features", ["--all-features"]), ("default", []))
PRODUCTION = "default"  # the configuration whose binaries the gate reports
# Native libraries any build may need (normalised names, see deps_check.native_name):
# glibc, libm, libgcc_s, the dynamic loader, libpthread and libdl (lead's list),
# plus librt and libutil, which the pinned std itself requests in
# native-static-libs ("-lgcc_s -lutil -lrt -lpthread -lm -ldl -lc").
# libjvm is not here: S0A adds it as a [[native_lib]] entry when the lead approves.
NATIVE_BASE = frozenset(("c", "m", "gcc_s", "ld-linux-x86-64", "pthread", "dl", "rt", "util"))
# Exported APIs of compression and format libraries. Applied to unmangled
# (non-Rust) symbols only: Rust code is governed by ownership and the crate
# allowlist, and a Rust path such as picard::nio::picard_hts_path is not a
# native library.
SYMBOL_RE = re.compile(r"deflate|inflate|zlib|bgzf|isal_|(?:^|[^a-z])isal(?:[^a-z]|$)|(?:^|[^a-z])hts_|"
                       r"lzma_|lz4f?_|zstd_|zdict_|bz2_|brotli(?:decoder|encoder)|snappy|curl_", re.I)
RUST_SYMBOL_RE = re.compile(r"^_ZN\S*17h[0-9a-f]{16}E|^_R[0-9A-Za-z_]")
CRATE_EXTS = (".rlib", ".rmeta", ".so", ".dylib", ".dll")
CODEGEN_OK = frozenset("""
embed-bitcode debuginfo metadata extra-filename incremental opt-level debug-assertions overflow-checks
strip split-debuginfo codegen-units panic lto force-frame-pointers
""".split())
VALUE_FLAGS = frozenset("""
--crate-name --edition --error-format --json --crate-type --emit --check-cfg --cfg --out-dir -L -l --extern
-C --codegen --cap-lints -A -W -D -F --allow --warn --deny --forbid --force-warn --target --diagnostic-width
-Z -o --print --sysroot --remap-path-prefix --crate-attr
""".split())
LINT_FLAGS = {"-A": "--allow", "-W": "--warn", "-D": "--deny", "-F": "--forbid", "--allow": "--allow",
              "--warn": "--warn", "--deny": "--deny", "--forbid": "--forbid", "--force-warn": "--force-warn"}
CARGO_OWN_LINTS = frozenset((("--force-warn", "unused_crate_dependencies"),))
WS_FLAGS_OK = frozenset("""
--crate-name --edition --error-format --json --crate-type --emit --check-cfg --cfg --out-dir -L -l --extern
-C --codegen --test --diagnostic-width
""".split()) | frozenset(LINT_FLAGS)
SEARCH_KINDS = ("dependency", "crate", "native", "framework", "all")
CRATE_SEARCH_KINDS = ("dependency", "crate", "all")


# ----------------------------------------------------------------------------- rustc command lines

def rustc_commands(stderr):
    """(argv, errors) of every command cargo -v reports as Running. An
    unparsable command line is an error, never skipped."""
    out, errs = [], []
    for line in stderr.splitlines():
        m = re.match(r"^\s*Running `(.*)`\s*$", line)
        if m:
            try:
                out.append(shlex.split(m.group(1)))
            except ValueError as e:
                errs.append("cannot parse the command cargo ran (%s): %s" % (e, m.group(1)[:300]))
    return out, errs


def parse_args(argv):
    """[(flag, value)] for one rustc argv; positional arguments have flag None."""
    out, i = [], 1
    while i < len(argv):
        a = argv[i]
        if a.startswith("--") and "=" in a:
            f, v = a.split("=", 1)
            out.append((f, v))
            i += 1
        elif a in VALUE_FLAGS:
            out.append((a, argv[i + 1] if i + 1 < len(argv) else None))
            i += 2
        elif len(a) > 2 and a[:2] in ("-C", "-L", "-l", "-A", "-W", "-D", "-F", "-Z", "-o"):
            out.append((a[:2], a[2:]))
            i += 1
        elif a.startswith("-"):
            out.append((a, None))
            i += 1
        else:
            out.append((None, a))
            i += 1
    return out


def search_path(v):
    """(kind, path) of an -L value: KIND=PATH, or a plain PATH (kind all)."""
    if "=" in v and v.split("=", 1)[0] in SEARCH_KINDS:
        return tuple(v.split("=", 1))
    return "all", v


def expected_lints(root):
    with open(os.path.join(root, "Cargo.toml"), "rb") as f:
        lints = tomllib.load(f).get("workspace", {}).get("lints", {}) or {}
    exp = set()
    for tool_name, table in lints.items():
        for lint, v in (table or {}).items():
            level = v if isinstance(v, str) else (v or {}).get("level")
            exp.add(("--" + str(level), lint if tool_name == "rust" else "%s::%s" % (tool_name, lint)))
    return exp


def under(path, base):
    return path == base or path.startswith(base + os.sep)


class Command:
    """One compiler command cargo ran: its arguments and unit identity."""

    def __init__(self, argv, root):
        self.argv = argv
        self.args = parse_args(argv)
        self.name = next((v for f, v in self.args if f == "--crate-name"), "?")
        src = next((v for f, v in self.args if f is None and v.endswith(".rs")), "")
        self.src = os.path.realpath(os.path.join(root, src)) if src else ""
        self.test = any(f == "--test" for f, _ in self.args)
        self.features = tuple(sorted(v[len('feature="'):-1] for f, v in self.args
                                     if f == "--cfg" and v and v.startswith('feature="') and v.endswith('"')))
        self.out_dir = next((v for f, v in self.args if f == "--out-dir"), None)
        self.extra = next((v.split("=", 1)[1] for f, v in self.args if f in ("-C", "--codegen") and v
                           and v.startswith("extra-filename=")), "")
        self.emit = next((v for f, v in self.args if f == "--emit"), "")
        self.ctypes = [v for f, v in self.args if f == "--crate-type"]

    def key(self):
        return (self.name, self.src, self.test, self.features)


def unit_key(m):
    t = m["target"]
    return (t["name"].replace("-", "_"), os.path.realpath(t["src_path"]), bool(m["profile"].get("test")),
            tuple(sorted(m.get("features") or [])))


def audit(cmd, ctx, ws, step, graph=None, pid=None):
    """Errors in one compiler command line."""
    errs = []
    root, target = ctx["root"], ctx["target"]
    rel = os.path.relpath(cmd.src, root) if under(cmd.src, root) else cmd.src
    where = "rustc for %s (%s)" % (cmd.name, rel)
    links = graph.links(pid, cmd) if graph else ()
    if links and tuple(v for f, v in cmd.args if f == "-l") != links:
        errs.append("%s: wrong bundled native links for %s" % (where, pid))
    for a in cmd.argv[1:]:
        if a.startswith("@"):
            errs.append("%s: response file argument %s" % (where, a))
    for f, v in cmd.args:
        if f == "-l" and v is not None:
            n = deps_check.native_name(v)
            if n not in ctx["natives"] and v not in links:
                errs.append("%s: links native library %s, not on the native allowlist" % (where, v))
        if f in ("-C", "--codegen") and v is not None:
            key = v.split("=", 1)[0].replace("_", "-")
            if (graph and pid in graph.private and cmd.ctypes == ["proc-macro"]
                    and f == "-C" and v == "prefer-dynamic"):
                continue
            if key not in CODEGEN_OK:
                errs.append("%s: codegen option -C %s is not one cargo uses for this build" % (where, v))
        if f == "--sysroot":
            errs.append("%s: --sysroot %s; the gate uses the pinned toolchain's own sysroot" % (where, v))
        if f == "-L":
            if v is None:
                errs.append("%s: -L without a directory" % where)
                continue
            kind, d = search_path(v)
            p = os.path.realpath(d)
            if under(p, target) or under(p, ctx["sysroot"]):
                continue
            if kind == "native" and p in ctx["search_dirs"]:
                continue
            errs.append("%s: -L %s points outside the gate's target directory and the toolchain's sysroot" % (
                where, v))
        if f == "--extern" and (v is None or "=" not in v):
            if not (v == "proc_macro" and "proc-macro" in cmd.ctypes):
                errs.append("%s: --extern %s without a path in this build" % (where, v))
    if not ws:
        return errs
    lints = set()
    for f, v in cmd.args:
        if f is None:
            continue
        if f == "--print" and v == "native-static-libs" and step == "staticlib":
            continue
        if f not in WS_FLAGS_OK:
            errs.append("%s: argument %s%s is not allowed for a workspace unit" % (where, f, "" if v is None else " " + v))
        if f in LINT_FLAGS:
            lints.add((LINT_FLAGS[f], v))
        if f == "--edition" and v != "2024":
            errs.append("%s: edition %s; workspace units must be edition 2024" % (where, v))
        if f == "--crate-type" and v not in ("lib", "bin"):
            ok = ((v == "proc-macro" and (rel, cmd.name) in ctx["macros"]) or (v == "staticlib" and step == "staticlib")
                  or (v in deps_check.CORE_LIB_CRATE_TYPES and rel == deps_check.CORE_LIB_ROOT
                      and cmd.name == deps_check.CORE_LIB_NAME))
            if not ok:
                errs.append("%s: crate type %s; workspace units are lib or bin" % (where, v))
    # Lead rulings L30 and L34: the units of deps_check.UNSAFE_PACKAGE get
    # --deny=unsafe_code (its package lints) instead of the workspace's --forbid,
    # so that its two files deps_check.UNSAFE_FILES can allow unsafe code; each of
    # its other target roots must forbid unsafe code in its own source, except
    # the core library root, which denies it and forbids it on every module but
    # `jni` (deps_check.core_lib_root_errors).
    special = under(cmd.src, os.path.join(root, deps_check.UNSAFE_PACKAGE_DIR))
    want = ctx["lints"]
    if special:
        want = (want - {("--forbid", "unsafe_code")}) | {("--deny", "unsafe_code")}
    extra = lints - want - CARGO_OWN_LINTS
    for f, v in sorted(extra, key=str):
        errs.append("%s: lint flag %s=%s is not from [workspace.lints]%s" % (
            where, f, v, " or the L30 package lints" if special else ""))
    if not special and ("--forbid", "unsafe_code") not in lints:
        errs.append("%s: --forbid=unsafe_code is missing" % where)
    if special:
        if ("--deny", "unsafe_code") not in lints:
            errs.append("%s: --deny=unsafe_code is missing (L30 package lints)" % where)
        if rel not in deps_check.UNSAFE_FILES:
            try:
                with open(cmd.src, "rb") as fh:
                    src = rust_lex.Source(fh.read().decode("utf-8", "replace"))
                if rel == deps_check.CORE_LIB_ROOT and cmd.name == deps_check.CORE_LIB_NAME:
                    errs += ["%s: %s" % (where, e) for e in deps_check.core_lib_root_errors(rel, src)]
                    ok = True
                else:
                    ok = deps_check.has_inner_attr(src, "forbid", "unsafe_code")
            except (OSError, rust_lex.LexError):
                ok = False
            if not ok:
                errs.append("%s: the crate root must carry #![forbid(unsafe_code)] (L30): only %s may allow "
                            "unsafe code (and %s, L34)" % (where, deps_check.UNSAFE_FILE, deps_check.JNI_FILE))
    return errs


# ----------------------------------------------------------------------------- dep-info

def parse_depinfo(text):
    """Dependencies of a Makefile-style dep-info file: every right-hand side,
    and the left-hand side of every empty rule (rustc's phony targets)."""
    deps = []
    text = text.replace("\\\n", " ")
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        m = re.match(r"^((?:[^:\\]|\\.)*):(?:\s|$)(.*)$", line)
        if not m:
            continue
        lhs, rhs = m.group(1), m.group(2)

        def words(s):
            return [w.replace("\\ ", " ") for w in re.findall(r"(?:\\.|[^\s\\])+", s)]
        r = words(rhs)
        deps += r if r else words(lhs)
    return deps


def depinfo_errors(root, units, allowed):
    """units: [(label, [dep-info paths])]."""
    errs, ident = [], {}
    for label, dfiles in units:
        if not dfiles:
            errs.append("%s: rustc wrote no dep-info" % label)
        for df in dfiles:
            try:
                with open(df, "rb") as f:
                    deps = parse_depinfo(f.read().decode("utf-8", "replace"))
            except OSError as e:
                errs.append("%s: cannot read its dep-info %s: %s" % (label, df, e))
                continue
            for d in deps:
                full = os.path.normpath(os.path.join(root, d))
                rel = os.path.relpath(full, root)
                where = "%s read %s" % (label, d)
                if rel.startswith(".." + os.sep) or rel == "..":
                    errs.append("%s: outside the repository" % where)
                    continue
                try:
                    st = os.lstat(full)
                except FileNotFoundError:
                    errs.append("%s: no longer exists" % where)
                    continue
                if not stat.S_ISREG(st.st_mode):
                    errs.append("%s: not a regular file" % where)
                    continue
                if os.path.realpath(full) != full:
                    errs.append("%s: reached through a symlink" % where)
                if rel not in allowed:
                    errs.append("%s: not owned (no ownership or module row, not generated)" % where)
                key = (st.st_dev, st.st_ino)
                if ident.setdefault(key, rel) != rel:
                    errs.append("%s: same file (device, inode) as %s" % (where, ident[key]))
    return errs


# ----------------------------------------------------------------------------- native outcome

def tool(args):
    try:
        p = subprocess.run(args, capture_output=True, text=True, env={"PATH": gate_env.SYSTEM_PATH, "LC_ALL": "C"})
    except OSError as e:
        return 127, "", str(e)
    return p.returncode, p.stdout, p.stderr


def symbols(text):
    out = []
    for line in text.splitlines():
        parts = line.split()
        if not parts or line.endswith(":"):
            continue
        out.append(parts[-1])
    return out


def denied(sym):
    return not RUST_SYMBOL_RE.match(sym) and SYMBOL_RE.search(sym) is not None


def sysroot_symbols(tc, host):
    lib = os.path.join(os.path.dirname(tc), "lib", "rustlib", host, "lib")
    names = set()
    for f in sorted(os.listdir(lib)):
        if f.endswith((".rlib", ".a")):
            _, out, _ = tool(["nm", "--defined-only", os.path.join(lib, f)])
            names |= {s for s in symbols(out) if denied(s)}
    return names


def file_kind(p):
    """'elf', 'ar', 'rmeta' (rustc metadata) or None; raises OSError if unreadable."""
    with open(p, "rb") as f:
        head = f.read(8)
    if head.startswith(b"\x7fELF"):
        return "elf"
    if head.startswith(b"!<arch>\n"):
        return "ar"
    if head.startswith(b"rust") or (head == b"" and p.endswith(".rmeta")):
        return "rmeta"  # rustc metadata; rustc writes an empty .rmeta where the metadata lives in the rlib
    return None


def ar_members(data):
    """[(name, bytes)] of a GNU/SysV ar archive, in order (duplicates kept)."""
    if not data.startswith(b"!<arch>\n"):
        raise ValueError("not an ar archive")
    pos, longnames, out = 8, b"", []
    while pos < len(data):
        if pos + 60 > len(data):
            raise ValueError("truncated member header at %d" % pos)
        hdr = data[pos:pos + 60]
        if hdr[58:60] != b"`\n":
            raise ValueError("bad member header at %d" % pos)
        name = hdr[:16].decode("ascii", "replace").rstrip()
        size = int(hdr[48:58].decode("ascii").strip())
        body = data[pos + 60:pos + 60 + size]
        if len(body) != size:
            raise ValueError("truncated member at %d" % pos)
        pos += 60 + size + (size & 1)
        if name in ("/", "/SYM64/"):
            continue
        if name == "//":
            longnames = body
            continue
        if name.startswith("/") and name[1:].isdigit():
            off = int(name[1:])
            end = longnames.find(b"/\n", off)
            name = longnames[off:end if end >= 0 else None].decode("utf-8", "replace")
        elif name.startswith("#1/"):
            n = int(name[3:])
            name, body = body[:n].rstrip(b"\0").decode("utf-8", "replace"), body[n:]
        elif name.endswith("/"):
            name = name[:-1]
        out.append((name, body))
    return out


def read_archive(p):
    """Read all members, including duplicates, and cross-check with ar."""
    errs = []
    rc, out, err = tool(["ar", "t", p])
    if rc:
        return ["%s: ar t failed (exit %d): %s" % (p, rc, err.strip()[:300])], []
    listed = out.splitlines()
    try:
        with open(p, "rb") as f:
            members = ar_members(f.read())
    except (OSError, ValueError) as e:
        return ["%s: cannot read the archive members: %s" % (p, e)], []
    if [m for m, _ in members] != listed:
        errs.append("%s: ar t lists %d members, the archive holds %d (%s)" % (
            p, len(listed), len(members), "names differ" if len(listed) == len(members) else "count differs"))
    return errs, members


def archive_symbol_errors(p, sys_syms, scratch, graph=None, pid=None):
    """`ar t`, then nm on every member object; returns (errors, symbols seen)."""
    errs, members = read_archive(p)
    matched = set()
    if graph:
        e, matched = graph.archive_members(p, pid, members)
        errs += e
    d = tempfile.mkdtemp(prefix="ar-", dir=scratch)
    files, names = [], {}
    for i, (name, body) in enumerate(members):
        if body.startswith(b"!<arch>\n"):
            inner = os.path.join(d, "%d.a" % i)
            with open(inner, "wb") as f:
                f.write(body)
            e, _ = archive_symbol_errors(inner, sys_syms, scratch)
            errs += [x.replace(inner, "%s(%s)" % (p, name)) for x in e]
            continue
        if not body.startswith(b"\x7fELF"):
            errs.append("%s(%s): member is not an object file the gate can inspect" % (p, name))
            continue
        f = os.path.join(d, str(i))
        with open(f, "wb") as fh:
            fh.write(body)
        files.append(f)
        names[f] = name
    seen = []
    for i in range(0, len(files), 200):
        batch = files[i:i + 200]
        rc, out, err = tool(["nm", "-A", "-S"] + batch)
        if rc:
            errs.append("%s: nm failed on its members (exit %d): %s" % (p, rc, err.strip()[:300]))
            continue
        bad = collections.defaultdict(set)
        for line in out.splitlines():
            fpath, _, rest = line.partition(":")
            parts = rest.split()
            if not parts or fpath not in names:
                continue
            sym = parts[-1]
            seen.append(sym)
            if denied(sym) and sym not in sys_syms:
                member = names[fpath]
                if member in matched and graph.object_symbol(p, member, parts):
                    continue
                bad[member].add(sym)
        for member, syms in sorted(bad.items()):
            native = not member.endswith(".rcgu.o")
            errs.append("%s(%s): %scompression or format library symbols %s" % (
                p, member, "bundled native object with " if native else "", ", ".join(sorted(syms)[:8])))
    shutil.rmtree(d, ignore_errors=True)
    return errs, seen


def native_errors(paths, natives, sys_syms, scratch=None, graph=None, reported=None):
    """Native outcome of every artifact path; every inspection must succeed."""
    errs = []
    scratch = scratch or tempfile.gettempdir()
    reported = reported or {}

    def order(p):
        # Establish the object evidence before checking importers and links.
        name = graph.name(reported.get(p)) if graph else None
        return (0 if name in BUNDLES else 1 if name == "libdeflater" else 2, p)

    for p in sorted(paths, key=order):
        pid = reported.get(p)
        try:
            kind = file_kind(p)
        except OSError as e:
            errs.append("%s: artifact missing or unreadable: %s" % (p, e))
            continue
        if kind == "rmeta":
            continue
        if kind is None:
            errs.append("%s: artifact of a kind the gate cannot inspect" % p)
            continue
        if kind == "ar":
            e, _ = archive_symbol_errors(p, sys_syms, scratch, graph, pid)
            errs += e
            continue
        rc, out, err = tool(["readelf", "-d", p])
        if rc:
            errs.append("%s: readelf -d failed (exit %d): %s" % (p, rc, err.strip()[:300]))
        for m in re.finditer(r"\(NEEDED\)\s+Shared library: \[([^\]]+)\]", out):
            n = deps_check.native_name(m.group(1))
            if n not in natives:
                errs.append("%s: NEEDED %s is not on the native allowlist" % (p, m.group(1)))
        rc, out, err = tool(["nm", "-S", p])
        if rc:
            errs.append("%s: nm failed (exit %d): %s" % (p, rc, err.strip()[:300]))
        allowed = graph.linked_symbols(p, pid) if graph else collections.Counter()
        bad, seen = set(), False
        for line in out.splitlines():
            parts = line.split()
            if not parts or line.endswith(":"):
                continue
            seen = True
            sym = parts[-1]
            if denied(sym) and sym not in sys_syms:
                if len(parts) == 4 and allowed[symbol_key(parts)] > 0:
                    allowed[symbol_key(parts)] -= 1
                else:
                    bad.add(sym)
        if not seen:
            errs.append("%s: no symbol table; the gate cannot inspect a stripped artifact" % p)
        rc, dout, derr = tool(["nm", "-D", p])
        if rc:
            errs.append("%s: nm -D failed (exit %d): %s" % (p, rc, derr.strip()[:300]))
        bad = sorted(bad | {s for s in symbols(dout) if denied(s) and s not in sys_syms})
        if bad:
            errs.append("%s: compression or format library symbols %s%s" % (
                p, ", ".join(bad[:8]), " and %d more" % (len(bad) - 8) if len(bad) > 8 else ""))
    return errs


def static_lib_errors(text, label, natives):
    m = re.search(r"native-static-libs: (.*)", text)
    if not m:
        return ["%s: rustc printed no native-static-libs" % label]
    errs = []
    for flag in m.group(1).split():
        if not flag.startswith("-l"):
            errs.append("%s: native-static-libs has %s, not a -l flag" % (label, flag))
        elif deps_check.native_name(flag) not in natives:
            errs.append("%s: native-static-libs needs %s, not on the native allowlist" % (label, flag))
    return errs


def rust_dylib(p):
    """True if a shared object carries Rust crate metadata (a .rustc section)."""
    rc, out, _ = tool(["readelf", "-S", "-W", p])
    return rc != 0 or ".rustc" in out


# ----------------------------------------------------------------------------- one session

def messages(stdout):
    out = []
    for line in stdout.splitlines():
        try:
            out.append(json.loads(line))
        except ValueError:
            pass
    return out


def failure(what, p):
    rendered = []
    for m in messages(p.stdout):
        if m.get("reason") == "compiler-message" and m["message"].get("level") in ("error", "error: internal compiler error"):
            rendered.append(m["message"].get("rendered") or m["message"].get("message"))
    detail = "\n".join(rendered) or p.stderr.strip()[-4000:]
    return "%s:\n%s" % (what if what.split(" [")[0].endswith("failed") else what + " failed", detail)


def approved_packages(meta, allow):
    """Package ids the gate accepts as Rust crate inputs: workspace members and
    registry packages whose exact name, version and source are allowlisted."""
    ok = set(meta.get("workspace_members", []))
    for p in meta["packages"]:
        e = allow.get((p["name"], p["version"]))
        if e and p.get("source") and e.get("source") == p["source"]:
            ok.add(p["id"])
    return ok


# L468 does not extend the native allowlist. These are the exact outputs of
# the pinned packages on the gate host, relative to Cargo's build-script
# OUT_DIR. Package identities (including the checksums) come exclusively
# from deps_check.ruhtsjdk_closure. A different build needs a new review.
BUNDLES = {
    "libdeflate-sys": ("lib", {
        "static=deflate": """
            cb5e8c75962d7836-cpu_features.o 23775c90b81181b0-cpu_features.o
            409ab19b05e0b730-adler32.o 409ab19b05e0b730-crc32.o
            409ab19b05e0b730-deflate_compress.o 409ab19b05e0b730-deflate_decompress.o
            409ab19b05e0b730-gzip_compress.o 409ab19b05e0b730-gzip_decompress.o
            409ab19b05e0b730-utils.o 409ab19b05e0b730-zlib_compress.o
            409ab19b05e0b730-zlib_decompress.o""".split(),
    }),
    "ring": ("", {
        "static=ring_core_0_17_14_": """
            b9fed4bd5e786284-curve25519.o 2b18790154092d07-aes_nohw.o
            20d6a080d7761227-montgomery.o 20d6a080d7761227-montgomery_inv.o
            abdfa25550f18ac7-ecp_nistz.o abdfa25550f18ac7-gfp_p256.o
            abdfa25550f18ac7-gfp_p384.o abdfa25550f18ac7-p256.o
            9fa4cd275cb9daeb-limbs.o 8948ea8e62ee340e-mem.o
            e288d65bf9bc9ef0-poly1305.o 8948ea8e62ee340e-crypto.o
            8948ea8e62ee340e-cpu_intel.o b9fed4bd5e786284-curve25519_64_adx.o
            1d2c4b69585b25ac-fiat_curve25519_adx_mul.o 1d2c4b69585b25ac-fiat_curve25519_adx_square.o
            abdfa25550f18ac7-p256-nistz.o 4f701d2e06800872-chacha-x86_64-elf.o
            4f701d2e06800872-aes-gcm-avx2-x86_64-elf.o 4f701d2e06800872-aesni-gcm-x86_64-elf.o
            4f701d2e06800872-aesni-x86_64-elf.o 4f701d2e06800872-ghash-x86_64-elf.o
            4f701d2e06800872-vpaes-x86_64-elf.o 4f701d2e06800872-x86_64-mont-elf.o
            4f701d2e06800872-x86_64-mont5-elf.o 4f701d2e06800872-p256-x86_64-asm-elf.o
            4f701d2e06800872-sha512-x86_64-elf.o 4f701d2e06800872-chacha20_poly1305_x86_64-elf.o
            4f701d2e06800872-sha256-x86_64-elf.o""".split(),
        "static=ring_core_0_17_14__test": ["8948ea8e62ee340e-constant_time_test.o"],
    }),
}
# The one Rust object importing libdeflate. Only undefined references to
# definitions actually found in this build's libdeflate.a are expected.
DEFLATE_CALLER = "libdeflater-915539417ad2c691.libdeflater.4f82697bdf8fa4c5-cgu.0.rcgu.o"


def private_graph(root, meta):
    pkgs = {p["id"]: p for p in meta["packages"]}
    nodes = {n["id"]: n for n in meta["resolve"]["nodes"]}
    lock, error = deps_check.load_lock(root)
    if error:
        return None, [error]
    ws = set(meta["workspace_members"])
    private, errors = deps_check.ruhtsjdk_closure(root, pkgs, nodes, ws, lock)
    if errors:
        return None, errors
    return PrivateGraph(private, pkgs, nodes, ws), []


class PrivateGraph:
    """Session-local evidence. A package id alone never authorizes an input."""

    def __init__(self, private, pkgs, nodes, ws):
        self.private, self.pkgs, self.nodes, self.ws = private, pkgs, nodes, ws
        self.outputs = {}  # private build-script OUT_DIR -> producer
        self.paths = {}  # exact native search directory -> producer
        self.objects = {}  # member -> (producer, sha256)
        self.definitions = collections.Counter()  # ELF name, type, size from the C objects
        self.bundled = set()  # producers whose rlib carried all their objects
        self.scopes = {}  # artifact -> private packages in the unit's actual inputs

    def name(self, pid):
        return self.pkgs[pid]["name"] if pid in self.private else None

    def inputs(self, pid, cmd, reported):
        """Direct edges by extern name, and transitive dependency search scope.
        Build scripts only get build edges, never the package's normal edges."""
        kinds = {"build"} if cmd.name == "build_script_build" else {None}
        if cmd.test:
            kinds.add("dev")
        direct = {(d["name"], d["pkg"]) for d in self.nodes.get(pid, {}).get("deps", [])
                  if any(k["kind"] in kinds for k in d["dep_kinds"])}
        todo = []
        for f, v in cmd.args:
            if f == "--extern" and v and "=" in v:
                name, path = v.split("=", 1)
                dep = reported.get(os.path.realpath(path))
                if (name, dep) in direct:
                    todo.append(dep)
        seen = set()
        while todo:
            dep = todo.pop()
            if dep not in seen:
                seen.add(dep)
                todo.extend(d["pkg"] for d in self.nodes[dep]["deps"]
                            if any(k["kind"] is None for k in d["dep_kinds"]))
        return direct, seen & self.private

    def script_errors(self, m, target, script_ids):
        pid = m["package_id"]
        name = self.name(pid)
        if not name:
            return []
        out = m["out_dir"]
        if (pid not in script_ids or not os.path.isdir(out) or os.path.realpath(out) != out
                or os.path.dirname(os.path.dirname(out)) != os.path.join(target, "debug", "build", name)
                or os.path.basename(out) != "out"):
            return ["%s: unverified build script output %s" % (pid, out)]
        self.outputs[out] = pid
        if name not in BUNDLES:
            if m["linked_paths"] or m["linked_libs"]:
                return ["%s: unexpected native build script output" % pid]
            return []
        subdir, libs = BUNDLES[name]
        d = os.path.join(out, subdir) if subdir else out
        if (m["linked_paths"] != ["native=" + d] or m["linked_libs"] != list(libs)
                or os.path.realpath(d) != d):
            return ["%s: unexpected native search path or libraries from build script" % pid]
        for flag, expected in libs.items():
            path = os.path.join(d, "lib" + flag.removeprefix("static=") + ".a")
            if not os.path.isfile(path) or os.path.realpath(path) != path:
                return ["%s: missing or symlinked bundled library %s" % (pid, path)]
            errors, members = read_archive(path)
            if errors:
                return errors
            if [n for n, _ in members] != expected:
                return ["%s: unexpected archive members in %s" % (pid, path)]
            for n, body in members:
                obj = (pid, hashlib.sha256(body).digest())
                if self.objects.setdefault(n, obj) != obj:
                    return ["%s(%s): bundled object changed during the build" % (path, n)]
        self.paths[d] = pid
        return []

    def links(self, pid, cmd):
        """Only a producing library may request the exact static links.
        Require its own search directory, without an earlier substitute."""
        name = self.name(pid)
        if name not in BUNDLES or cmd.ctypes != ["lib"] or cmd.name != name.replace("-", "_"):
            return ()
        paths = [search_path(v) for f, v in cmd.args if f == "-L" and v]
        native = [(k, d) for k, d in paths if k in ("native", "all")]
        if len(native) != 1 or native[0][0] != "native" or self.paths.get(native[0][1]) != pid:
            return ()
        return tuple(BUNDLES[name][1])

    def archive_members(self, path, pid, members):
        """Bind native code by package, member name AND contents. Staticlibs
        may copy only objects already checked in the producer's own rlib."""
        expected = {}
        if path.endswith(".rlib"):
            expected = {n: item for n, item in self.objects.items() if item[0] == pid}
        elif path.endswith(".a") and pid in self.ws:
            expected = {n: item for n, item in self.objects.items()
                        if item[0] in self.scopes.get(path, ()) and item[0] in self.bundled}
        errs, matched = [], set()
        for n, body in members:
            if n == DEFLATE_CALLER and self.name(pid) == "libdeflater" and path.endswith(".rlib"):
                self.objects[n] = expected[n] = (pid, hashlib.sha256(body).digest())
            if n in expected and n not in matched and hashlib.sha256(body).digest() == expected[n][1]:
                matched.add(n)
            elif n in self.objects or (pid in self.private and n not in ("lib.rmeta", "lib.rmeta-link")
                                       and not n.endswith(".rcgu.o")):
                errs.append("%s(%s): native object does not match the build output of its package %s" %
                            (path, n, pid))
        for n in sorted(expected.keys() - matched):
            errs.append("%s: missing bundled object %s from %s" % (path, n, expected[n][0]))
        if not errs and matched and path.endswith(".rlib"):
            self.bundled.add(pid)
        return errs, matched

    def object_symbol(self, path, member, fields):
        """Called only after checking this exact member against its producer."""
        owner = self.name(self.objects[member][0])
        if owner == "libdeflate-sys":
            if path.endswith(".rlib") and len(fields) == 4:
                self.definitions[symbol_key(fields)] += 1
            return True
        if owner == "libdeflater" and fields[:-1] == ["U"]:
            return any(key[0] == fields[-1] for key in self.definitions)
        return False  # ring has no compression-symbol exception

    def linked_symbols(self, path, pid):
        # A linked ELF has no archive headers. Require the actual dependency
        # and native search path, then compare each definition (including
        # local symbols) by name, type, size and multiplicity. Never extend
        # the dynamic symbol, NEEDED or native-static-libs allowlists.
        if pid in self.ws and any(self.name(i) == "libdeflate-sys"
                                  for i in self.scopes.get(path, set()) & self.bundled):
            return self.definitions.copy()
        return collections.Counter()


def symbol_key(fields):
    # nm -S: address, size, type, name. A link may make a symbol local.
    return fields[-1], fields[-2].lower(), fields[-3]


class Inspector:
    """Runs cargo steps in one session and applies every check to each run."""

    def __init__(self, s, ctx, ws_ids, approved, allowed, sys_syms, config, graph):
        self.s, self.ctx, self.ws_ids, self.approved = s, ctx, ws_ids, approved
        self.allowed, self.sys_syms, self.config = allowed, sys_syms, config
        self.reported = {}  # realpath of every artifact Cargo reported -> package id
        self.scripts = set()  # realpaths of build-script executables Cargo reported
        self.graph = graph
        self.scanned = set()
        self.errs = []
        self.scratch = os.path.join(s.dir, "inspect")
        os.makedirs(self.scratch, exist_ok=True)

    def run(self, step, label, args):
        """Run one cargo step with -v and JSON messages; inspect it. Returns the
        process, or None if cargo failed (its failure is recorded)."""
        cut = args.index("--") if "--" in args else len(args)
        p = self.s.cargo(args[:cut] + ["-v", "--message-format=json"] + args[cut:])
        if p.returncode:
            self.errs.append(failure("%s failed [%s]" % (label, self.config), p))
            return None
        label = "%s [%s]" % (label, self.config)
        msgs = messages(p.stdout)
        arts = [m for m in msgs if m.get("reason") == "compiler-artifact"]
        cmds, e = rustc_commands(p.stderr)
        self.errs += ["%s: %s" % (label, x) for x in e]
        # Cargo is quiescent during this inspection. Cache directory contents
        # and readelf results only until the next cargo invocation.
        self.crate_dirs = {}
        self.real_paths = {}
        built = []
        for m in arts:
            files = [os.path.realpath(f) for f in m.get("filenames", []) + ([m["executable"]] if m.get("executable") else [])]
            pid = m["package_id"]
            if pid not in self.approved and pid not in self.graph.private:
                self.errs.append("%s: artifact belongs to %s, not an approved package" % (label, pid))
            if pid in self.graph.private:
                if (m["target"] not in self.graph.pkgs[pid]["targets"]
                        or any(not under(f, self.ctx["target"]) for f in files)
                        or any(os.path.realpath(f) != f for f in m["filenames"])):
                    self.errs.append("%s: unexpected private artifact for %s" % (label, pid))
            for f in files:
                if f in self.reported and self.reported[f] != pid:
                    self.errs.append("%s: two packages reported %s" % (label, f))
            if m.get("fresh"):
                stale = [f for f in files if self.reported.get(f) != pid]
                if stale:
                    self.errs.append("%s: %s reported fresh, but this session did not build %s" % (
                        label, m["target"]["name"], ", ".join(stale)))
                continue
            built.append(m)
            for f in files:
                self.reported[f] = m["package_id"]
                if m["target"]["kind"] == ["custom-build"]:
                    self.scripts.add(f)
        script_ids = {self.reported[f] for f in self.scripts}
        for m in msgs:
            if m.get("reason") == "build-script-executed":
                self.errs += ["%s: %s" % (label, x) for x in
                              self.graph.script_errors(m, self.ctx["target"], script_ids)]
        compiles = []
        for argv in cmds:
            prog = os.path.realpath(argv[0]) if argv else ""
            if "--crate-name" in argv or any(a.startswith("--crate-name=") for a in argv):
                if prog == self.ctx["clippy"] and step == "clippy" and len(argv) > 1:
                    argv = argv[1:]
                    prog = os.path.realpath(argv[0])
                if prog != self.ctx["rustc"]:
                    self.errs.append("%s: compiler command %s is not the pinned rustc %s (wrapper or override)" % (
                        label, argv[0], self.ctx["rustc"]))
                compiles.append(Command(argv, self.ctx["root"]))
            elif prog in self.scripts:
                continue  # cargo running a build script it reported
            else:
                self.errs.append("%s: cargo ran %s, which is neither the pinned compiler nor a build script it "
                                 "reported" % (label, " ".join(argv)[:300]))
        # units <-> commands
        want = collections.Counter(unit_key(m) for m in built)
        got = collections.Counter(c.key() for c in compiles)
        for k in sorted((want - got).elements(), key=str):
            self.errs.append("%s: Cargo reported unit %s (%s%s) but printed no compiler command for it" % (
                label, k[0], os.path.relpath(k[1], self.ctx["root"]), " test" if k[2] else ""))
        for k in sorted((got - want).elements(), key=str):
            self.errs.append("%s: compiler command for %s (%s%s) matches no unit Cargo reported" % (
                label, k[0], k[1], " test" if k[2] else ""))
        pkg_of = {unit_key(m): m["package_id"] for m in built}
        # the files rustc wrote for a reported unit, under their own names in
        # its --out-dir (Cargo reports uplifted copies for workspace units)
        for c in compiles:
            pid = pkg_of.get(c.key())
            if pid and pid not in self.graph.private and c.out_dir and os.path.isdir(c.out_dir):
                stem = c.name + c.extra
                for n in os.listdir(c.out_dir):
                    if n == stem or n.startswith(stem + ".") or n.startswith("lib" + stem + "."):
                        self.reported.setdefault(os.path.realpath(os.path.join(c.out_dir, n)), pid)
        outputs = collections.defaultdict(list)
        for m in built:
            outputs[unit_key(m)].extend(m["filenames"])
        units = []
        for c in compiles:
            pid = pkg_of.get(c.key())
            ws = pid in self.ws_ids if pid else (under(c.src, self.ctx["root"]) and
                                                 not under(c.src, os.path.join(self.ctx["root"], "target")))
            self.errs += ["%s: %s" % (label, x) for x in audit(c, self.ctx, ws, step, self.graph, pid)]
            direct, scope = self.graph.inputs(pid, c, self.reported)
            self.errs += ["%s: %s" % (label, x) for x in self.crate_input_errors(c, pid, direct, scope)]
            if ws and scope:
                # Evidence for the final link must include the producer's
                # rlib AND its native path on this particular command.
                native = {self.graph.paths.get(v[7:]) for f, v in c.args
                          if f == "-L" and v and v.startswith("native=")}
                rlibs = {self.reported.get(path) for f, v in c.args if f == "-L" and v and v.startswith("dependency=")
                         for path in self.crate_dirs.get(v[11:], ()) if path.endswith(".rlib")}
                for path in outputs[c.key()]:
                    self.graph.scopes[path] = {i for i in scope & rlibs
                                               if self.graph.name(i) not in BUNDLES or i in native}
            if ws:
                d = os.path.join(c.out_dir, c.name + c.extra + ".d") if c.out_dir else None
                ulabel = "rustc (%s %s%s, %s)" % ("/".join(c.ctypes), c.name, " test" if c.test else "", label)
                units.append((ulabel, [d] if d and "dep-info" in c.emit.split(",") else []))
        if step == "check" and not units:
            self.errs.append("%s: no workspace compilations" % label)
        self.errs += depinfo_errors(self.ctx["root"], units, self.allowed)
        # artifacts: every one Cargo reported, once per session
        paths = set()
        for m in arts:
            for f in m.get("filenames", []) + ([m["executable"]] if m.get("executable") else []):
                if f not in self.scanned:
                    self.scanned.add(f)
                    paths.add(f)
        self.errs += native_errors(paths, self.ctx["natives"], self.sys_syms, self.scratch, self.graph, self.reported)
        return p

    def crate_input_errors(self, c, consumer, direct, scope):
        """--extern paths and Rust crate files in crate-capable -L directories
        must be artifacts Cargo reported for approved packages."""
        errs = []
        where = "rustc for %s" % c.name

        def real(path):
            if path not in self.real_paths:
                self.real_paths[path] = os.path.realpath(path)
            return self.real_paths[path]

        def check(path, how, name=None, kind=None):
            rp = real(path)
            pid = self.reported.get(rp)
            if pid is None:
                errs.append("%s: %s %s is not an artifact Cargo reported in this build" % (where, how, path))
            elif pid in self.graph.private:
                if path != rp or not path.endswith(CRATE_EXTS):
                    errs.append("%s: unexpected private crate path %s" % (where, path))
                elif name is not None and (name, pid) not in direct:
                    errs.append("%s: --extern %s=%s is not a direct RuHTSJDK graph edge of %s" %
                                (where, name, pid, consumer))
                elif name is None and (kind != "dependency" or pid not in scope):
                    errs.append("%s: %s exposes private RuHTSJDK input %s outside its dependency scope" %
                                (where, how, pid))
            elif pid not in self.approved:
                errs.append("%s: %s %s belongs to %s, not an approved package" % (where, how, path, pid))
        for f, v in c.args:
            if f == "--extern" and v and "=" in v:
                name, path = v.split("=", 1)
                check(path, "--extern", name=name)
            if f == "-L" and v:
                kind, d = search_path(v)
                rp = real(d)
                owner = next((pid for out, pid in self.graph.outputs.items() if under(rp, out)), None)
                if owner and (kind != "native" or d != rp or self.graph.paths.get(d) != owner
                              or (owner != consumer and owner not in scope)):
                    errs.append("%s: -L %s exposes private native output of %s outside its dependency scope" %
                                (where, v, owner))
                if kind not in CRATE_SEARCH_KINDS or under(rp, self.ctx["sysroot"]):
                    continue
                if d not in self.crate_dirs:
                    try:
                        names = sorted(os.listdir(d))
                    except OSError:
                        continue  # an absent directory offers no crates
                    files = []
                    for n in names:
                        full = os.path.join(d, n)
                        if not n.endswith(CRATE_EXTS) or not os.path.isfile(full):
                            continue
                        if n.endswith((".so", ".dylib", ".dll")) and not rust_dylib(full):
                            continue
                        files.append(full)
                    self.crate_dirs[d] = files
                for full in self.crate_dirs[d]:
                    check(full, "crate input (-L %s)" % v, kind=kind)
        return errs


# ----------------------------------------------------------------------------- run

def keep_binary(path, name, keep):
    """Copy a verified binary into keep (called with the session lock held).
    Returns (reported path, sha256, errors)."""
    with open(path, "rb") as f:
        data = f.read()
    digest = hashlib.sha256(data).hexdigest()
    if keep is None:
        return path, digest, []
    dest = os.path.join(keep, name)
    try:
        fd = os.open(dest, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o755)
        with os.fdopen(fd, "wb") as f:
            f.write(data)
        with open(dest, "rb") as f:
            copied = hashlib.sha256(f.read()).hexdigest()
    except OSError as e:
        return dest, digest, ["cannot keep the verified binary %s as %s: %s" % (path, dest, e)]
    if copied != digest:
        return dest, digest, ["the copy %s of the verified binary %s differs from it" % (dest, path)]
    return dest, digest, []


def run(root, env=None, out=sys.stdout, keep=None):
    """keep: directory for copies of the verified binaries (see keep_binary)."""
    real_root = os.path.realpath(root)
    errs = gate_env.preflight(real_root, env)
    if errs:
        return errs
    if keep is not None and (not os.path.isdir(keep) or os.path.islink(keep) or os.listdir(keep)):
        return ["--keep-binaries %s: must be an existing empty directory (not a symbolic link)" % keep]
    allow_path = os.path.join(real_root, deps_check.ALLOWLIST)
    natives_extra, search_dirs, e = deps_check.load_native_entries(allow_path)
    if e:
        return e
    allow, _, e = deps_check.load_allowlist(allow_path)
    if e:
        return e
    natives = NATIVE_BASE | natives_extra
    model, e = gen_layout.parse_inputs(real_root)
    stubs, gen, owned, _, perrs = gen_layout.plan(model)
    if e or perrs:
        return ["layout inputs: " + x for x in e + perrs]
    # owned and generated sources, plus the approved manifests (clippy-driver
    # records the manifest it reads its configuration from)
    members, e = deps_check.load_members(real_root)
    if e:
        return e
    allowed = set(owned) | set(gen) | {"Cargo.toml"} | {os.path.relpath(m, real_root) for m in members}
    errs = []
    bins = []
    _, pin = gate_env.toolchain(real_root)
    with gate_env.Session(real_root, "build-fmt", env) as s:
        p = s.cargo(["fmt", "--all", "--check"])
        if p.returncode:
            return ["cargo fmt --check failed:\n" + (p.stdout + p.stderr).strip()[-4000:]]
    for config, flags in CONFIGS:
        with gate_env.Session(real_root, "build-" + config, env) as s:
            ctx = dict(root=real_root, target=os.path.realpath(s.target), rustc=os.path.realpath(s.rustc),
                       clippy=os.path.realpath(os.path.join(s.tc, "clippy-driver")),
                       sysroot=os.path.realpath(os.path.dirname(s.tc)), cargo_home=s.cargo_home,
                       natives=natives, search_dirs={os.path.realpath(d) for d in search_dirs},
                       lints=expected_lints(real_root),
                       macros={(m["path"], m["name"].replace("-", "_")) for m in model["macros"]})
            p = s.cargo(["metadata", "--locked", "--offline", "--all-features", "--format-version", "1"])
            if p.returncode:
                return errs + [failure("cargo metadata", p)]
            meta = json.loads(p.stdout)
            ws = set(meta["workspace_members"])
            graph, e = private_graph(real_root, meta)
            if e:
                return errs + e
            insp = Inspector(s, ctx, ws, approved_packages(meta, allow), allowed,
                             sysroot_symbols(s.tc, pin["host"]), config, graph)
            common = ["--locked", "--offline", "--workspace", "--all-targets", "-j4", "--color", "never"] + flags
            ok = insp.run("check", "cargo check", ["check"] + common)
            ok = ok and insp.run("clippy", "cargo clippy -D warnings", ["clippy"] + common + ["--", "-D", "warnings"])
            p = ok and insp.run("build", "cargo build", ["build"] + common)
            if p:
                for m in messages(p.stdout):
                    if (m.get("reason") == "compiler-artifact" and m["package_id"] in ws
                            and m["target"]["kind"] == ["bin"] and not m["profile"].get("test")):
                        bins.append((config, m["target"]["name"], m["executable"]))
                for pkg in sorted(meta["packages"], key=lambda x: x["name"]):
                    if pkg["id"] not in ws or not any(t["kind"] in (["lib"], deps_check.CORE_LIB_CRATE_TYPES)
                                                      for t in pkg["targets"]):
                        continue
                    label = "%s (staticlib)" % pkg["name"]
                    sp = insp.run("staticlib", "cargo rustc " + label,
                                  ["rustc", "--locked", "--offline", "-p", pkg["name"], "--lib", "--crate-type",
                                   "staticlib", "-j4", "--color", "never"] + flags +
                                  ["--", "--print", "native-static-libs"])
                    if sp:
                        notes = "\n".join(m["message"].get("rendered") or "" for m in messages(sp.stdout)
                                          if m.get("reason") == "compiler-message")
                        insp.errs += static_lib_errors(notes + "\n" + sp.stderr, "%s [%s]" % (label, config),
                                                       natives)
            errs += insp.errs
            if not errs and config == PRODUCTION:
                # still inside the session: the lock on target/gate/build-<config> is held
                for _, name, path in sorted(b for b in bins if b[0] == config):
                    shown, digest, e = keep_binary(path, name, keep)
                    if e:
                        errs += e
                        continue
                    print("build check: artifact %s %s sha256 %s" % (name, shown, digest), file=out)
    return list(dict.fromkeys(errs))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    keep = None
    if len(argv) == 3 and argv[:2] == ["check", "--keep-binaries"] and argv[2]:
        keep = os.path.abspath(argv[2])
    elif argv not in ([], ["check"]):
        print("usage: build_check.py [check [--keep-binaries DIR]]   (the gate checks this repository only)",
              file=sys.stderr)
        return 2
    try:
        errs = run(ROOT, keep=keep)
    except gate_env.Refused as e:
        errs = [str(e)]
    if errs:
        for e in errs:
            print("build check: FAIL: " + e, file=sys.stderr)
        return 1
    print("build check: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
