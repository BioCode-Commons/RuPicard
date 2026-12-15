#!/usr/bin/env python3
"""Build gate (D-SCOPE): `vt build check`.

  scripts/build_check.py [check]

Takes no options. Runs scripts/gate_env.py's preflight first (nothing runs if
it refuses), then, in the controlled environment and a fresh gate-owned target
directory (<root>/target/gate/build):

  1. cargo fmt --all --check
  2. cargo check --workspace --all-targets --all-features -v (dep-info, metadata)
     Ownership after expansion: rustc's dep-info for every workspace unit is
     the list of source files the compiler actually read, after include!,
     #[path], cfg_attr and macro expansion. Every file listed must be a
     regular file inside the repository, reached without symlinks, owned by a
     row (layout/ownership.tsv, layout/modules.tsv) or generated, and no two
     of them may be the same file (device, inode).
  3. cargo clippy --workspace --all-targets --all-features -- -D warnings
  4. cargo build --workspace --all-targets --all-features -v
  5. cargo rustc -p <member> --lib --crate-type staticlib -- --print native-static-libs
     for every library member

Argument audit (steps 2 and 4): every rustc command cargo ran, as printed by
cargo -v, must start with the pinned rustc (no wrapper) and carry no
@response-file. For workspace units: no --cap-lints, no lint flag other than
those cargo derives from [workspace.lints] (and its own
--force-warn=unused_crate_dependencies), --forbid=unsafe_code present,
edition 2024, crate type lib or bin, every --extern inside the fresh target
directory, only the codegen options cargo itself uses (no link-arg, link-args,
linker, ...), and no -l outside the native allowlist. For every unit: -l only
for allowlisted native libraries.

Native outcome (after step 4), over every ELF executable, shared object and
archive cargo produced:
  - readelf -d NEEDED entries and native-static-libs must be on NATIVE_BASE
    plus the lead's [[native_lib]] entries in deps-allowlist.toml;
  - nm and nm -D: no symbol matching SYMBOL_RE (deflate, inflate, zlib, bgzf,
    ISA-L, hts_) unless the pinned toolchain's own sysroot libraries define
    it (std's backtrace decompressor); executables must keep a symbol table.

Prints `build check: artifact <bin name> <path>` for every binary target.
"""
import json
import os
import re
import shlex
import stat
import subprocess
import sys
import tomllib

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
import deps_check  # noqa: E402
import gate_env  # noqa: E402
import gen_layout  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
# Native libraries any build may need (normalised names, see deps_check.native_name):
# glibc, libm, libgcc_s, the dynamic loader, libpthread and libdl (lead's list),
# plus librt and libutil, which the pinned std itself requests in
# native-static-libs ("-lgcc_s -lutil -lrt -lpthread -lm -ldl -lc").
# libjvm is not here: S0A adds it as a [[native_lib]] entry when the lead approves.
NATIVE_BASE = frozenset(("c", "m", "gcc_s", "ld-linux-x86-64", "pthread", "dl", "rt", "util"))
SYMBOL_RE = re.compile(r"deflate|inflate|zlib|bgzf|isal_|(?:^|[^a-z])isal(?:[^a-z]|$)|(?:^|[^a-z])hts_", re.I)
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


# ----------------------------------------------------------------------------- rustc command lines

def rustc_commands(stderr):
    """argv of every command cargo -v reports as Running."""
    out = []
    for line in stderr.splitlines():
        m = re.match(r"^\s*Running `(.*)`\s*$", line)
        if m:
            try:
                out.append(shlex.split(m.group(1)))
            except ValueError:
                out.append(["<unparsable>", m.group(1)])
    return out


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


def expected_lints(root):
    with open(os.path.join(root, "Cargo.toml"), "rb") as f:
        lints = tomllib.load(f).get("workspace", {}).get("lints", {}) or {}
    exp = set()
    for tool, table in lints.items():
        for lint, v in (table or {}).items():
            level = v if isinstance(v, str) else (v or {}).get("level")
            exp.add(("--" + str(level), lint if tool == "rust" else "%s::%s" % (tool, lint)))
    return exp


def audit(cmds, ctx):
    """Errors in the rustc command lines of one cargo run."""
    errs = []
    root, target, rustc = ctx["root"], ctx["target"], ctx["rustc"]
    for argv in cmds:
        if "--crate-name" not in argv and not any(a.startswith("--crate-name=") for a in argv):
            continue  # a build script being run, not a compilation
        args = parse_args(argv)
        name = next((v for f, v in args if f == "--crate-name"), "?")
        src = next((v for f, v in args if f is None and v.endswith(".rs")), "")
        full = os.path.normpath(os.path.join(root, src))
        ws = full.startswith(root + os.sep) and not full.startswith(ctx["cargo_home"] + os.sep)
        where = "rustc for %s (%s)" % (name, os.path.relpath(full, root) if ws else src)
        if argv[0] != rustc:
            errs.append("%s: program %s is not the pinned rustc %s (wrapper or override)" % (where, argv[0], rustc))
        for a in argv[1:]:
            if a.startswith("@"):
                errs.append("%s: response file argument %s" % (where, a))
        for f, v in args:
            if f in ("-l",) and v is not None:
                n = deps_check.native_name(v)
                if n not in ctx["natives"]:
                    errs.append("%s: links native library %s, not on the native allowlist" % (where, v))
            if f in ("-C", "--codegen") and v is not None:
                key = v.split("=", 1)[0].replace("_", "-")
                if key not in CODEGEN_OK:
                    errs.append("%s: codegen option -C %s is not one cargo uses for this build" % (where, v))
        if not ws:
            continue
        lints = set()
        for f, v in args:
            if f is None:
                continue
            if f not in WS_FLAGS_OK:
                errs.append("%s: argument %s%s is not allowed for a workspace unit" % (
                    where, f, "" if v is None else " " + v))
            if f in LINT_FLAGS:
                lints.add((LINT_FLAGS[f], v))
            if f == "--edition" and v != "2024":
                errs.append("%s: edition %s; workspace units must be edition 2024" % (where, v))
            if f == "--crate-type" and v not in ("lib", "bin"):
                if not (v == "proc-macro" and (os.path.relpath(full, root), name) in ctx["macros"]):
                    errs.append("%s: crate type %s; workspace units are lib or bin" % (where, v))
            if f == "--extern":
                approved_macro = (os.path.relpath(full, root), name) in ctx["macros"]
                if v == "proc_macro" and approved_macro:
                    continue  # cargo's own extern for an approved proc-macro crate
                if v is None or "=" not in v:
                    errs.append("%s: --extern %s without a path in this build" % (where, v))
                else:
                    p = os.path.realpath(v.split("=", 1)[1])
                    if not p.startswith(target + os.sep):
                        errs.append("%s: --extern %s points outside the gate's target directory" % (where, v))
            if f == "-L" and v is not None and v.startswith("dependency="):
                p = os.path.realpath(v.split("=", 1)[1])
                if p != target and not p.startswith(target + os.sep):
                    errs.append("%s: -L %s points outside the gate's target directory" % (where, v))
        extra = lints - ctx["lints"] - CARGO_OWN_LINTS
        for f, v in sorted(extra, key=str):
            errs.append("%s: lint flag %s=%s is not from [workspace.lints]" % (where, f, v))
        if ("--forbid", "unsafe_code") not in lints:
            errs.append("%s: --forbid=unsafe_code is missing" % where)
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
            with open(df, "rb") as f:
                deps = parse_depinfo(f.read().decode("utf-8", "replace"))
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
    p = subprocess.run(args, capture_output=True, text=True, env={"PATH": gate_env.SYSTEM_PATH, "LC_ALL": "C"})
    return p.returncode, p.stdout, p.stderr


def symbols(text):
    out = []
    for line in text.splitlines():
        parts = line.split()
        if not parts or line.endswith(":"):
            continue
        out.append(parts[-1])
    return out


def sysroot_symbols(tc, host):
    lib = os.path.join(os.path.dirname(tc), "lib", "rustlib", host, "lib")
    names = set()
    for f in sorted(os.listdir(lib)):
        if f.endswith((".rlib", ".a")):
            _, out, _ = tool(["nm", "--defined-only", os.path.join(lib, f)])
            names |= {s for s in symbols(out) if SYMBOL_RE.search(s)}
    return names


def file_kind(p):
    try:
        with open(p, "rb") as f:
            head = f.read(8)
    except OSError:
        return None
    if head.startswith(b"\x7fELF"):
        return "elf"
    if head.startswith(b"!<arch>\n"):
        return "ar"
    return None


def native_errors(paths, natives, sys_syms):
    errs = []
    for p in sorted(paths):
        kind = file_kind(p)
        if kind is None:
            continue
        if kind == "elf":
            rc, out, err = tool(["readelf", "-d", p])
            for m in re.finditer(r"\(NEEDED\)\s+Shared library: \[([^\]]+)\]", out):
                n = deps_check.native_name(m.group(1))
                if n not in natives:
                    errs.append("%s: NEEDED %s is not on the native allowlist" % (p, m.group(1)))
            rc, out, err = tool(["nm", p])
            syms = symbols(out)
            if not syms:
                errs.append("%s: no symbol table; the gate cannot inspect a stripped artifact" % p)
            rc, dout, _ = tool(["nm", "-D", p])
            syms += symbols(dout)
        else:
            rc, out, err = tool(["nm", p])
            syms = symbols(out)
        bad = sorted({s for s in syms if SYMBOL_RE.search(s) and s not in sys_syms})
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


# ----------------------------------------------------------------------------- run

def messages(stdout):
    out = []
    for line in stdout.splitlines():
        try:
            out.append(json.loads(line))
        except ValueError:
            pass
    return out


def failure(step, p):
    rendered = []
    for m in messages(p.stdout):
        if m.get("reason") == "compiler-message" and m["message"].get("level") in ("error", "error: internal compiler error"):
            rendered.append(m["message"].get("rendered") or m["message"].get("message"))
    detail = "\n".join(rendered) or p.stderr.strip()[-4000:]
    return "%s failed:\n%s" % (step, detail)


def run(root, env=None, out=sys.stdout):
    real_root = os.path.realpath(root)
    errs = gate_env.preflight(real_root, env)
    if errs:
        return errs
    natives_extra, e = deps_check.load_native_libs(os.path.join(real_root, deps_check.ALLOWLIST))
    if e:
        return e
    natives = NATIVE_BASE | natives_extra
    model, e = gen_layout.parse_inputs(real_root)
    stubs, gen, owned, _, perrs = gen_layout.plan(model)
    if e or perrs:
        return ["layout inputs: " + x for x in e + perrs]
    allowed = set(owned) | set(gen)
    errs = []
    common = ["--locked", "--offline", "--workspace", "--all-targets", "--all-features", "-j4", "--color", "never"]
    with gate_env.Session(real_root, "build", env) as s:
        _, pin = gate_env.toolchain(real_root)
        ctx = dict(root=real_root, target=os.path.realpath(s.target), rustc=s.rustc, cargo_home=s.cargo_home,
                   natives=natives, lints=expected_lints(real_root),
                   macros={(m["path"], m["name"].replace("-", "_")) for m in model["macros"]})
        p = s.cargo(["metadata", "--locked", "--offline", "--no-deps", "--format-version", "1"])
        if p.returncode:
            return [failure("cargo metadata", p)]
        meta = json.loads(p.stdout)
        ws = set(meta["workspace_members"])

        p = s.cargo(["fmt", "--all", "--check"])
        if p.returncode:
            return ["cargo fmt --check failed:\n" + (p.stdout + p.stderr).strip()[-4000:]]

        p = s.cargo(["check"] + common + ["-v", "--message-format=json"])
        if p.returncode:
            return [failure("cargo check", p)]
        msgs = messages(p.stdout)
        errs += audit(rustc_commands(p.stderr), ctx)
        units = []
        for m in msgs:
            if m.get("reason") != "compiler-artifact":
                continue
            if m.get("fresh"):
                errs.append("%s: reported fresh in a fresh target directory" % m["target"]["name"])
            if m["package_id"] not in ws:
                continue
            dirs = sorted({os.path.dirname(f) for f in m.get("filenames", [])})
            dfiles = sorted(os.path.join(d, f) for d in dirs for f in os.listdir(d) if f.endswith(".d"))
            label = "rustc (%s %s%s)" % ("/".join(m["target"]["kind"]), m["target"]["name"],
                                         " test" if m["profile"].get("test") else "")
            units.append((label, dfiles))
        if not units:
            errs.append("cargo check reported no workspace units")
        errs += depinfo_errors(real_root, units, allowed)

        p = s.cargo(["clippy"] + common + ["--", "-D", "warnings"])
        if p.returncode:
            return errs + ["cargo clippy -D warnings failed:\n" + p.stderr.strip()[-4000:]]

        p = s.cargo(["build"] + common + ["-v", "--message-format=json"])
        if p.returncode:
            return errs + [failure("cargo build", p)]
        errs += audit(rustc_commands(p.stderr), ctx)
        paths, bins = set(), []
        for m in messages(p.stdout):
            if m.get("reason") != "compiler-artifact":
                continue
            for f in m.get("filenames", []) + ([m["executable"]] if m.get("executable") else []):
                paths.add(f)
            if m["package_id"] in ws and m["target"]["kind"] == ["bin"] and not m["profile"].get("test"):
                bins.append((m["target"]["name"], m["executable"]))
        errs += native_errors(paths, natives, sysroot_symbols(s.tc, pin["host"]))

        for pkg in sorted(meta["packages"], key=lambda x: x["name"]):
            if pkg["id"] not in ws or not any(t["kind"] == ["lib"] for t in pkg["targets"]):
                continue
            p = s.cargo(["rustc", "--locked", "--offline", "-p", pkg["name"], "--lib", "--crate-type", "staticlib",
                         "-j4", "--color", "never", "--", "--print", "native-static-libs"])
            label = "%s (staticlib)" % pkg["name"]
            if p.returncode:
                errs.append(failure("cargo rustc " + label, p))
                continue
            errs += static_lib_errors(p.stderr, label, natives)
    if not errs:
        for name, path in sorted(bins):
            print("build check: artifact %s %s" % (name, path), file=out)
    return sorted(set(errs), key=errs.index)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if argv not in ([], ["check"]):
        print("usage: build_check.py [check]   (no options: the gate checks this repository only)", file=sys.stderr)
        return 2
    errs = run(ROOT)
    if errs:
        for e in errs:
            print("build check: FAIL: " + e, file=sys.stderr)
        return 1
    print("build check: ok")
    return 0


if __name__ == "__main__":
    sys.exit(main())
