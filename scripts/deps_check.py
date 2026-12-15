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
    without a [[build_script]] entry with a reason and its sha256, or it emits
    a link instruction for a denylisted native library;
  - [patch] or [replace] appears in any Cargo.toml, or a .cargo/config* file
    that cargo would read sets source replacement, vendored or local sources,
    [patch], `paths` overrides, native link overrides or link flags;
  - an approved member does not inherit the workspace lints with
    unsafe_code = "forbid", or is not edition 2024 (so no `extern` block can
    link a native library);
  - cargo tree and cargo metadata disagree on the dependency graph.
"""
import hashlib
import json
import os
import re
import subprocess
import sys
import tomllib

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
# Native libraries (`links` values and rustc-link-lib names) that are never
# approvable: compression and format libraries. Checked in addition to the
# token denylist.
DENY_NATIVE = frozenset("""
z zlib libz z-ng zlib-ng deflate libdeflate isal igzip hts htslib bgzf
""".split())
CRATES_IO = "registry+https://github.com/rust-lang/crates.io-index"
LINK_FLAG_RE = re.compile(r"(^|\s)(-l\S*|-L\S*|link-arg\S*|link-args\S*|-Clink-arg\S*)")
BUILD_LINK_RE = re.compile(r"rustc-(?:link-lib|link-search|link-arg[\w-]*|cdylib-link-arg)\W*=?\s*([^\"'\s)]*)")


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


def native_deny_reason(lib):
    n = lib.lower()
    if n.startswith("lib") and n.endswith((".a", ".so")):
        n = n[3:].rsplit(".", 1)[0]
    n = n.split("=")[-1]  # static=z, dylib=z
    if n in DENY_NATIVE:
        return "denylisted native library '%s'" % lib
    return deny_reason(n)


# ----------------------------------------------------------------------------- inputs

def load_allowlist(path):
    errs, crates, scripts = [], {}, {}
    try:
        with open(path, "rb") as f:
            data = tomllib.load(f)
    except (OSError, tomllib.TOMLDecodeError) as e:
        return {}, {}, ["cannot read allowlist %s: %s" % (path, e)]
    for k in data:
        if k not in ("crate", "build_script"):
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


def config_files(root, env):
    """Cargo config files cargo would read for a build in root (cwd = root)."""
    out = []
    d = os.path.realpath(root)
    while True:
        for n in ("config", "config.toml"):
            out.append(os.path.join(d, ".cargo", n))
        parent = os.path.dirname(d)
        if parent == d:
            break
        d = parent
    home = env.get("CARGO_HOME") or os.path.join(env.get("HOME", os.path.expanduser("~")), ".cargo")
    for n in ("config", "config.toml"):
        out.append(os.path.join(home, n))
    seen, res = set(), []
    for p in out:
        rp = os.path.realpath(p)
        if rp not in seen and os.path.exists(p):
            seen.add(rp)
            res.append(p)
    return res


def check_config(root, env):
    errs = []
    for p in config_files(root, env):
        try:
            with open(p, "rb") as f:
                data = tomllib.load(f)
        except (OSError, tomllib.TOMLDecodeError) as e:
            errs.append("cargo config %s: unreadable: %s" % (p, e))
            continue
        for key in ("source", "patch", "paths", "include", "replace"):
            if key in data:
                errs.append("cargo config %s: [%s] is not allowed (source replacement, vendoring or override)" % (
                    p, key))
        b = data.get("build", {})
        if isinstance(b, dict):
            errs += flag_errs("cargo config %s: build.rustflags" % p, b.get("rustflags"))
        t = data.get("target", {})
        if isinstance(t, dict):
            for triple, tv in t.items():
                if not isinstance(tv, dict):
                    continue
                for k, v in tv.items():
                    if k == "rustflags":
                        errs += flag_errs("cargo config %s: target.%s.rustflags" % (p, triple), v)
                    elif isinstance(v, dict):
                        errs.append("cargo config %s: target.%s.%s overrides a native build script" % (p, triple, k))
    for k, v in sorted(env.items()):
        if k.startswith(("CARGO_SOURCE_", "CARGO_PATCH_")):
            errs.append("environment %s: source replacement or patch through the environment is not allowed" % k)
        if k in ("RUSTFLAGS", "CARGO_BUILD_RUSTFLAGS") or (k.startswith("CARGO_TARGET_") and k.endswith("_RUSTFLAGS")):
            errs += flag_errs("environment %s" % k, v)
        if k == "CARGO_ENCODED_RUSTFLAGS":
            errs += flag_errs("environment %s" % k, v.split("\x1f"))
    return errs


def flag_errs(where, v):
    if v is None:
        return []
    flags = v if isinstance(v, list) else str(v).split()
    joined = " ".join(str(x) for x in flags)
    if LINK_FLAG_RE.search(joined):
        return ["%s: link flags are not allowed (%s)" % (where, joined)]
    return []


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

def cargo(args, root):
    p = subprocess.run(["cargo"] + args, capture_output=True, text=True, cwd=root)
    if p.returncode != 0:
        raise RuntimeError("cargo %s failed:\n%s" % (" ".join(args), p.stderr.strip()))
    return p.stdout


def get_metadata(root):
    return json.loads(cargo(["metadata", "--locked", "--offline", "--all-features", "--format-version", "1",
                             "--manifest-path", os.path.join(root, "Cargo.toml")], root))


TREE_LINE = re.compile(r"^(\S+) v(\S+)(?:\s.*)?$")


def parse_tree(text):
    pkgs = set()
    for line in text.splitlines():
        m = TREE_LINE.match(line.strip())
        if m:
            pkgs.add((m.group(1), m.group(2)))
    return pkgs


def get_trees(root):
    base = ["tree", "--locked", "--offline", "--target", "all", "--prefix", "none", "--format", "{p}",
            "--manifest-path", os.path.join(root, "Cargo.toml")]
    base += ["--all-features"]
    trees = {"all": parse_tree(cargo(base + ["-e", "all"], root))}
    for name, edges in (("normal", "normal"), ("normal+build", "normal,build"), ("any", "normal,build,dev")):
        trees[name] = parse_tree(cargo(base + ["-e", edges], root))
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


# ----------------------------------------------------------------------------- check

def run(root, env=None, meta=None, trees=None):
    """Return a list of failures for the repository at root. meta and trees are
    test-harness overrides only; the gate entry point never passes them."""
    env = dict(os.environ if env is None else env)
    real_root = os.path.realpath(root)
    errs = []
    members, e = load_members(root)
    errs += e
    allow, scripts_allow, e = load_allowlist(os.path.join(root, ALLOWLIST))
    errs += e
    errs += check_config(root, env)
    manifests, build_files = walk_manifests_and_build_scripts(root)
    errs += check_manifests(manifests)
    lock, e = load_lock(root)
    if e:
        errs.append(e)
        lock = {}
    try:
        if meta is None:
            meta = get_metadata(root)
        if trees is None:
            trees = get_trees(root)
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
        if mdata.get("lints", {}).get("workspace") is not True:
            errs.append("%s: must inherit the workspace lints ([lints] workspace = true)" % p["name"])
        for t in p.get("targets", []):
            sp = os.path.realpath(t["src_path"])
            if not sp.startswith(d + os.sep):
                errs.append("%s: target %s has its source outside the member: %s" % (p["name"], t["name"], t["src_path"]))
            if "custom-build" in t.get("kind", []):
                rel = os.path.relpath(sp, real_root)
                seen_scripts.add(rel)
                if rel not in scripts_allow:
                    errs.append("%s: build script %s is not approved in %s" % (p["name"], rel, ALLOWLIST))
                elif p.get("links") and "native" not in scripts_allow[rel]:
                    errs.append("%s: links = \"%s\"; build_script %s needs a native = \"<reason>\" field" % (
                        p["name"], p["links"], rel))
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
            text = fh.read().decode("utf-8", "replace")
        if "rustc-flags" in text:
            errs.append("build script %s: rustc-flags is not allowed; use reviewable rustc-link-lib lines" % rel)
        for m in BUILD_LINK_RE.finditer(text):
            for lib in re.split(r"[=:,]", m.group(1)):
                r = native_deny_reason(lib) if lib else None
                if r:
                    errs.append("build script %s: link instruction for %s; never approvable" % (rel, r))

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
