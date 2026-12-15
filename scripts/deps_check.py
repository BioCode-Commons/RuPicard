#!/usr/bin/env python3
"""Dependency gate (D-SCOPE): `vt deps check`.

Fails if any crate that `cargo metadata` reports (normal, build and dev,
transitive, all targets and features) is not in deps-allowlist.toml, if an
allowlist entry has no written reason, or if any crate matches the hard
denylist, whatever the allowlist says. Workspace members are exempt from the
allowlist but not from the denylist.

  scripts/deps_check.py [check] [--manifest-path Cargo.toml]
                        [--allowlist deps-allowlist.toml] [--metadata FILE.json]
"""
import argparse
import json
import os
import re
import subprocess
import sys
import tomllib

ROOT = os.path.dirname(os.path.dirname(os.path.realpath(__file__)))
MIN_REASON = 10

# Hard denylist: the lead's list plus its stated substring rules. Names are
# compared lower-case with '_' folded to '-'.
DENY_EXACT = {"rust-htslib", "bio", "bio-types", "bam", "rust-bio", "flate2", "libdeflater",
              "libdeflate-sys", "cramtools", "bigtools", "vcf"}
DENY_PREFIX = ("noodles", "htslib", "zlib", "miniz", "libdeflate")
DENY_SUBSTR = ("sam", "bam", "cram", "vcf", "bgzf", "fasta", "fastq", "tabix", "htsjdk")


def norm(name):
    return name.lower().replace("_", "-")


def deny_reason(name):
    n = norm(name)
    if n in DENY_EXACT:
        return "denylisted crate"
    for p in DENY_PREFIX:
        if n.startswith(p):
            return "denylisted prefix '%s*'" % p
    for s in DENY_SUBSTR:
        if s in n:
            return "name matches denylisted pattern '%s'" % s
    return None


def load_allowlist(path):
    errs, entries = [], {}
    try:
        with open(path, "rb") as f:
            data = tomllib.load(f)
    except (OSError, tomllib.TOMLDecodeError) as e:
        return {}, ["cannot read allowlist %s: %s" % (path, e)]
    for k in data:
        if k != "crate":
            errs.append("allowlist: unknown top-level key '%s'" % k)
    lst = data.get("crate", [])
    if not isinstance(lst, list):
        return {}, errs + ["allowlist: 'crate' must be an array of tables"]
    for i, e in enumerate(lst, 1):
        if not isinstance(e, dict):
            errs.append("allowlist entry %d: not a table" % i)
            continue
        name = e.get("name")
        if not isinstance(name, str) or not name.strip():
            errs.append("allowlist entry %d: missing name" % i)
            continue
        for k in e:
            if k not in ("name", "reason", "version"):
                errs.append("allowlist entry '%s': unknown key '%s'" % (name, k))
        reason = e.get("reason")
        if not isinstance(reason, str) or len(reason.strip()) < MIN_REASON:
            errs.append("allowlist entry '%s': no written reason (need at least %d characters)" % (name, MIN_REASON))
        r = deny_reason(name)
        if r:
            errs.append("allowlist entry '%s': refused, %s" % (name, r))
        if norm(name) in entries:
            errs.append("allowlist entry '%s': duplicate" % name)
        entries[norm(name)] = e
    return entries, errs


def get_metadata(manifest, metadata_file):
    if metadata_file:
        with open(metadata_file) as f:
            return json.load(f)
    cmd = ["cargo", "metadata", "--format-version", "1", "--all-features", "--manifest-path", manifest]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError("cargo metadata failed:\n" + p.stderr.strip())
    return json.loads(p.stdout)


def check(meta, allow):
    errs = []
    members = set(meta.get("workspace_members", []))
    pkgs = meta["packages"]
    checked = 0
    for p in pkgs:
        names = {p["name"]}
        for d in p.get("dependencies", []):
            names.add(d["name"])
            if d.get("rename"):
                names.add(d["rename"])
        for n in sorted(names):
            r = deny_reason(n)
            if r:
                errs.append("%s: %s (in %s)" % (n, r, p["name"]))
        if p["id"] in members:
            continue
        checked += 1
        e = allow.get(norm(p["name"]))
        if e is None:
            errs.append("%s %s: not on deps-allowlist.toml" % (p["name"], p["version"]))
        elif "version" in e and e["version"] != p["version"]:
            errs.append("%s: version %s differs from allowlisted %s" % (p["name"], p["version"], e["version"]))
    # a declared dependency that cargo did not resolve is not verifiable
    resolved = {p["name"] for p in pkgs}
    for p in pkgs:
        if p["id"] in members:
            for d in p.get("dependencies", []):
                if d["name"] not in resolved:
                    errs.append("%s: declared by %s but not in cargo metadata" % (d["name"], p["name"]))
    return sorted(set(errs)), checked


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("cmd", nargs="?", default="check", choices=["check"])
    ap.add_argument("--manifest-path", default=os.path.join(ROOT, "Cargo.toml"))
    ap.add_argument("--allowlist", default=os.path.join(ROOT, "deps-allowlist.toml"))
    ap.add_argument("--metadata", help="use a saved `cargo metadata` JSON instead of running cargo")
    a = ap.parse_args(argv)
    allow, errs = load_allowlist(a.allowlist)
    try:
        meta = get_metadata(a.manifest_path, a.metadata)
    except (RuntimeError, OSError, ValueError) as e:
        print("deps check: error: %s" % e, file=sys.stderr)
        return 2
    more, n = check(meta, allow)
    errs += more
    if errs:
        for e in errs:
            print("deps check: FAIL: " + e, file=sys.stderr)
        return 1
    print("deps check: ok (%d non-member crates, all allowlisted; %d allowlist entries)" % (n, len(allow)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
