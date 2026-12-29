#!/usr/bin/env python3
"""Check Picard 3.5.0 (a53d7ebd) file and method identities during migration.

Paths in picard-files.tsv are unique in both directions. In picard-methods.tsv,
'-' means pending review, even for a file with a pre-existing implementation.
Only source declarations count. Compiler-created bridges, Rust adapters, tests
and helper functions are excluded. A match describes structure only. If one
Java method is split into several Rust functions, their names are joined by '+'.
The first is the method. The others must be private and called only from it or
from each other.
"""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rust_items import Items  # noqa: E402

# The source inventory includes an internal microbenchmark and an internal
# test program group. Neither is a production migration target. src/test is
# also outside the scope of the migration.
TEST_ONLY = {"Test.java", "cmdline/programgroups/Testing.java"}
ROOT = Path(__file__).resolve().parents[1]
SIGNATURE_SHA256 = "6ef3bb810cb5f40694a23ac7a9ad6f4a2957f0d2273ba2d35f74edbb0364b225"


def require(condition, message):
    if not condition:
        raise SystemExit(f"correspondence check failed: {message}")


def rows(path):
    with path.open(encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            require(None not in row and None not in row.values(), f"invalid row in {path}")
            yield row


def rust_functions(path):
    """The free functions and direct methods of a file, without those of inline modules."""
    items = Items(path.read_text(encoding="utf-8"))
    modules = {name + "::" for name, found in items.items.items() if found[0].kind == "mod"}
    functions = {}
    for symbol, found in items.items.items():
        found = [item for item in found if item.kind == "fn"]
        if found and not any(symbol.startswith(module) for module in modules):
            functions[symbol] = found
    return items, functions


def check_split(path, items, parts):
    """The first of several functions is the method. Only it and the others call the others."""
    bodies = [item.body for item in parts]
    for part in parts[1:]:
        require(not part.public, f"{path} {part.symbol} is a part of {parts[0].symbol} and must be private")
        name = part.symbol.rsplit("::", 1)[-1]
        # The first use is the definition.
        uses = [i for i in items.uses(name) if not items.src.is_kw(i - 1, "fn")]
        require(uses and all(any(a < i < b for a, b in bodies) for i in uses),
                f"{path} {part.symbol} is a part of {parts[0].symbol} but is not called only from there")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="frozen src/main/java/picard directory")
    parser.add_argument("--complete", action="store_true", help="require all method mappings")
    parser.add_argument("--locations", action="store_true", help="print mapped file and line pairs")
    args = parser.parse_args()
    layout = ROOT / "layout"
    files = {}
    expected = Counter()
    for row in rows(layout / "picard-files.tsv"):
        name, path = row["java_file"], row["rust_file"]
        require(name not in files and path not in files.values(), f"duplicate path {name} or {path}")
        target = ROOT / path
        require(target.is_file() and target.suffix == '.rs' and
                target.resolve().is_relative_to(ROOT / 'crates/core/src/picard'), path)
        files[name] = path
        expected[name] = int(row["methods"])
        if args.source:
            original = args.source / name
            require(original.is_file() and sha256(original.read_bytes()).hexdigest() == row["source_sha256"], name)
    owners = {line.split("\t")[1] for line in (layout / 'ownership.tsv').read_text().splitlines()
              if line.startswith('file\t')}
    require(len(files) == 497 and set(files) == owners - TEST_ONLY, "Picard source file inventory changed")
    if args.source:
        actual = {p.relative_to(args.source).as_posix() for p in args.source.rglob('*.java')}
        require(actual - TEST_ONLY == set(files), "unexpected or absent upstream files")
    # Pin the JDK compiler's declaration list independently of Rust edits.
    raw = (layout / "picard-methods.tsv").read_bytes().splitlines()
    original = b"".join(line.rsplit(b"\t", 1)[0] + b"\n" for line in raw)
    require(sha256(original).hexdigest() == SIGNATURE_SHA256, "frozen Java declarations changed")
    signatures, targets, scanned = set(), set(), {}
    counts = Counter()
    linked = 0
    for row in rows(layout / "picard-methods.tsv"):
        name, owner = row['java_file'], row['owner']
        decl = (name, owner, row['method'], row['parameters'])
        require(name in files and decl not in signatures, f"unknown file or duplicate signature {decl}")
        signatures.add(decl)
        counts[name] += 1
        if row['rust_symbol'] == '-':
            continue
        linked += 1
        path = files[name]
        if path not in scanned:
            scanned[path] = rust_functions(ROOT / path)
        names, parts = row['rust_symbol'].split('+'), []
        items, functions = scanned[path]
        for sym in names:
            require((path, sym) not in targets, f"multiple source declarations for {path} {sym}")
            targets.add((path, sym))
            found = functions.get(sym, [])
            lines = [item.line for item in found]
            require(len(lines) == 1, f"expected exactly one definition of {path} {sym}, found {lines}")
            parts += found
        check_split(path, items, parts)
        if args.locations:
            print(f"{name}:{row['begin']}-{row['end']}\t{owner}.{row['method']}({row['parameters']})\t"
                  f"{path}:{'+'.join(str(item.line) for item in parts)}\t{row['rust_symbol']}")
    require(counts == expected and len(signatures) == 3790, "declaration inventory changed")
    missing = len(signatures) - linked
    print(f"{len(files)} files, {len(signatures)} declarations, {linked} linked, {missing} pending")
    require(not args.complete or not missing, "unmapped declarations remain")


if __name__ == "__main__":
    main()
