#!/usr/bin/env python3
"""Check Picard 3.5.0 (a53d7ebd) file and method identities during migration.

Paths in picard-files.tsv are unique in both directions. In picard-methods.tsv,
'-' means pending review. A plain symbol identifies a distinct function.
Tagged references locate shared functions, enclosing code, types or fields.
They never satisfy the strict one-to-one check.
Only source declarations count. Compiler-created bridges, Rust adapters, tests
and helper functions are excluded. A match describes structure only.
"""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path

from rust_lex import Source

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


def rust_symbols(path):
    """Index definitions in this file, keeping inline module paths distinct."""
    src = Source(path.read_text(encoding="utf-8"))
    tokens = src.toks
    symbols = defaultdict(list)

    def items(i, end):
        while i < end:
            yield i
            i = src.match.get(i, i) + 1

    def visit(start, end, prefix):
        top = list(items(start, end))
        for k, i in enumerate(top):
            if src.is_kw(i, "mod") and src.is_id(i + 1) and src.is_p(i + 2, "{"):
                module = tokens[i + 1].value
                if module != "tests":
                    visit(i + 3, src.match[i + 2], prefix + module + "::")
            if src.is_kw(i, "struct") or src.is_kw(i, "enum"):
                name = prefix + tokens[i + 1].value
                symbols["@owner:" + name].append(tokens[i + 1].line)
                if src.is_kw(i, "struct") and src.is_p(i + 2, "{"):
                    for j in items(i + 3, src.match[i + 2]):
                        if src.is_id(j) and src.is_p(j + 1, ":") and not src.is_p(j + 2, ":"):
                            symbols["@field:" + name + "." + tokens[j].value].append(tokens[j].line)
            if src.is_kw(i, "fn"):
                symbols[prefix + tokens[i + 1].value].append(tokens[i].line)
            if not (src.is_kw(i, "impl") or src.is_kw(i, "trait")):
                continue
            block = next((j for j in top[k + 1:] if src.is_p(j, "{")), None)
            if block is None:
                continue
            # Use the concrete owner after an optional impl<...> and Trait for.
            start = i + 1
            depth = 0
            for j in range(start, block):
                if src.is_p(j, "<"):
                    depth += 1
                elif src.is_p(j, ">"):
                    depth -= 1
                    if not depth and src.is_p(start, "<"):
                        start = j + 1
                elif not depth and src.is_kw(j, "for"):
                    start = j + 1
                elif not depth and src.is_kw(j, "where"):
                    break
            if not src.is_id(start):
                continue
            owner = tokens[start].value
            j = block + 1
            while j < src.match[block]:
                if src.is_kw(j, "fn"):
                    symbols[prefix + owner + "::" + tokens[j + 1].value].append(tokens[j].line)
                j = src.match.get(j, j) + 1

    visit(0, len(tokens), "")
    return symbols


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="frozen src/main/java/picard directory")
    parser.add_argument("--complete", action="store_true", help="require a distinct function per declaration")
    parser.add_argument("--locations", action="store_true", help="print mapped file and line pairs")
    parser.add_argument("--require-references", action="store_true",
                        help="require a checked source location for every declaration")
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
    references = Counter()
    counts = Counter()
    for row in rows(layout / "picard-methods.tsv"):
        name, owner = row['java_file'], row['owner']
        decl = (name, owner, row['method'], row['parameters'])
        require(name in files and decl not in signatures, f"unknown file or duplicate signature {decl}")
        signatures.add(decl)
        counts[name] += 1
        sym = row['rust_symbol']
        if sym == '-':
            continue
        path = files[name]
        key = sym
        if sym.startswith("@"):
            kind, _, target = sym.partition(":")
            require(kind in {"@owner", "@field", "@shared", "@context"} and target
                    and not target.startswith("@"), f"invalid reference {sym}")
            if kind in {"@shared", "@context"}:
                key = target
            references[kind] += 1
        else:
            require((path, sym) not in targets, f"multiple source declarations for {path} {sym}")
            targets.add((path, sym))
        if path not in scanned:
            scanned[path] = rust_symbols(ROOT / path)
        lines = scanned[path].get(key, [])
        require(len(lines) == 1, f"expected exactly one definition of {path} {sym}, found {lines}")
        if args.locations:
            print(f"{name}:{row['begin']}-{row['end']}\t{owner}.{row['method']}({row['parameters']})\t{path}:{lines[0]}\t{sym}")
    require(counts == expected and len(signatures) == 3790, "declaration inventory changed")
    indirect = sum(references.values())
    pending = len(signatures) - len(targets) - indirect
    print(f"{len(files)} files, {len(signatures)} declarations, {len(targets)} distinct functions, "
          f"{indirect} indirect references, {pending} pending")
    require(not args.require_references or not pending, "unreferenced declarations remain")
    require(not args.complete or len(targets) == len(signatures),
            f"{indirect + pending} declarations lack distinct Rust functions")


if __name__ == "__main__":
    main()
