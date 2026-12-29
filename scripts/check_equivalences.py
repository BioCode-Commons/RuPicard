#!/usr/bin/env python3
"""Check docs/EQUIVALENCES.md against the code: `scripts/vt equivalences check`.

  scripts/check_equivalences.py                 this repository and the pinned RuHTSJDK
  scripts/check_equivalences.py --library DIR   with the RuHTSJDK in DIR instead of the pinned one
  scripts/check_equivalences.py --java DIR      also compare the lines of fields and of HTSJDK's
                                                methods with the sources in DIR/picard and DIR/htsjdk
  scripts/check_equivalences.py --list          print the identifiers with their items
  scripts/check_equivalences.py --coverage      print how much of crates/core each verdict covers, and which
                                                entries rest on a debug build, on runs of Java or on nothing

An entry of this repository has an identifier EQP-..., one of the library EQH-.... Checked is:
  - Every entry has the parts Java, Rust, Compared with, Claim, Premises, Argument, Limits and
    Tests in this order, and perhaps Evidence. No identifier occurs twice.
  - Picard's methods are in layout/picard-methods.tsv with the lines that the entry gives.
  - The Rust items exist. Directly before each of them stands a comment
    `// Equivalence: ID` (or several identifiers with commas), and before no other item.
  - Every premise says how it is ensured, by one or more notes in brackets:
      [branch: ITEM]  the item tests it and otherwise takes the ordinary path
      [error: ITEM]   the item returns an error otherwise
      [assert: ITEM]  the item checks it in debug builds only
      [type: ITEM]    the type excludes anything else
      [code: ITEM]    it follows from the code of the item
      [java: PATH: METHOD:LINES]  it follows from the Java source
      [entry: ID]     another entry claims it
      [model: MODULE] the package java-behavior models it, see its docs
      [test: NAME]    it rests on this test
      [observed: TEXT]  it rests on runs of Java
      [assumed: TEXT]   nothing ensures it, and the limits say what happens otherwise
    The items, entries, modules and tests exist. Several items are separated by commas.
  - The tests exist and have the attribute #[test].
  - Any other mention of an identifier in the code and in the documents exists, and so do the
    targets of links to docs/EQUIVALENCES.md.
  - Every function whose body leaves the structure of its Java method has a row with a verdict in
    layout/departures.tsv, see scripts/departures.py.
What a claim says is not checked, of course.
"""
import argparse
import csv
from functools import cached_property
import io
import os
from pathlib import Path
import re
import subprocess
import sys
import tarfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import departures  # noqa: E402
from rust_items import Items  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DOC = "docs/EQUIVALENCES.md"
PARTS = ["Java", "Rust", "Compared with", "Claim", "Premises", "Argument", "Limits", "Tests"]
OPTIONAL = "Evidence"
ID = re.compile(r"\bEQ[PH]-[A-Z0-9]+(?:-[A-Z0-9]+)*\b")
HEADING = re.compile(r"### (EQ[PH]-[A-Z0-9-]+) (\S.*)")
NOTE = re.compile(r"\[(branch|error|assert|type|code|java|entry|model|test|observed|assumed): ([^\]]+)\]")
METHOD = re.compile(r"([\w$.]+?)\.([\w<>]+):(\d+)-(\d+)")
COMMENT = re.compile(r"// Equivalence: (.*)")


class Entry:
    def __init__(self, ident, title, line):
        self.ident, self.title, self.line, self.parts = ident, title, line, {}
        self.items, self.premises = [], []


class Tree:
    """A repository: its files, the entries of its document and the items of its code."""

    def __init__(self, name, prefix, files, source):
        self.name, self.prefix, self.files, self.source = name, prefix, files, source
        self.errors, self.entries, self.scanned = [], {}, {}

    def error(self, place, text):
        self.errors.append(f"{self.name}{place}: {text}")

    def code(self):
        return [path for path in self.files if path.endswith(".rs") and path.startswith(self.source)]

    def items(self, path):
        if path not in self.scanned:
            self.scanned[path] = Items(self.files[path])
        return self.scanned[path]

    @cached_property
    def tests(self):
        """Unit tests and Cargo integration tests outside the source tree."""
        return {symbol.rsplit("::", 1)[-1]
                for path in self.files if path.endswith(".rs") and path.startswith((self.source, "tests/"))
                for symbol, items in self.items(path).items.items() if any(i.test for i in items)}

    def find(self, symbol, paths=None):
        """[(path, item)] of a symbol, first in the given files, then in all."""
        found = [(p, i) for p in paths or () for i in self.items(p).items.get(symbol, ())]
        return found or [(p, i) for p in self.code() for i in self.items(p).items.get(symbol, ())]


def git_files(revision):
    """The files of the pinned library, from the repositories that cargo has fetched."""
    home = Path(os.environ.get("CARGO_HOME") or Path.home() / ".cargo")
    for database in sorted((home / "git/db").glob("ruhtsjdk-*")):
        done = subprocess.run(["git", "--git-dir", str(database), "archive", revision, "docs", "src", "tests", "java-behavior"],
                              capture_output=True, check=False)
        if done.returncode == 0:
            with tarfile.open(fileobj=io.BytesIO(done.stdout)) as archive:
                return {m.name: archive.extractfile(m).read().decode("utf-8", "replace")
                        for m in archive if m.isfile() and m.name.endswith((".rs", ".md"))}
    raise SystemExit(f"equivalences check: FAIL: cargo has not fetched RuHTSJDK {revision}")


def disk_files(root):
    skipped = {".git", "target", "__pycache__"}
    files = {}
    for folder, folders, names in os.walk(root):
        folders[:] = [name for name in folders if name not in skipped]
        for name in names:
            if name.endswith((".rs", ".md")):
                path = Path(folder) / name
                files[path.relative_to(root).as_posix()] = path.read_text(encoding="utf-8")
    return files


def spans(text):
    return re.findall(r"`([^`]+)`", text)


def bullets(text):
    """The items of a list, each as one line."""
    out = []
    for line in text.split("\n"):
        if line.startswith("- "):
            out.append(line[2:])
        elif out and line.startswith("  "):
            out[-1] += " " + line.strip()
        elif line.strip():
            return None
    return out


def read_entries(tree):
    lines = tree.files.get(DOC, "").split("\n")
    entry, fenced = None, False
    for n, line in enumerate(lines, 1):
        fenced ^= line.startswith("```")
        if fenced:
            continue
        if line.startswith("#"):
            entry = None
            heading = HEADING.fullmatch(line)
            if line.startswith("### "):
                if not heading or not heading[1].startswith(tree.prefix):
                    tree.error(f"{DOC}:{n}", f"the heading of an entry is `### {tree.prefix}NAME Title`")
                    continue
                entry = Entry(heading[1], heading[2], n)
                if entry.ident in tree.entries:
                    tree.error(f"{DOC}:{n}", f"{entry.ident} occurs twice")
                tree.entries[entry.ident] = entry
                part = None
            continue
        if entry is None:
            continue
        start = re.match(r"\*\*([A-Z][A-Za-z ]+)\.\*\*\s*(.*)", line)
        if start:
            part = start[1]
            if part in entry.parts:
                tree.error(f"{DOC}:{n}", f"{entry.ident} has the part {part} twice")
            entry.parts[part] = [start[2]]
        elif part:
            entry.parts[part].append(line)
        elif line.strip():
            tree.error(f"{DOC}:{n}", f"{entry.ident}: text before the first part")
    for entry in tree.entries.values():
        order = [part for part in entry.parts]
        if order[:len(PARTS)] != PARTS or order[len(PARTS):] not in ([], [OPTIONAL]):
            tree.error(f"{DOC}:{entry.line}", f"{entry.ident} has the parts {order}, not {PARTS} and perhaps {OPTIONAL}")
        entry.parts = {part: "\n".join(text).strip() for part, text in entry.parts.items()}
        for part, text in entry.parts.items():
            if not text:
                tree.error(f"{DOC}:{entry.line}", f"{entry.ident}: {part} is empty")


def picard_methods():
    methods = {}
    with (ROOT / "layout/picard-methods.tsv").open(encoding="utf-8", newline="") as table:
        for row in csv.DictReader(table, delimiter="\t", quoting=csv.QUOTE_NONE):
            key = ("picard/" + row["java_file"], row["owner"], row["method"])
            methods.setdefault(key, []).append((int(row["begin"]), int(row["end"])))
    return methods


def java_reference(path, reference, methods, sources):
    """An error, or None. A reference is Class, Class#field:LINE or Class.method:FIRST-LAST."""
    method = METHOD.fullmatch(reference)
    if not method and not re.fullmatch(r"[\w$.]+(#\w+:\d+)?", reference):
        return f"`{reference}` is not Class, Class#field:LINE or Class.method:FIRST-LAST"
    if sources and "#" in reference:
        name, _, line = reference.partition("#")[2].partition(":")
        if not re.search(rf"\b{name}\b", (sources / path).read_text(encoding="utf-8").split("\n")[int(line) - 1]):
            return f"{reference} is not the line of this field in {path}"
    if path.startswith("picard/"):
        if not any(key[0] == path for key in methods) and not (sources and (sources / path).is_file()):
            if path.removeprefix("picard/") not in picard_files():
                return f"{path} is not in layout/picard-files.tsv"
        if method:
            lines = [r for (p, owner, name), found in methods.items() for r in found
                     if p == path and name == method[2] and re.split(r"[.$]", owner)[-1] == re.split(r"[.$]", method[1])[-1]]
            if (int(method[3]), int(method[4])) not in lines:
                return f"{reference}: {path} has this method at {lines or 'no place'}"
    elif not path.startswith("htsjdk/"):
        return f"{path} does not begin with picard/ or htsjdk/"
    elif sources:
        if not (sources / path).is_file():
            return f"{path} does not exist"
        if method:
            text = (sources / path).read_text(encoding="utf-8").split("\n")[int(method[3]) - 1:int(method[4])]
            name = method[1].split(".")[-1] if method[2] == "<init>" else method[2]
            depth = sum(line.count("{") - line.count("}") for line in text)
            if not re.search(rf"\b{re.escape(name)}\s*\(", " ".join(text[:4])) or "}" not in text[-1] or depth:
                return f"{reference} are not the lines of this method in {path}"
    return None


def picard_files():
    with (ROOT / "layout/picard-files.tsv").open(encoding="utf-8") as table:
        return {line.split("\t")[0] for line in table}


def check_entry(tree, entry, trees, methods, sources):
    def error(text):
        tree.error(f"{DOC}:{entry.line}", f"{entry.ident}: {text}")

    java = entry.parts.get("Java", "")
    if not java.startswith("None"):
        rows = bullets(java)
        if not rows:
            error("Java is `None` with the reason, or a list")
        for row in rows or ():
            path, *references = spans(row)
            for reference in references:
                problem = java_reference(path, reference, methods, sources)
                if problem:
                    error(problem)
            if not references:
                error(f"no class or method for {path}")
    paths = []
    rows = bullets(entry.parts.get("Rust", ""))
    if not rows:
        error("Rust is a list")
    for row in rows or ():
        path, *symbols = spans(row)
        if path not in tree.files:
            error(f"{path} does not exist")
            continue
        paths.append(path)
        if not symbols:
            error(f"no item for {path}")
        for symbol in symbols:
            found = tree.items(path).items.get(symbol)
            if not found:
                error(f"{path} has no item {symbol}")
            for item in found or ():
                entry.items.append((path, item))
            if found and not any(entry.ident in marked(tree.items(path), item) for item in found):
                error(f"{path}:{found[0].line}: no `// Equivalence: {entry.ident}` before {symbol}")
    scope = entry.parts.get("Compared with", "")
    if not all(word in scope for word in ("Processors:", "Stringency:")):
        error("Compared with names `Processors:` and `Stringency:`")
    premises = entry.parts.get("Premises", "")
    if not premises.startswith("None"):
        for number, text in enumerate(re.split(r"(?m)^\d+\. ", premises)[1:], 1):
            text = " ".join(text.split())
            entry.premises.append(text)
            notes = NOTE.findall(text)
            if not notes:
                error(f"premise {number} does not say how it is ensured")
            for kind, value in notes:
                problem = check_note(kind, value, tree, paths, trees, methods, sources)
                if problem:
                    error(f"premise {number}: {problem}")
        if not entry.premises:
            error("Premises is `None` or a numbered list")
    tests = entry.parts.get("Tests", "")
    if not tests.startswith("None"):
        names = spans(tests)
        for name in names:
            problem = check_note("test", name, tree, paths, trees, methods, sources)
            if problem:
                error(problem)
        if not names:
            error("Tests is `None` with the reason, or names tests")


def check_note(kind, value, tree, paths, trees, methods, sources):
    if kind in ("observed", "assumed"):
        return None
    if kind == "java":
        path, _, reference = value.partition(": ")
        return java_reference(path, reference, methods, sources)
    for name in value.split(", "):
        if kind == "entry":
            if not any(name in t.entries for t in trees):
                return f"there is no entry {name}"
        elif kind == "model":
            if not any(f"java-behavior/docs/{name}.md" in t.files for t in trees):
                return f"java-behavior has no document for {name}"
        elif kind == "test":
            if name not in tree.tests:
                return f"there is no test {name}"
        elif not tree.find(name, paths):
            return f"there is no item {name}"
    return None


def marked(items, item):
    return {ident for line in items.comments(item) for text in COMMENT.findall(line) for ident in ID.findall(text)}


def check_comments(tree, trees):
    """Every mark stands before an item of its entry, and every identifier exists."""
    known = {ident for t in trees for ident in t.entries}
    listed = {}
    for entry in tree.entries.values():
        for path, item in entry.items:
            listed.setdefault((path, item.first), set()).add(entry.ident)
    for path in tree.code():
        if "EQP-" not in tree.files[path] and "EQH-" not in tree.files[path]:
            continue
        items, marks = tree.items(path), 0
        for item in {i.first: i for found in items.items.values() for i in found}.values():
            idents = marked(items, item)
            marks += bool(idents)
            for ident in sorted(idents - listed.get((path, item.first), set())):
                tree.error(f"{path}:{item.line}", f"{ident} does not list {item.symbol}")
        if marks != len(COMMENT.findall(tree.files[path])):
            tree.error(path, "a comment `// Equivalence:` stands before no item. Inside a function write `// See ID`")
    for path, text in tree.files.items():
        if path.startswith(tree.source) or path.endswith(".md"):
            for ident in sorted(set(ID.findall(text)) - known):
                if ident not in ("EQP-NAME", "EQH-NAME"):
                    tree.error(path, f"there is no entry {ident}")


def check_links(tree):
    """Links from the documents into the one of the equivalences."""
    headings = re.findall(r"(?m)^#+ (.+)$", tree.files.get(DOC, ""))
    anchors = {re.sub(r"[^\w\- ]", "", h.lower()).replace(" ", "-") for h in headings}
    for path, text in tree.files.items():
        if path.endswith(".md"):
            pattern = r"\]\((?:docs/)?EQUIVALENCES\.md#([^)]+)\)" if path != DOC else r"\]\(#([^)]+)\)"
            for anchor in re.findall(pattern, text):
                if anchor not in anchors:
                    tree.error(path, f"{DOC} has no heading for #{anchor}")


def mapping():
    """The rows of layout/picard-methods.tsv, and the Rust file of each Java file."""
    with (ROOT / "layout/picard-methods.tsv").open(encoding="utf-8", newline="") as table:
        rows = list(csv.DictReader(table, delimiter="\t", quoting=csv.QUOTE_NONE))
    with (ROOT / "layout/picard-files.tsv").open(encoding="utf-8", newline="") as table:
        files = {row["java_file"]: row["rust_file"] for row in csv.DictReader(table, delimiter="\t", quoting=csv.QUOTE_NONE)}
    return rows, files


def check_departures(trees):
    """Every function that leaves the structure of its Java method has a row in layout/departures.tsv."""
    here, library = trees
    rows, files = mapping()
    names = departures.library_names(library.files, library.source)
    return departures.check(here, ROOT, rows, files, names, here.entries | library.entries)


def weak_premises(trees):
    """The entries with a premise that neither the source nor a test ensures, by kind."""
    entries = [entry for tree in trees for entry in tree.entries.values()]
    lines = []
    for wanted in ("assert", "model", "observed", "assumed"):
        found = [entry.ident for entry in entries
                 if any(kind == wanted for text in entry.premises for kind, _ in NOTE.findall(text))]
        lines.append(f"{wanted + ':':<9} {len(found)} entries{': ' if found else ''}{', '.join(found)}")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--library", type=Path, help="a RuHTSJDK repository")
    parser.add_argument("--java", type=Path, help="a directory with the sources picard/ and htsjdk/")
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--coverage", action="store_true")
    args = parser.parse_args()
    revision = re.search(r'RuHTSJDK\.git", rev = "([0-9a-f]{40})"', (ROOT / "crates/core/Cargo.toml").read_text())[1]
    library = disk_files(args.library) if args.library else git_files(revision)
    trees = [Tree("", "EQP-", disk_files(ROOT), "crates/"), Tree("RuHTSJDK ", "EQH-", library, "src/main/rust/")]
    methods = picard_methods()
    for tree in trees:
        read_entries(tree)
    for tree in trees:
        for entry in tree.entries.values():
            check_entry(tree, entry, trees, methods, args.java)
        check_comments(tree, trees)
        check_links(tree)
    departed = check_departures(trees)
    if args.coverage:
        print(departures.coverage(trees[0], ROOT, *mapping()))
        print(weak_premises(trees))
    if args.list:
        for tree in trees:
            for entry in tree.entries.values():
                for path, item in entry.items:
                    print(f"{entry.ident}\t{path}:{item.line}\t{item.symbol}")
    errors = [error for tree in trees for error in tree.errors]
    for error in errors:
        print("equivalences check: FAIL: " + error, file=sys.stderr)
    if errors:
        sys.exit(1)
    if not args.list:
        entries = [len(tree.entries) for tree in trees]
        premises = sum(len(entry.premises) for tree in trees for entry in tree.entries.values())
        items = sum(len(entry.items) for tree in trees for entry in tree.entries.values())
        print(f"equivalences check: ok ({entries[0]} entries here, {entries[1]} in RuHTSJDK, "
              f"{premises} premises, {items} items; departures: "
              f"{', '.join(f'{count} {verdict}' for verdict, count in departed.items())})")


if __name__ == "__main__":
    main()
